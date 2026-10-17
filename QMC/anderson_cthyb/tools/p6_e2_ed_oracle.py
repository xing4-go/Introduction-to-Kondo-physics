"""P6-C / E2 -- the exact-diagonalisation oracle at (x, y) = (1, 6).

Why this exists
---------------
E2's V3 (``docs/P6_E2_criteria.md`` §4) compares arm C's physical values against arm A's and
blocks when they disagree.  They *did* disagree -- by up to a factor of two in ``chi_loc`` -- and
the premise check (``docs/P6_E2_convergence_check.json``) then showed that arm A is not a converged
draw from ``pi`` at this point.  So V3 as written cannot say **which arm is right**, and the
authorization's gate item 4 ("did the physical distribution remain unchanged") is left open.

This tool closes it with an oracle that is independent of both arms.  ``src/small_bath_ed.py``
already solves the *same* Hamiltonian exactly: ``build_model`` assembles the bath from the one
``flat_band_discretisation(D, gamma, n_bath)`` call, and the ED consumes the same ``eps_k``/``V_k``.
The two therefore describe the same four-level bath, and the only remaining difference is that the
chain samples a *lattice* measure that is an ``O(h)`` approximation to the continuum
(``tests/test_p4_finite_bath_ed.py`` says this in as many words).

That difference is calibrated, not assumed.  The P4-R2 convergence study (``U = 2``, four seeds,
20 000 measurements, ``docs/_p4r2_diag3.log``) measured the lattice-versus-oracle gap at
**h = 0.15625 -- the same h as production here** and found it to be a few percent: ``chi_loc``
+3.85 %, ``D_occ`` -2.67 %, ``M_loc^2`` +1.19 %, ``n_up`` +0.17 %.  A disagreement of a *factor of
two* is two orders of magnitude outside that band, so at ``(1, 6)`` the oracle discriminates the
arms even though it cannot be expected to agree to better than a few percent.

The P4 study also fixes the observable correspondence, which is **not** the naive algebra.  At its
half-filled point ``1 - 2 D_occ = 0.7240866360`` exactly equals the oracle ``M_loc^2``, yet
``beta <S_z^2> = beta M_loc^2 / 4 = 0.9051`` while the oracle ``chi_loc`` is ``0.5670`` -- so the
chain's ``(l_up - l_dn)^2 / (4 beta)`` estimator is *not* the conserved-``S_z`` value and the
correspondence has to be read off the benchmark rather than derived.  P4 read it off: the
extrapolated chain values land on ``EDResult.chi_loc()`` (pull -0.31) and
``EDResult.local_moment_squared()`` (pull -1.27), which is the mapping used below and re-validated
here against the documented numbers.

What this is not
----------------
It is a diagnostic at the *existing* point.  It runs no new sampling, adds no parameter point, and
cannot by itself change E2's predeclared classification.  It answers gate item 4.

Usage
-----
    python tools/p6_e2_ed_oracle.py
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import p6_e1_run as e1  # noqa: E402
import p6_e2_analyze as an  # noqa: E402
from small_bath_ed import Hamiltonian, flat_band_discretisation  # noqa: E402

__all__ = ["ed_observables", "p4_validation", "main"]

#: The P4 benchmark point, reconstructed exactly as ``tests/test_p4_finite_bath_ed.py`` builds it.
P4 = {"beta": 5.0, "gamma": 1.0, "D": 2.0, "n_bath": 2, "U": 2.0, "eps_d": -1.0}

#: The documented oracle column of the P4-R2 convergence table (``docs/P4_*.md`` /
#: ``docs/_p4r2_diag3.log``).  Reproducing these is what makes the driver trustworthy at (1, 6).
P4_ORACLE = {"n_up": 0.5000000000, "D_occ": 0.1379566820, "M_loc^2": 0.7240866360,
             "chi_loc": 0.5670284105}

#: The documented lattice columns of the same table, ``{h: {observable: value}}``, plus the
#: linear-in-h extrapolation and its error.  Used only to calibrate the size of the O(h) gap at
#: production's h; this is a *scale*, quoted at a different (U, beta, D) than E2's point.
P4_LATTICE = {
    0.625:   {"n_up": 0.50062031, "D_occ": 0.11218125, "M_loc^2": 0.77538906, "chi_loc": 0.66179858},
    0.3125:  {"n_up": 0.49879453, "D_occ": 0.12658906, "M_loc^2": 0.74632031, "chi_loc": 0.61399890},
    0.15625: {"n_up": 0.50087266, "D_occ": 0.13427227, "M_loc^2": 0.73271094, "chi_loc": 0.58885641},
}
P4_EXTRAPOLATED = {"n_up": (0.50295078, 2.9e-3), "D_occ": (0.14195547, 1.9e-3),
                   "M_loc^2": (0.71910156, 3.9e-3), "chi_loc": (0.56371393, 1.1e-2)}
P4_PULL = {"n_up": +1.01, "D_occ": +2.12, "M_loc^2": -1.27, "chi_loc": -0.31}

#: E2's point, as recorded in the arm payloads.
E2 = {"x": 1.0, "y": 6.0, "beta": 10.0, "n_tau": 64, "gamma": 1.0, "D": 10.0, "n_bath": 4,
      "U": 6.0, "eps_d": -6.0}

#: Sampler observable -> the ``EDResult`` method the P4 benchmark showed it converges to.
CORRESPONDENCE = {"n_up": "occupations()[0]", "n_dn": "occupations()[1]",
                  "D_occ": "double_occupancy()", "M_loc^2": "local_moment_squared()",
                  "chi_loc": "chi_loc()"}


def ed_observables(beta: float, eps_d: float, U: float, eps_k, V_k) -> dict:
    """The four P4 observables plus the ``S_z`` diagnostics, exactly, at one parameter set.

    ``beta * <S_z^2>`` and ``4 * <S_z^2>`` are carried alongside because comparing them with
    ``chi_loc()`` and ``local_moment_squared()`` is how the "is ``S_z`` conserved" question is
    settled numerically instead of by inspection of the Hamiltonian.
    """
    res = Hamiltonian(eps_d, U, np.asarray(eps_k, dtype=float), np.asarray(V_k, dtype=float)).solve(beta)
    n_up, n_dn = res.occupations()
    sz2 = float(res.sz_squared())
    return {
        "n_up": float(n_up), "n_dn": float(n_dn),
        "D_occ": float(res.double_occupancy()),
        "M_loc^2": float(res.local_moment_squared()),
        "chi_loc": float(res.chi_loc()),
        "sz2": sz2,
        "four_sz2": 4.0 * sz2,
        "beta_times_sz2": beta * sz2,
        "half_filling_identity": float(1.0 - 2.0 * res.double_occupancy()),
    }


def p4_validation() -> dict:
    """Reproduce the documented P4 oracle column, and record the O(h) calibration.

    The assertion is exact to ``1e-9``: this is a dense diagonalisation of a 64-dimensional space,
    so there is no statistical error and no room for a tolerance.
    """
    eps_k, v_k = flat_band_discretisation(P4["D"], P4["gamma"], P4["n_bath"])
    ed = ed_observables(P4["beta"], P4["eps_d"], P4["U"], eps_k, v_k)

    reproduced = {}
    for name, want in P4_ORACLE.items():
        got = ed[name]
        reproduced[name] = {"documented": want, "recomputed": got, "abs_diff": abs(got - want),
                            "agrees": bool(abs(got - want) < 1e-9)}
    # The correspondence the P4 benchmark established, re-stated as a check: the chain's
    # extrapolated values must land on the oracle methods named in CORRESPONDENCE.
    correspondence = {}
    for name, (val, err) in P4_EXTRAPOLATED.items():
        pull = (val - ed[name]) / err
        correspondence[name] = {
            "ed_method": CORRESPONDENCE[name], "ed_value": ed[name],
            "chain_extrapolated": val, "chain_error": err,
            "pull": pull, "documented_pull": P4_PULL[name],
        }
    # Scale of the O(h) gap at production's h, at the P4 point.
    bias = {name: (P4_LATTICE[0.15625][name] - ed[name]) / ed[name]
            for name in P4_ORACLE}
    return {
        "point": P4, "oracle_reproduced": reproduced,
        "all_reproduced": bool(all(v["agrees"] for v in reproduced.values())),
        "observable_correspondence": correspondence,
        "lattice_minus_oracle_over_oracle_at_h_0p15625": bias,
        "note": ("The O(h) gap at h = 0.15625 is a few percent at the P4 point.  It is quoted as "
                 "the *scale* of the lattice-versus-continuum difference at production's h; it is "
                 "not a correction at (1, 6), where U, beta and D differ."),
    }


def _arm_values(payload: dict) -> dict:
    """Per-observable ``(value, error)`` from an arm payload's frozen ``estimates`` block."""
    est = payload["estimates"]
    out = {}
    for name in ("n_up", "n_dn", "D_occ", "M_loc^2", "chi_loc"):
        e = est.get(name)
        if isinstance(e, dict):
            out[name] = (float(e["value"]), float(e.get("error", float("nan"))))
        else:
            out[name] = (float(e), float("nan"))
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    ap.add_argument("--out", default=os.path.join(_ROOT, "docs"))
    ap.add_argument("--safe", default="x1_y6")
    args = ap.parse_args(argv)

    validation = p4_validation()
    print("P4 oracle validation (driver check, no sampling):")
    for name, r in validation["oracle_reproduced"].items():
        print(f"  {name:<9} documented {r['documented']:.10f}  recomputed {r['recomputed']:.10f}"
              f"  diff {r['abs_diff']:.2e}  {'OK' if r['agrees'] else 'MISMATCH'}")
    print(f"  all reproduced: {validation['all_reproduced']}")
    if not validation["all_reproduced"]:
        print("  STOP: the ED driver does not reproduce the accepted P4 oracle; no E2 arbitration "
              "is attempted.")
        return 1
    print("\nCorrespondence chain<->oracle (P4 extrapolations vs ED methods):")
    for name, c in validation["observable_correspondence"].items():
        print(f"  {name:<9} -> {c['ed_method']:<24} ED={c['ed_value']:.10f}"
              f"  chain={c['chain_extrapolated']:.8f}+-{c['chain_error']:.1e}"
              f"  pull={c['pull']:+.2f}")
    print("\nO(h) gap at h=0.15625 (P4 point, as a scale):")
    for name, b in validation["lattice_minus_oracle_over_oracle_at_h_0p15625"].items():
        print(f"  {name:<9} {100*b:+.2f} %")

    # ------------------------------------------------------------------ the E2 point
    eps_k, v_k = flat_band_discretisation(E2["D"], E2["gamma"], E2["n_bath"])
    ed = ed_observables(E2["beta"], E2["eps_d"], E2["U"], eps_k, v_k)
    print(f"\nED oracle at (x, y) = ({E2['x']}, {E2['y']})   U={E2['U']} eps_d={E2['eps_d']} "
          f"beta={E2['beta']} D={E2['D']} n_bath={E2['n_bath']}")
    print(f"  n_up={ed['n_up']:.10f}  n_dn={ed['n_dn']:.10f}  D_occ={ed['D_occ']:.10f}")
    print(f"  M_loc^2={ed['M_loc^2']:.10f}  chi_loc={ed['chi_loc']:.10f}")
    print(f"  [diagnostic] 1-2*D_occ={ed['half_filling_identity']:.10f} (== M_loc^2 iff half filled)")
    print(f"  [diagnostic] beta<Sz^2>={ed['beta_times_sz2']:.10f}  4<Sz^2>={ed['four_sz2']:.10f}")

    arms = {}
    for arm in ("A", "C"):
        payload = an.load_arm(arm, args.safe, args.results)["payload"]
        arms[arm] = _arm_values(payload)

    print(f"\n  {'observable':<10} {'ED oracle':>13} {'arm A':>21} {'pull A':>9} "
          f"{'arm C':>21} {'pull C':>9}")
    comparison = {}
    for name in ("n_up", "n_dn", "D_occ", "M_loc^2", "chi_loc"):
        row = {"ed": ed[name]}
        cells = []
        for arm in ("A", "C"):
            val, err = arms[arm][name]
            pull = (val - ed[name]) / err if err and err > 0 else float("nan")
            row[arm] = {"value": val, "error": err, "pull_vs_ed": pull}
            cells.append((val, err, pull))
        comparison[name] = row
        print(f"  {name:<10} {ed[name]:>13.8f} "
              f"{cells[0][0]:>13.8f}+-{cells[0][1]:<6.1e} {cells[0][2]:>+9.2f} "
              f"{cells[1][0]:>13.8f}+-{cells[1][1]:<6.1e} {cells[1][2]:>+9.2f}")

    payload = {
        "experiment": "P6-C/E2",
        "check": "exact-diagonalisation oracle at (1, 6) -- arbitrates arm A vs arm C",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "status": "diagnostic; no new sampling, no new parameter point",
        "p4_driver_validation": validation,
        "ed_point": E2,
        "ed_bath": {"eps_k": [float(v) for v in eps_k], "V_k": [float(v) for v in v_k],
                    "discretisation": "small_bath_ed.flat_band_discretisation(D, gamma, n_bath)"},
        "ed_observables": ed,
        "observable_correspondence": CORRESPONDENCE,
        "arm_comparison": comparison,
        "arm_hashes": {arm: {"json_sha256": an.load_arm(arm, args.safe, args.results)["json_sha256"]}
                       for arm in ("A", "C")},
        "ed_source_sha256": e1.sha256_file(os.path.join(_ROOT, "src", "small_bath_ed.py")),
        "caveat": ("The chain samples an O(h) lattice measure; the oracle is the continuum.  At "
                   "h = 0.15625 the measured gap is a few percent at the P4 point.  The oracle "
                   "therefore discriminates differences far larger than a few percent and cannot "
                   "resolve smaller ones."),
    }
    os.makedirs(args.out, exist_ok=True)
    path = os.path.join(args.out, "P6_E2_ed_oracle.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(payload), fh, indent=2, sort_keys=True)
    print(f"\nwrote {e1.rel_to_root(path)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
