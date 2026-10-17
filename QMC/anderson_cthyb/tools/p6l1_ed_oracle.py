"""P6-L1 -- ED oracles for the three Tier-1 points, and the particle-hole equality check.

What this computes (deterministic; no Monte Carlo)
--------------------------------------------------
``M_loc^2 = P_single`` and its decomposition ``(n_up, n_dn, D_occ)`` from the exact
diagonalisation of the same finite bath the sampler uses (``n_bath = 4``,
``D = 10``, ``gamma = 1``), at each Tier-1 point and at each point's particle-hole partner.

Why the partners are computed
-----------------------------
The model's bath is particle-hole symmetric (``eps_k = +-8.6114, +-3.3998``), and the observable
``M_loc^2 = n_up + n_dn - 2 D_occ`` is invariant under ``(n -> 2 - n, D -> 1 - n + D)``.  So
``M_loc^2(x, y) = M_loc^2(1 - x, y)`` **exactly**, for every ``y``.  That is a second exact
symmetry of the same character as the spin symmetry M1 gates on: it needs no reference arm, no
extra exposure and no tolerance model, and it is a statement about the sampler rather than about
the physics.  It is what makes the point pair ``(1, 6)`` / ``(0, 6)`` worth sampling: two
independently sampled points must agree exactly.

This tool establishes the *oracle* side of that equality (exact, to 1e-12) so that the sampler
side has a reference.  The sampler side is a Monte Carlo test and lives in the analysis, not here.

Usage
-----
    python -I tools/p6l1_ed_oracle.py
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from datetime import datetime, timezone

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import p6_e2_ed_oracle as ed  # noqa: E402
from small_bath_ed import flat_band_discretisation  # noqa: E402

BETA = 10.0
GAMMA = 1.0
D_BAND = 10.0
N_BATH = 4

#: The three Tier-1 points and their particle-hole partners.  ``(x, y)`` with
#: ``U = y * gamma``, ``eps_d = -x * U`` (``src/phase_scan.point_of``).
TIER1 = (("x1_y6", 1.0, 6.0), ("x0_y6", 0.0, 6.0), ("x0_y1", 0.0, 1.0))
PARTNERS = (("x0_y6", 1.0, 6.0), ("x1_y6", 0.0, 6.0), ("x1_y1", 1.0, 1.0))
CONTEXT = (("x0.5_y6", 0.5, 6.0), ("x0.5_y1", 0.5, 1.0),
           ("x1_y1", 1.0, 1.0), ("x1_y3", 1.0, 3.0))


def observables_at(x: float, y: float, eps_k, v_k) -> dict:
    U = y * GAMMA
    eps_d = -x * U
    o = ed.ed_observables(BETA, eps_d, U, eps_k, v_k)
    o.update({"x": x, "y": y, "U": U, "eps_d": eps_d,
              "M_loc2": o.pop("M_loc^2")})
    return o


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join(_ROOT, "docs", "P6_L1_ed_oracle.json"))
    args = ap.parse_args(argv)

    # Driver check first: this tool must reproduce the documented P4 oracle column to 1e-9, or the
    # numbers below are not from the tool the project has calibrated.
    p4 = ed.p4_validation()
    print(f"P4 oracle reproduced by this driver: {p4['all_reproduced']}")
    if not p4["all_reproduced"]:
        print("REFUSING to emit Tier-1 oracles: the P4 calibration did not reproduce.")
        return 1

    eps_k, v_k = flat_band_discretisation(D_BAND, GAMMA, N_BATH)
    print(f"bath: n_bath={N_BATH} eps_k={list(eps_k)} V_k={list(v_k)}")

    cells = {}
    for name, x, y in tuple(TIER1) + tuple(PARTNERS) + tuple(CONTEXT):
        cells[name] = observables_at(x, y, eps_k, v_k)
        c = cells[name]
        print(f"  {name:9s} x={x:4.2f} y={y:3.1f}: M_loc2 = {c['M_loc2']:.12f}  "
              f"(n_up {c['n_up']:.9f}, n_dn {c['n_dn']:.9f}, D_occ {c['D_occ']:.9f})")

    ph = {}
    for a, b in (("x1_y6", "x0_y6"), ("x0_y1", "x1_y1")):
        for key in ("M_loc2", "n_up", "n_dn", "D_occ"):
            ph[f"{a}_vs_{b}:{key}"] = {
                "a": cells[a][key], "b": cells[b][key],
                "abs_diff": abs(cells[a][key] - cells[b][key]),
            }
        ph[f"{a}_vs_{b}:exact_within_1e-12"] = bool(
            abs(cells[a]["M_loc2"] - cells[b]["M_loc2"]) < 1e-12)
    print("\nparticle-hole equalities (oracle, exact):")
    for k, v in ph.items():
        if k.endswith("exact_within_1e-12"):
            print(f"  {k}: {v}")
        else:
            print(f"  {k:26s} diff = {v['abs_diff']:.3e}")

    payload = {
        "stage": "P6-L1", "kind": "ED oracles for the Tier-1 points",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "method": ("exact diagonalisation of the 4-level flat-band bath "
                   "(tools/p6_e2_ed_oracle.ed_observables); no Monte Carlo"),
        "beta": BETA, "gamma": GAMMA, "D": D_BAND, "n_bath": N_BATH,
        "eps_k": [float(v) for v in eps_k], "V_k": [float(v) for v in v_k],
        "bath_is_particle_hole_symmetric": bool(
            all(abs(eps_k[i] + eps_k[len(eps_k) - 1 - i]) < 1e-12 for i in range(len(eps_k)))
            and all(abs(v_k[i] - v_k[len(v_k) - 1 - i]) < 1e-12 for i in range(len(v_k)))),
        "identity": "M_loc2 = n_up + n_dn - 2*D_occ = P_single; exact under (n -> 2-n, D -> 1-n+D)",
        "tier1": {n: cells[n] for n, _, _ in TIER1},
        "partners": {n: cells[n] for n, _, _ in PARTNERS},
        "context": {n: cells[n] for n, _, _ in CONTEXT},
        "particle_hole": ph,
        "p4_driver_check": {"all_reproduced": p4["all_reproduced"],
                            "oracle_reproduced": p4["oracle_reproduced"]},
        "caveat": ("the oracle shares the n_bath = 4 truncation (+0.452 % on a U = 0 occupation, "
                   "P6-K section 2) and the continuum-in-tau limit with the sampler; it is not an "
                   "independent bath or an exact statement about the lattice measure"),
        "tool_sha256": None, "ed_tool_sha256": None,
    }
    for key, path in (("tool_sha256", os.path.abspath(__file__)),
                      ("ed_tool_sha256", os.path.abspath(ed.__file__))):
        with open(path, "rb") as fh:
            payload[key] = hashlib.sha256(fh.read()).hexdigest()

    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
