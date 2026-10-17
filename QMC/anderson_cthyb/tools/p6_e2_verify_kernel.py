"""P6-C / E2 -- V1: does repeating M1 three times preserve the target distribution?

This is the *distribution-preservation* half of E2.  The authorization requires that arm C
"preserve the original physical distribution", and the claim in ``docs/P6_E2_criteria.md`` §2.2 is
that it must, because ``InsertRemoveMove`` is self-contained and ``pi``-invariant, so
``pi P1^3 = pi P1 = pi``.  That claim is checked here exactly, on a finite state space, rather than
argued.

Three checks, all independent of the production sampler's own output:

* **V1a -- enumerated stationarity.**  On the accepted D2 lattice space (``beta = n_tau = 6``,
  ``2^6 = 256`` single-spin states, the other sector frozen at both extremes), build
  ``P_A = P_M2 . P_M1`` and ``P_C = P_M2 . P_M1^3`` by enumerating the moves with
  ``tests/test_p3_detailed_balance.py``'s own helpers -- the enumeration that the accepted D2 gate
  used, not a re-implementation -- and require, for both matrices, column stochasticity
  ``< 1e-12`` and stationarity ``max|pi P - pi| < 1e-13``, with ``P_C``'s residual within a factor
  of 10 of ``P_A``'s.

  ``pi`` is the *conditional* target for the frozen partner (``pi_joint[:, idx]``), which is what
  the D2 test uses: the move never touches the frozen sector, so restricting the joint target to
  that row is the correct stationary vector for the single-spin chain.

  M3 is deliberately absent: ``ComplementMove`` / ``PairComplementMove`` act on both sectors and so
  have no representation on the single-spin space.  They are not part of the arm-C delta -- the M3
  block is character-identical in the two sweep bodies, which V1c checks -- and the joint-space
  F10/D2 tests already cover them.

* **V1b -- the M1 loop is the *only* delta.**  ``ArmC`` with ``M1_REPEATS = 1`` must reproduce
  ``Sampler``'s output **bitwise** over a short run, thermalisation and measurements both.  This is
  the check that catches a transcription error in the duplicated sweep body -- a reordered move, a
  dropped ``sweeps += 1``, a shifted RNG stream -- none of which the stationarity check would see,
  because either would still be a valid ``pi``-invariant kernel (just not the production one).
  It is a determinism check on the modification itself.

* **V1c -- source-level diff.**  The ``sweep`` bodies are compared as normalised line multisets.
  The required result is ``ArmC.sweep`` minus ``Sampler.sweep`` == exactly one line (the loop
  header) and the reverse difference empty, which is the machine-readable form of "only ``sweep``
  differs, and only by the M1 multiplicity".

Exit code 0 only if all three pass.

Usage
-----
    python tools/p6_e2_verify_kernel.py [--out docs/P6_E2_kernel_verification.json]
"""

from __future__ import annotations

import argparse
import inspect
import json
import os
import sys
import textwrap
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
for _p in (os.path.join(_ROOT, "src"), os.path.join(_ROOT, "tests"), _HERE):
    sys.path.insert(0, _p)

import p3_reference as ref  # noqa: E402
import test_p3_detailed_balance as d2  # noqa: E402  - reuse the accepted D2 enumeration
from sampler import Sampler  # noqa: E402
from segments import Configuration  # noqa: E402

from p6_e2_run import ArmC  # noqa: E402  - the modification under test, not a copy of it

__all__ = ["v1a", "v1b", "v1c", "main"]

#: Tolerances fixed in docs/P6_E2_criteria.md §4 before the run.
COLUMN_TOL = 1e-12
STATIONARITY_TOL = 1e-13
RATIO_MAX = 10.0


def _sweep_lines(func) -> list:
    """The body of a ``sweep`` method as whitespace-normalised, non-empty source lines.

    Leading indentation is stripped so that the extra nesting level inside the added loop does not
    read as a modified line: the question is which *statements* differ, not how deep they sit.
    The docstring is excluded by taking the source after the ``def`` line and dropping any line
    that is part of the leading string literal.
    """
    src = textwrap.dedent(inspect.getsource(func))
    lines = src.splitlines()[1:]  # drop the "def sweep(self) -> None:" line
    out, in_doc = [], False
    for raw in lines:
        s = raw.strip()
        if not s:
            continue
        if in_doc:
            if s.endswith('"""') or s.endswith("'''"):
                in_doc = False
            continue
        if s.startswith('"""') or s.startswith("'''"):
            if not (len(s) > 3 and (s.endswith('"""') or s.endswith("'''"))):
                in_doc = True
            continue
        out.append(s)
    return out


def _ladder(p1: np.ndarray, p2: np.ndarray, pi: np.ndarray, depths) -> dict:
    """Stationarity residual of ``P_M2 . P_M1^d`` for a ladder of ``d``.

    Every entry of the ladder is **exactly** ``pi``-invariant in exact arithmetic: ``P_M1`` is, so
    ``P_M1^d`` is, and ``P_M2`` is, and a product of ``pi``-invariant kernels is ``pi``-invariant.
    The whole ladder is therefore a set of compositions whose *only* difference is how many
    floating-point matrix products stand between the input and the answer.  If the measured
    residual grows with ``d`` at the round-off rate, the residual is accumulation and not a change
    of target; a genuine change of stationary distribution would show up at every depth with a size
    set by the modification rather than by the depth.

    This is a diagnostic and not part of V1's pass/fail: it is what makes the V1a ratio clause
    interpretable, and it was added after seeing V1a fail, so it is not a criterion and nothing
    downstream may depend on it.
    """
    ladder = {}
    power = np.eye(p1.shape[0])
    for d in range(1, max(depths) + 1):
        power = p1 @ power
        if d in depths:
            p = p2 @ power
            ladder[d] = {
                "stationarity": float(np.max(np.abs(p @ pi - pi))),
                "column": float(np.max(np.abs(p.sum(axis=0) - 1.0))),
                "n_matrix_products": d + 1,
            }
    return ladder


def v1a() -> dict:
    """Enumerated stationarity of ``P_M2 P_M1`` and ``P_M2 P_M1^3`` on the D2 lattice space."""
    log_joint = ref.joint_log_rho(d2.KERNEL, d2.KERNEL, d2.EPS_D, d2.U, d2.BETA, d2.N_TAU)
    pi_joint = ref.normalised_pi(log_joint)
    n = 1 << d2.N_TAU

    rows = []
    worst_a = {"column": 0.0, "stationarity": 0.0, "what": ""}
    worst_c = {"column": 0.0, "stationarity": 0.0, "what": ""}
    worst_ratio = 0.0
    ladder_worst = {}
    for spin in ("up", "dn"):
        other = "dn" if spin == "up" else "up"
        for partner_bits in (ref.bits_of(0, d2.N_TAU), ref.bits_of(n - 1, d2.N_TAU)):
            frozen = Configuration.empty(d2.BETA).with_spin(other, d2._bits_to_spin(partner_bits))
            log_rho = d2._ReferenceLogRho()
            idx = int("".join(str(b) for b in partner_bits), 2)
            pi = pi_joint[:, idx] if spin == "up" else pi_joint[idx, :]
            pi = pi / pi.sum()

            p1 = d2._transition_matrix(d2.MOVES["M1"], spin, frozen, log_rho)
            p2 = d2._transition_matrix(d2.MOVES["M2"], spin, frozen, log_rho)
            p_a = p2 @ p1
            p_c = p2 @ (p1 @ p1 @ p1)

            a = d2._db_and_stationarity(p_a, pi, f"A/{spin}/{list(partner_bits)}")
            c = d2._db_and_stationarity(p_c, pi, f"C/{spin}/{list(partner_bits)}")
            ratio = c["stationarity"] / a["stationarity"] if a["stationarity"] > 0.0 else float("inf")
            row = {
                "spin": spin,
                "partner_bits": [int(b) for b in partner_bits],
                "partner_is_full": bool(all(partner_bits)),
                "arm_A_column": a["column"], "arm_A_stationarity": a["stationarity"],
                "arm_A_db": a["db"],
                "arm_C_column": c["column"], "arm_C_stationarity": c["stationarity"],
                "arm_C_db": c["db"],
                "stationarity_ratio_C_over_A": ratio,
                # The identity that would fail if the multiplicity changed the target: both
                # compositions must leave the same pi stationary.  Reported as max deviation from
                # pi itself, not from each other, because pi is the reference.
                "max_dev_from_pi_A": float(np.max(np.abs(p_a @ pi - pi))),
                "max_dev_from_pi_C": float(np.max(np.abs(p_c @ pi - pi))),
            }
            rows.append(row)
            if a["column"] > worst_a["column"]:
                worst_a["column"], worst_a["what"] = a["column"], f"{spin}/{list(partner_bits)}"
            if a["stationarity"] > worst_a["stationarity"]:
                worst_a["stationarity"], worst_a["what"] = (
                    a["stationarity"], f"{spin}/{list(partner_bits)}")
            if c["column"] > worst_c["column"]:
                worst_c["column"], worst_c["what"] = c["column"], f"{spin}/{list(partner_bits)}"
            if c["stationarity"] > worst_c["stationarity"]:
                worst_c["stationarity"], worst_c["what"] = (
                    c["stationarity"], f"{spin}/{list(partner_bits)}")
            worst_ratio = max(worst_ratio, ratio)

            # Round-off ladder (diagnostic only; see _ladder).
            for d, vals in _ladder(p1, p2, pi, (1, 2, 3, 4, 6, 8)).items():
                prev = ladder_worst.get(d, {"stationarity": 0.0, "column": 0.0,
                                            "n_matrix_products": vals["n_matrix_products"]})
                prev["stationarity"] = max(prev["stationarity"], vals["stationarity"])
                prev["column"] = max(prev["column"], vals["column"])
                ladder_worst[d] = prev

    checks = {
        "arm_A_column_ok": worst_a["column"] < COLUMN_TOL,
        "arm_A_stationarity_ok": worst_a["stationarity"] < STATIONARITY_TOL,
        "arm_C_column_ok": worst_c["column"] < COLUMN_TOL,
        "arm_C_stationarity_ok": worst_c["stationarity"] < STATIONARITY_TOL,
        "ratio_within_factor_10": worst_ratio < RATIO_MAX,
    }
    return {
        "check": "V1a",
        "description": "enumerated pi-invariance of P_M2 P_M1^3 vs P_M2 P_M1 on the D2 lattice",
        "lattice": {"beta": d2.BETA, "n_tau": d2.N_TAU, "n_states": n},
        "tolerances": {"column": COLUMN_TOL, "stationarity": STATIONARITY_TOL,
                       "ratio_max": RATIO_MAX},
        "worst_arm_A": worst_a, "worst_arm_C": worst_c,
        "worst_stationarity_ratio": worst_ratio,
        # Diagnostic, NOT a criterion: worst-over-cases residual of P_M2 . P_M1^d for a ladder of
        # depths whose exact pi-invariance is guaranteed by construction.  Added after V1a failed,
        # so it is reported and never gated on.
        "roundoff_ladder": {str(d): v for d, v in sorted(ladder_worst.items())},
        "rows": rows, "checks": checks,
        "passed": bool(all(checks.values())),
    }


def v1b() -> dict:
    """``ArmC`` with ``M1_REPEATS = 1`` must reproduce ``Sampler`` bitwise on a short run.

    The run is small (``n_therm = 40``, ``n_meas = 120``) because the claim is exact, not
    statistical: either the duplicated sweep body is the production one or the two chains diverge at
    the first measurement.  Both chains are built from the same model, grid, lengths, amplitude,
    seed and ``p_complement`` as the D2 fixture.
    """
    class ArmC1(ArmC):
        M1_REPEATS = 1

    kwargs = dict(seed=7, p_complement=1.0)
    common = (d2.MODEL, d2.GRID, d2.LENGTHS, d2.AMPLITUDE)
    a = Sampler(*common, **kwargs).run(n_therm=40, n_meas=120, measure_every=1)
    c = ArmC1(*common, **kwargs).run(n_therm=40, n_meas=120, measure_every=1)

    channels = ("k_up", "k_dn", "l_up", "l_dn", "l_up_dn", "l_single", "sign")
    per_channel = {}
    for name in channels:
        same = bool(np.array_equal(np.asarray(getattr(a, name)), np.asarray(getattr(c, name))))
        per_channel[name] = {
            "identical": same,
            "n_differing": int(np.count_nonzero(
                np.asarray(getattr(a, name)) != np.asarray(getattr(c, name)))),
        }
    accept_same = bool(a.accept == c.accept)
    checks = {
        "all_channels_bitwise_identical": all(d["identical"] for d in per_channel.values()),
        "acceptance_counters_identical": accept_same,
        "n_meas_identical": int(a.n_meas) == int(c.n_meas),
    }
    return {
        "check": "V1b",
        "description": "ArmC with M1_REPEATS=1 reproduces Sampler bitwise (the duplicated sweep "
                       "body is faithful and the M1 multiplicity is the only delta)",
        "run": {"n_therm": 40, "n_meas": 120, "measure_every": 1, "seed": 7, "p_complement": 1.0,
                "beta": d2.BETA, "n_tau": d2.N_TAU},
        "channels": per_channel,
        "acceptance_counters_identical": accept_same,
        "checks": checks,
        "passed": bool(all(checks.values())),
    }


def v1c() -> dict:
    """Source-level diff of the two ``sweep`` bodies: exactly one added line, nothing removed."""
    base = _sweep_lines(Sampler.sweep)
    mod = _sweep_lines(ArmC.sweep)
    added = [ln for ln in mod if ln not in base]
    removed = [ln for ln in base if ln not in mod]
    from collections import Counter
    mult_added = Counter(mod) - Counter(base)
    mult_removed = Counter(base) - Counter(mod)
    checks = {
        "exactly_one_added_statement": list(mult_added.elements()) == [
            "for _ in range(self.M1_REPEATS):"],
        "nothing_removed_or_modified": len(list(mult_removed.elements())) == 0,
        "same_length_otherwise": len(mod) - len(base) == 1,
    }
    return {
        "check": "V1c",
        "description": "Sampler.sweep and ArmC.sweep differ by exactly the M1 loop header",
        "n_lines_sampler": len(base), "n_lines_armC": len(mod),
        "added": sorted(set(added)), "removed": sorted(set(removed)),
        "added_multiset": sorted(mult_added.elements()),
        "removed_multiset": sorted(mult_removed.elements()),
        "checks": checks,
        "passed": bool(all(checks.values())),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join(_ROOT, "docs",
                                                  "P6_E2_kernel_verification.json"))
    args = ap.parse_args(argv)

    results = [v1c(), v1b(), v1a()]  # cheapest first: a source typo should fail in a second
    v1c_result, v1b_result, v1a_result = results
    for r in results:
        print(f"{r['check']}: {'PASS' if r['passed'] else 'FAIL'}  {r['description']}")
    a, c = v1a_result["worst_arm_A"], v1a_result["worst_arm_C"]
    print(f"  V1a worst |colsum-1|  : A={a['column']:.3e}  C={c['column']:.3e}  (tol 1e-12)")
    print(f"  V1a worst |piP-pi|    : A={a['stationarity']:.3e}  C={c['stationarity']:.3e}  "
          f"(tol 1e-13)")
    print(f"  V1a ratio stat_C/stat_A: {v1a_result['worst_stationarity_ratio']:.3f}  (max 10)")
    print("  V1a round-off ladder (worst |piP-pi| over cases; NOT a criterion):")
    for d, v in v1a_result["roundoff_ladder"].items():
        print(f"      d={d:>2}  {v['n_matrix_products']} products  "
              f"|piP-pi|={v['stationarity']:.3e}  |colsum-1|={v['column']:.3e}")
    print(f"  V1b channels identical : "
          f"{sum(d['identical'] for d in v1b_result['channels'].values())}"
          f"/{len(v1b_result['channels'])}")
    print(f"  V1c added / removed    : {v1c_result['added_multiset']} / "
          f"{v1c_result['removed_multiset']}")

    payload = {
        "experiment": "P6-C/E2",
        "check": "V1 (distribution preservation under the arm-C proposal modification)",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "criteria": "docs/P6_E2_criteria.md §4 (written before this run)",
        "results": results,
        "passed": bool(all(r["passed"] for r in results)),
    }
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True)
    print(f"wrote {os.path.relpath(args.out, _ROOT)}")
    print(f"V1 overall: {'PASS' if payload['passed'] else 'FAIL'}")
    return 0 if payload["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
