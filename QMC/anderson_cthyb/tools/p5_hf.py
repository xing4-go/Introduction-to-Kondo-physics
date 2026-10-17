"""Hartree--Fock comparison for the P5 scan -- a *benchmark*, kept out of the solver.

Why this is a separate file and a separate artifact
---------------------------------------------------
``AGENTS.md``: "**No Hartree--Fock inside the CT-HYB solver.**  HF lives in ``hartree_fock.py`` and
is a benchmark only."  An earlier revision of ``src/phase_scan.py`` imported ``hartree_fock`` and
built this comparison inside ``run_point``, so every scan record carried an ``hf`` block.  That
made the mean-field approximation part of the solver's import graph, and the mandatory architecture
test ``tests/test_p4_hartree_fock.py::test_the_ct_hyb_solver_does_not_import_hartree_fock`` failed
on it.  The failure was correct: once the exact solver and the mean-field benchmark sit in one
module, "the two agree" stops being an independent check.

So the comparison moved here.  Direction of dependency:

    tools/p5_hf.py  ->  src/hartree_fock.py   (the benchmark)
    tools/p5_hf.py  ->  src/phase_scan.py     (to read the scan file back)
    src/phase_scan.py  ->  nothing from either

``results/p5_coarse.jsonl`` now contains solver output only; this tool writes
``results/p5_hf.json``, which the figure script reads for the HF panels.  Two artifacts, two
provenances, no circularity.

What is compared, and the trap the field names avoid
----------------------------------------------------
**Two different statements live in the output and the field names keep them apart.**

* ``U_c_linear_stability`` / ``above_U_c`` -- the spec eq. 4.4 criterion, ``U N_0(E_d) = 1``,
  located analytically.  This is the only thing the maps are allowed to use as a boundary.
* ``polarised_root_exists`` -- whether a polarised seed found *a* self-consistent root.  This is a
  separate observation and **is not a transition**.

They disagree, and the disagreement is measured, not hypothetical: at ``x = 0.25, y = 6``
(``eps_d = -1.5``, ``U = 6``) eq. 4.4 excludes an instability at any ``U`` -- ``analytic_critical_line``
returns NaN there because the instability band has half-width ``1/(2 pi)`` in ``x`` around ``1/2`` --
while the polarised seed converges to a root with ``m = 0.343``.  Reporting the second as though it
were the first is exactly the error ``AGENTS.md`` names ("Do not identify an arbitrary colour
threshold as a true phase transition").  ``polarised_root_exists`` is a property of *the seed*, and
at off-centre points the mean-field free energy there may not even be the lower one; nothing here
compares the two roots' energies, so nothing here says which is physical.  A mean-field boundary is
in any case not a boundary of the interacting model.

Usage
-----
    python tools/p5_hf.py --scan results/p5_coarse.jsonl --out results/p5_hf.json
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(_ROOT, "src"))

import hartree_fock as hf  # noqa: E402
import phase_scan as ps  # noqa: E402

#: Shipped into every record and into the artifact manifest.  The distinction it draws is the one
#: that decides whether the HF panel is a reference or a trap.
HF_CAVEAT = (
    "The HF boundary used in the maps is U_c from linear stability, U N_0(E_d) = 1 (spec eq. 4.4), "
    "and nothing else -- located analytically, never by watching a damped fixed-point iteration "
    "(finding F4). polarised_root_exists is a SEPARATE observation and is NOT a transition: the "
    "polarised seed converges to a self-consistent root at points the linear-stability criterion "
    "calls stable. Measured counterexample: x = 0.25, y = 6 (eps_d = -1.5, U = 6) has no U_c at "
    "any U from eq. 4.4 and a polarised root with m = 0.343. Root existence is not a phase "
    "boundary, and in any case a mean-field boundary is not a boundary of the interacting model. "
    "Nor is either root's energy compared with the other's here, so nothing in this file says "
    "which of the two mean-field solutions is the lower one."
)

__all__ = ["HF_CAVEAT", "hf_dict", "comparison", "build", "read", "sha256", "main"]


def hf_dict(res) -> dict:
    """One ``hartree_fock.Solution`` as a plain dict."""
    n_up, n_dn = float(res.n_up), float(res.n_dn)
    return {
        "n_up": n_up, "n_dn": n_dn, "n_d": n_up + n_dn,
        "D_occ": n_up * n_dn,
        # n_up + n_dn - 2 n_up n_dn, the same closed form the chain measures from segment lengths.
        # At the mean-field level the two spin sectors are independent, so this is the reference's
        # own value and not one imported from the solver.
        "M_loc^2": n_up + n_dn - 2.0 * n_up * n_dn,
        "m": float(res.m),
        "converged": bool(res.converged),
        "residual": float(res.residual),
        "n_iter": int(res.n_iter),
    }


def comparison(point: ps.Point) -> dict:
    """Hartree--Fock at ``point``, for the spec §8 comparison panels.

    Evaluated entirely separately from the chain: it never touches a ``Sampler``, a ``Chain`` or a
    determinant.  Both seeds are solved -- the symmetric one and a polarised one -- because running
    only one would make the reported ``m`` an artefact of the seed rather than a property of the
    reference.
    """
    sym = hf.solve(point.eps_d, point.U, point.beta, gamma=point.gamma, D=point.D)
    pol = hf.solve(point.eps_d, point.U, point.beta, gamma=point.gamma, D=point.D, seed=(0.9, 0.1))
    # ``analytic_critical_line`` returns NaN outside the mean-field wedge: the instability is a
    # band of half-width 1/(2 pi) in x centred on 1/2, not a line, and outside it there is no
    # instability at any U.  NaN is recorded as an explicit ``None`` rather than as a missing key,
    # so a consumer cannot mistake "undefined" for "not yet computed".
    u_c = hf.analytic_critical_line(point.x, gamma=point.gamma)
    u_c = None if (u_c is None or not math.isfinite(u_c)) else float(u_c)
    return {
        "params": point.as_dict(),
        "symmetric": hf_dict(sym),
        "polarised_seed": hf_dict(pol),
        "U_c_linear_stability": u_c,
        "above_U_c": bool(u_c is not None and point.U > u_c),
        "polarised_root_exists": bool(abs(pol.m) > 1e-6),
        "caveat": HF_CAVEAT,
    }


def sha256(path: str) -> str:
    """SHA-256 of a file, hex.  Public because ``tools/p5_figures.py`` checks it."""
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def build(scan_path: str, out_path: str) -> dict:
    """Compute the comparison at every point of ``scan_path`` and write ``out_path``."""
    scan = ps.read_scan(scan_path)
    points = {}
    for key, rec in sorted(scan["points"].items()):
        p = rec["params"]
        point = ps.point_of(p["x"], p["y"], p["beta"], int(p["n_tau"]), p["gamma"], p["D"])
        if point.key != key:
            # The key is derived from (x, y); a mismatch means the record's params and its key
            # disagree, and silently recomputing under the params would hide that.
            raise SystemExit(f"{scan_path}: record key {key!r} != point_of(params).key {point.key!r}")
        points[key] = comparison(point)
    artifact = {
        "manifest": {
            "source_scan": os.path.relpath(scan_path, _ROOT).replace(os.sep, "/"),
            "source_scan_sha256": sha256(scan_path),
            "n_points": len(points),
            "caveat": HF_CAVEAT,
            "note": (
                "Hartree--Fock is a BENCHMARK.  It is computed here, in tools/, and not in the "
                "solver: AGENTS.md forbids Hartree--Fock inside the CT-HYB solver, and an earlier "
                "revision of src/phase_scan.py violated that by embedding this block in every "
                "scan record.  Neither U_c_linear_stability nor polarised_root_exists is a phase "
                "boundary of the interacting model."
            ),
        },
        "points": points,
    }
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(artifact["manifest"], sort_keys=True) + "\n")
        for key in sorted(points):
            fh.write(json.dumps({"key": key, **points[key]}, sort_keys=True) + "\n")
    return artifact


def read(path: str) -> dict:
    """Read back an artifact written by :func:`build`.  ``{key: record}``."""
    points, manifest = {}, None
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            row = json.loads(line)
            if "key" not in row:  # the first line is the manifest
                manifest = row
                continue
            points[row.pop("key")] = row
    return {"manifest": manifest, "points": points}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--scan", required=True, help="scan file produced by tools/p5_run.py")
    ap.add_argument("--out", required=True, help="where to write the HF artifact")
    args = ap.parse_args(argv)

    art = build(args.scan, args.out)
    n_root = sum(1 for r in art["points"].values() if r["polarised_root_exists"])
    n_uc = sum(1 for r in art["points"].values() if r["U_c_linear_stability"] is not None)
    print(
        f"{args.scan} -> {args.out}: {art['manifest']['n_points']} points; "
        f"U_c defined at {n_uc} (the mean-field wedge x in [0.341, 0.659], so off-centre is None); "
        f"polarised root found at {n_root}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
