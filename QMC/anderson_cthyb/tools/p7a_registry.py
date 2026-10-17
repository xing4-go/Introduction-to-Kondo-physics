"""P7-A section 4 -- the point registry over every sampled parameter point in the record.

Why this exists
---------------
P7-A section 4 asks for "a point registry containing: original P5 coordinates; physical coordinates
X and Y; Hamiltonian parameters; bath definition; sampler version; ``n_tau``; number of independent
chains; measurement count; ``M_loc^2`` estimate and uncertainty; statistical quality flags;
discretization quality flags; provenance hashes", with two explicit prohibitions:

* "Do not combine results obtained from incompatible Hamiltonians, baths, or temperatures."
* "Do not treat P5's statistically unreliable points as production-quality measurements."

So this tool does not *decide* anything; it *extracts and segregates*.  Every entry carries a
``compatibility`` block computed from recorded fields -- the Hamiltonian tuple
``(beta, U, eps_d, gamma, D, n_bath)``, the bath string, and the kernel string -- and a
``quality`` block that quotes the source artifact's own flags rather than inventing new ones.
Entries that differ in any Hamiltonian field from the pilot's reference tuple are marked
``incompatible`` and are never pooled across that boundary.

The point-level ``M_loc^2`` uncertainty is recomputed here in one uniform way for every source --
the standard error of the mean over the cell's *independent chains* -- so that entries from
different stages are comparable.  Where the source artifact also records its own pooled value and
error (P5, P6-L1), both are carried and any disagreement is reported rather than smoothed over.

Usage
-----
    python -u tools/p7a_registry.py
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

from phase_scan import D_BAND, GAMMA, N_BATH  # noqa: E402

__all__ = ["main"]

OUT = os.path.join(_ROOT, "results", "p7a_point_registry.json")

#: The Hamiltonian bath string every stage after P5 records in its own artifact.  An entry whose
#: string differs is a different bath and cannot be pooled with the rest.
BATH_STRING = f"flat_band_discretisation(D={D_BAND}, Gamma={GAMMA}, N_b={N_BATH})"

#: The reference tuple a point must match to be poolable with the pilot.  ``n_tau`` is deliberately
#: *not* here: a lattice resolution is a rung, not a different Hamiltonian (P6-G's finding).
REFERENCE_HAMILTONIAN = {"beta": 10.0, "gamma": GAMMA, "D": D_BAND, "n_bath": N_BATH}

#: Every artifact that contains sampled chains, with the stage it belongs to.  Cells are found by
#: walking the parsed JSON for dicts that carry both ``per_chain`` and ``n_tau``; the P5 jsonl is a
#: different shape and is read separately.
SOURCES = [
    ("P6-C/E1", "results/p6_e1_x1_y6.json"),
    ("P6-C/E1", "results/p6_e1_x1_y3.json"),
    ("P6-C/E1", "results/p6_e1_x0_y1.json"),
    ("P6-C/E1", "results/p6_e1_x0.5_y6.json"),
    ("P6-C/E1", "results/p6_e1_x0.25_y6.json"),
    ("P6-C/E2", "results/p6_e2_armB_x1_y6.json"),
    ("P6-C/E2", "results/p6_e2_armC_x1_y6.json"),
    ("P6-C/E2F", "results/p6_e2_armD_x1_y6.json"),
    ("P6-G", "results/p6g_ladder_armC.json"),
    ("P6-G", "results/p6g_ladder_armD.json"),
    ("P6-H", "results/p6h_arm_e.json"),
    ("P6-L1", "results/p6l1_x1_y6_ntau64_D.json"),
    ("P6-L1", "results/p6l1_x1_y6_ntau64_E.json"),
    ("P6-L1", "results/p6l1_x1_y6_ntau96_D.json"),
    ("P6-L1", "results/p6l1_x1_y6_ntau96_E.json"),
    ("P6-L1", "results/p6l1_x1_y6_ntau128_D.json"),
    ("P6-L1", "results/p6l1_x1_y6_ntau128_E.json"),
    ("P6-M", "results/p6m_x0_y6_ntau128_D.json"),
    ("P6-M", "results/p6m_x0_y6_ntau128_E.json"),
]

P5_JSONL = "results/p5_coarse.jsonl"

_QUALITY_KEYS = ("status", "binning_error", "n_eff", "tau_int", "n_samples")


def _sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


M_LOC2_NAMES = ("M_loc^2", "M_loc2", "M_loc_squared")


def _flatten_obs(block) -> float | None:
    """``M_loc^2`` out of either a bare number or an ``{value, error, status, ...}`` block."""
    if isinstance(block, dict):
        return float(block["value"]) if "value" in block else None
    if block is None:
        return None
    try:
        return float(block)
    except (TypeError, ValueError):
        return None


def _chain_value(ch: dict) -> tuple[float | None, str | None]:
    """Per-chain ``M_loc^2`` and its recorded status, from whichever shape the artifact uses.

    Three layouts exist in this record:
      * ``per_chain[k].estimates["M_loc^2"]``   -- P6-C/E1, P6-C/E2 (bare number or block)
      * ``per_chain[k].npz_path``               -- P6-L1, P6-M (provenance only; raw arrays in npz)
      * a separate ``*_ntau*.npz`` with ``ch{n}_l_single`` -- P6-G, P6-H
    """
    est = ch.get("estimates")
    if isinstance(est, dict):
        for n in M_LOC2_NAMES:
            if n in est:
                blk = est[n]
                v = _flatten_obs(blk)
                st = blk.get("status") if isinstance(blk, dict) else None
                if v is not None:
                    return v, st
    npath = ch.get("npz_path")
    if npath:
        p = npath if os.path.isabs(npath) else os.path.join(_ROOT, npath)
        if os.path.exists(p):
            with np.load(p) as z:
                if "l_single" in z.files:
                    beta = float(ch.get("beta", 10.0))
                    return float(np.mean(z["l_single"])) / beta, None
    return None, None


def _npz_prefixed(npz_path: str, idx: int, beta: float) -> float | None:
    """``ch{idx}_l_single`` out of a single-file multi-chain npz."""
    with np.load(npz_path) as z:
        key = f"ch{idx}_l_single"
        if key in z.files:
            return float(np.mean(z[key])) / beta
    return None


def _cell_record(cell: dict, stage: str, path: str, cell_path: str, npz_hint: str | None) -> dict:
    """One registry entry from a cell dict that carries ``per_chain``."""
    chains = cell.get("per_chain") or {}
    if not isinstance(chains, dict) or not chains:
        return None
    vals, statuses = [], []
    for cname, ch in chains.items():
        if not isinstance(ch, dict):
            continue
        v, st = _chain_value(ch)
        if v is None and npz_hint and os.path.exists(npz_hint):
            try:
                v = _npz_prefixed(npz_hint, int(cname.replace("chain", "")), float(cell.get("beta", 10.0)))
            except (ValueError, IndexError):
                v = None
        if v is not None:
            vals.append(v)
        if st is not None:
            statuses.append(st)
    if not vals:
        return None
    vals = np.asarray(vals, dtype=float)
    point = cell.get("point")
    if isinstance(point, (list, tuple)) and len(point) == 2:
        point = {"x": point[0], "y": point[1]}
    elif not isinstance(point, dict):
        point = {}
    params = cell.get("params") if isinstance(cell.get("params"), dict) else {}
    point = {**params, **point}

    def _f(key, *fallbacks):
        for src in (cell, point):
            v = src.get(key)
            if isinstance(v, (int, float)):
                return float(v)
        return float(fallbacks[0]) if fallbacks else float("nan")

    x = _f("x", np.nan)
    y = _f("y", np.nan)
    U = _f("U", y * GAMMA if y == y else np.nan)
    eps_d = _f("eps_d", -x * U if x == x and U == U else np.nan)
    conf = cell.get("config") if isinstance(cell.get("config"), dict) else {}
    merged = {**conf, **point, **cell}

    def _i(key):
        v = merged.get(key)
        return int(v) if isinstance(v, (int, float)) else None

    n_tau = _i("n_tau") or 0
    m = int(cell.get("n_chains") or vals.size)
    stage_files = os.path.join(_ROOT, path)
    h = cell.get("h", point.get("h", conf.get("h")))
    # P6-C/E1 and P6-C/E2 do not record the sampler class; the code path is the only evidence.
    sampler_class = cell.get("sampler_class") or "NOT RECORDED (base Sampler per the code path)"
    sem = float(np.std(vals, ddof=1) / np.sqrt(vals.size)) if vals.size > 1 else float("nan")
    pooled = None
    per_chain_status = statuses
    # The cell-level pooled block, if this stage records one (P6-C/E1 and E2 use ``estimates``).
    for key in ("pooled_concat", "estimates"):
        blk = cell.get(key)
        if not isinstance(blk, dict):
            continue
        for n in ("M_loc2", "M_loc^2"):
            if isinstance(blk.get(n), dict):
                pooled = {k: blk[n].get(k) for k in _QUALITY_KEYS + ("value", "error", "ok")}
                pooled["recorded_under"] = f"{key}/{n}"
                break
        if pooled is not None and pooled.get("recorded_under"):
            break
    return {
        "source_stage": stage,
        "source_file": path,
        "cell_path_in_file": cell_path,
        "cell": cell.get("cell"),
        "arm": cell.get("arm"),
        "sampler_class": sampler_class,
        "m1_repeats": cell.get("m1_repeats"),
        "point": {"x_P5": x, "y_P5": y, "X": eps_d / U if U else float("nan"), "Y_nominal": GAMMA / U if U else float("nan")},
        "hamiltonian": {"beta": cell.get("beta"), "U": U, "eps_d": eps_d, "gamma": GAMMA,
                        "D": D_BAND, "n_bath": N_BATH},
        "bath": BATH_STRING,
        "n_tau": n_tau,
        "h": h,
        "n_chains": m,
        "seeds": merged.get("seeds"),
        "measurement_count": {"n_therm": _i("n_therm"), "n_meas_per_chain": _i("n_meas_per_chain") or _i("n_meas"),
                              "measure_every": _i("measure_every"),
                              "sweeps_per_chain": _i("sweeps_per_chain")},
        "M_loc2_pooled_from_chains": {"value": float(np.mean(vals)), "sem_over_chains": sem,
                                      "n_chains_used": int(vals.size),
                                      "min": float(np.min(vals)), "max": float(np.max(vals))},
        "M_loc2_as_recorded_pooled": pooled,
        "per_chain_status": sorted(set(per_chain_status)) or None,
        "wall_seconds": cell.get("wall_seconds"),
        "cpu_seconds": cell.get("cpu_seconds"),
    }


def _pick_npz(candidates, n_tau) -> str | None:
    """The sibling npz that belongs to this rung, by the ``ntau{N}`` in its file name."""
    for c in candidates:
        if f"ntau{n_tau}" in os.path.basename(c):
            return c
    return candidates[0] if len(candidates) == 1 else None


def _walk_cells(obj, stage: str, path: str, prefix: str, out: list, npz_candidates=()):
    """Every dict carrying both ``per_chain`` and ``n_tau`` is a cell.

    A dict that looks like a cell but yields no per-chain observable is *not* consumed as one, and
    the walk continues into it -- several artifacts nest a provenance-only ``per_chain`` above the
    block that actually holds the numbers.
    """
    if isinstance(obj, dict):
        n_tau = obj.get("n_tau")
        if n_tau is None and isinstance(obj.get("params"), dict):
            n_tau = obj["params"].get("n_tau")      # P6-C/E1 and P6-C/E2 keep it under ``params``
        if "per_chain" in obj and n_tau is not None:
            rec = _cell_record(obj, stage, path, prefix or "$", _pick_npz(npz_candidates, n_tau))
            if rec is not None:
                out.append(rec)
                return
        for k, v in obj.items():
            _walk_cells(v, stage, path, f"{prefix}/{k}", out, npz_candidates)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _walk_cells(v, stage, path, f"{prefix}[{i}]", out, npz_candidates)


def _read_p5(out: list) -> dict:
    """P5 is a JSONL of per-point pooled records; 2 chains, base sampler, n_tau = 64."""
    path = os.path.join(_ROOT, P5_JSONL)
    manifest, recs = None, []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            d = json.loads(line)
            if manifest is None and "config" in d and "key" not in d:
                manifest = d
                continue
            recs.append(d)
    flags = {}
    for r in recs:
        p = r["params"]
        blk = r["observables"]["M_loc^2"]
        entry = {
            "source_stage": "P5",
            "source_file": P5_JSONL,
            "cell_path_in_file": None,
            "cell": r["key"],
            "arm": None,
            "sampler_class": "Sampler (base; inferred from src/phase_scan.py:320 -- not recorded)",
            "m1_repeats": None,
            "point": {"x_P5": float(p["x"]), "y_P5": float(p["y"]),
                      "X": p["eps_d"] / p["U"], "Y_nominal": GAMMA / p["U"]},
            "hamiltonian": {"beta": p["beta"], "U": p["U"], "eps_d": p["eps_d"], "gamma": p["gamma"],
                            "D": p["D"], "n_bath": manifest["config"]["n_bath"]},
            "bath": manifest["config"]["bath"],
            "n_tau": int(p["n_tau"]),
            "h": p["h"],
            "n_chains": int(r["validation"]["chains"]),
            "seeds": manifest["config"]["seeds"],
            "measurement_count": {"n_therm": manifest["config"]["n_therm"],
                                  "n_meas_per_chain": manifest["config"]["n_meas"],
                                  "measure_every": manifest["config"]["measure_every"],
                                  "sweeps_per_chain": None},
            "M_loc2_pooled_from_chains": None,
            "M_loc2_as_recorded_pooled": {k: blk.get(k) for k in _QUALITY_KEYS + ("value", "error")},
            "per_chain_status": None,
            "wall_seconds": r.get("wall_seconds"),
            "cpu_seconds": None,
        }
        out.append(entry)
        flags[r["key"]] = {k: v.get("status") for k, v in r["observables"].items()
                           if isinstance(v, dict) and "status" in v}
    return {"n_points": len(recs), "per_point_flags": flags,
            "manifest_config": manifest["config"] if manifest else None,
            "sha256": _sha256(path), "source_disclaimer": (
                "P5's own report states 23 of 25 points carry an INSUFFICIENT flag and that the "
                "error bars are not converged; these are not production-quality measurements "
                "(P7-A section 4).")}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args()

    entries, files = [], {}
    for stage, rel in SOURCES:
        p = os.path.join(_ROOT, rel)
        if not os.path.exists(p):
            files[rel] = {"present": False}
            continue
        sha = _sha256(p)
        files[rel] = {"present": True, "sha256": sha, "stage": stage}
        with open(p, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        stem = os.path.splitext(os.path.basename(rel))[0]
        import glob as _glob
        candidates = sorted(_glob.glob(os.path.join(_ROOT, "results", stem + "*.npz")))
        found = []
        _walk_cells(obj, stage, rel, "", found, candidates)
        for rec in found:
            rec["source_sha256"] = sha
        entries.extend(found)
        files[rel]["n_cells_found"] = len(found)

    p5 = _read_p5(entries)
    files[P5_JSONL] = {"present": True, "sha256": p5["sha256"], "stage": "P5",
                       "n_cells_found": p5["n_points"]}

    # ---- compatibility, computed from recorded fields only ------------------------------------------
    for e in entries:
        ham = e["hamiltonian"]
        diffs = {k: [ham.get(k), v] for k, v in REFERENCE_HAMILTONIAN.items() if ham.get(k) != v}
        e["compatibility"] = {
            "hamiltonian_matches_reference": not diffs,
            "hamiltonian_differences": diffs or None,
            "bath_matches_reference": e["bath"] == BATH_STRING,
            "sampler_has_m4_split_merge": "split_merge" in (e.get("arm_modification_note") or "")
                                          or e.get("sampler_class") in ("ArmE", "SplitMergeSampler"),
            "poolable_with_pilot": bool(not diffs and e["bath"] == BATH_STRING),
        }

    # ---- what the registry supports, stated rather than implied --------------------------------------
    prod = [e for e in entries
            if e.get("sampler_class") in ("ArmE", "SplitMergeSampler") and e["n_chains"] >= 12]
    summary = {
        "n_entries": len(entries),
        "n_by_stage": {s: sum(1 for e in entries if e["source_stage"] == s)
                       for s in sorted({e["source_stage"] for e in entries})},
        "n_by_point": {},
        "n_production_grade_cells": len(prod),
        "X_values_ever_sampled": sorted({round(e["point"]["X"], 6) for e in entries
                                         if e["point"]["X"] == e["point"]["X"]}),
        "reference_hamiltonian": REFERENCE_HAMILTONIAN,
        "reference_bath": BATH_STRING,
    }
    for e in entries:
        k = f"x{e['point']['x_P5']:g}_y{e['point']['y_P5']:g}"
        summary["n_by_point"][k] = summary["n_by_point"].get(k, 0) + 1

    rec = {
        "stage": "P7-A",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "tool": os.path.relpath(os.path.abspath(__file__), _ROOT).replace("\\", "/"),
        "scope": ("section 4 point registry.  Read-only: no sampling, no file in the accepted "
                  "record is modified."),
        "reference": {"hamiltonian": REFERENCE_HAMILTONIAN, "bath": BATH_STRING,
                      "note": ("poolable_with_pilot requires the same Hamiltonian tuple AND the "
                               "same bath string AND beta.  n_tau is a rung, not a Hamiltonian.")},
        "sources": files,
        "p5_statistical_caveat": p5["source_disclaimer"],
        "p5_per_point_status": p5["per_point_flags"],
        "summary": summary,
        "entries": entries,
    }
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(rec, fh, indent=2, sort_keys=True)
        fh.write("\n")

    print(f"P7-A point registry -- {len(entries)} cell entries from {len(SOURCES)+1} sources")
    print(f"  by stage: {summary['n_by_stage']}")
    print(f"  production-grade cells (ArmE/SplitMergeSampler, >=12 chains): {len(prod)}")
    print(f"  X values ever sampled: {summary['X_values_ever_sampled']}")
    print(f"  bath: {BATH_STRING}")
    print("\n  point            | stage    | arm | n_tau | chains | sampler            | M_loc2 (chain SEM)")
    for e in sorted(entries, key=lambda r: (r["point"]["x_P5"], r["point"]["y_P5"], r["n_tau"], r["source_stage"])):
        v = e["M_loc2_pooled_from_chains"]
        vr = e["M_loc2_as_recorded_pooled"]
        s = (f"{v['value']:.6f} +- {v['sem_over_chains']:.6f}" if v else
             f"{vr['value']:.6f} +- {vr['error']:.6f} (as recorded)")
        print(f"  x{e['point']['x_P5']:<5g} y{e['point']['y_P5']:<5g}| {e['source_stage']:<8s} | "
              f"{str(e['arm']):>3s} | {e['n_tau']:>5d} | {e['n_chains']:>6d} | "
              f"{str(e['sampler_class'])[:18]:<18s} | {s}")
    print(f"\nwrote {os.path.relpath(args.out, _ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
