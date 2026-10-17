"""P6-C / E1 -- the A1/A2/A3 gates over the recovered series.

Three questions, three answers, none of them narrated:

**A1 -- deterministic reproducibility.**  The record rebuilt from the re-executed chains is compared
against the stored record in ``results/p5_coarse.jsonl``, field by field, over every scalar, string
and boolean the two share.  The predeclared rule is ``1e-12`` relative (plan §2.4).  Bitwise identity
is *reported* when it happens and never assumed: the comparison states separately how many values
were exactly equal as floats, because "reproduces to 1e-12" and "reproduces bit for bit" are
different claims and P5-R2 made the stronger one.

**A2 -- chain discrepancy.**  P6-B inferred the per-chain gap in ``<k_sigma>`` from two facts: the
stored order histogram is chain 0's, and the stored value is the pooled mean -- hence
``mean1 - mean0 = 2(V - h)``.  With both chains' series in hand that arithmetic becomes a
measurement, and the *inference itself* becomes checkable: (a) does the stored histogram equal
chain 0's empirical histogram exactly, and (b) does the measured gap equal ``2(V - h)``?  Both are
answered, and the gap now carries an error bar that the inference could not manufacture.

**A3 -- statistical reconstruction.**  Every stored ``estimate`` is recomputed from the series with
the fields ``phase_scan._estimate_dict`` drops: ``window``, ``plateau``, ``err_tau``,
``tau_int_error``.  That converts the audit's *bound* on which flag branch fired into a read, and
lets the three-way relation between the stored ``error``, ``err_tau`` and ``binning_error`` be
stated as a count rather than a claim.

Exit code is 0 only if A1 passes.  A2 and A3 failing is *reported*, not fatal: the plan's decision
rule says a failed A2 withdraws a P6-B finding and proceeds, and A3 has no pass/fail form.

Usage
-----
    python tools/p6_e1_analyze.py --p5 results/p5_coarse.jsonl --out results/ --docs docs/
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import phase_scan as ps  # noqa: E402

__all__ = ["flatten", "compare_records", "main"]

#: The predeclared A1 tolerance (plan §2.4).
A1_RTOL = 1e-12

#: Keys excluded from the A1 comparison, each for a stated reason.
A1_EXCLUDE_SUBSTRINGS = (
    # Wall time is a property of the machine state, not of the sampler; comparing it would fail
    # for a reason that has nothing to do with reproducibility.
    "wall_seconds",
)

#: The seven physics observables plus the sign, i.e. exactly the set ``observables_from_chains``
#: estimates and ``phase_scan._observables_dict`` writes.
OBSERVABLES = ("n_up", "n_dn", "D_occ", "M_loc^2", "chi_loc", "order_up", "order_dn",
               "mean_sign")


# ---------------------------------------------------------------------------- A1


def flatten(obj, prefix: str = "") -> dict:
    """``{"a": {"b": [1.0, 2.0]}}`` -> ``{"a.b[0]": 1.0, "a.b[1]": 2.0}``.

    A flat key->scalar map is what makes the A1 comparison *complete* rather than a checklist of
    fields someone remembered to compare: every leaf the two records share is compared, and a field
    added to one serialiser and not the other shows up as a key present on one side only.
    """
    out: dict = {}
    if isinstance(obj, dict):
        for k, v in obj.items():
            out.update(flatten(v, f"{prefix}.{k}" if prefix else str(k)))
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            out.update(flatten(v, f"{prefix}[{i}]"))
    elif isinstance(obj, bool):
        out[prefix] = obj
    elif isinstance(obj, (int, float, np.integer, np.floating)):
        out[prefix] = float(obj)
    else:
        out[prefix] = obj
    return out


def compare_records(stored: dict, recomputed: dict) -> dict:
    """Field-by-field A1 comparison of one point's stored and recomputed records."""
    a, b = flatten(stored), flatten(recomputed)
    shared = sorted(set(a) & set(b))
    compared = [k for k in shared
                if not any(s in k for s in A1_EXCLUDE_SUBSTRINGS)]
    only_stored = sorted(set(a) - set(b))
    only_recomputed = sorted(set(b) - set(a))

    n_bitwise, n_violations = 0, 0
    max_rel, max_rel_at = 0.0, "<none>"
    worst_abs, worst_abs_at = 0.0, "<none>"
    for k in compared:
        va, vb = a[k], b[k]
        if isinstance(va, bool) or isinstance(vb, bool) or isinstance(va, str) or isinstance(vb, str):
            if va != vb:
                n_violations += 1
            continue
        diff = abs(va - vb)
        if va == vb:
            n_bitwise += 1
        scale = max(abs(va), abs(vb))
        if scale > 0.0:
            rel = diff / scale
            if rel > max_rel:
                max_rel, max_rel_at = rel, f"{k}: stored={va!r} recomputed={vb!r}"
        else:
            rel = 0.0 if diff == 0.0 else float("inf")
            if diff > 0.0:
                n_violations += 1
        if diff > worst_abs:
            worst_abs, worst_abs_at = diff, f"{k}: stored={va!r} recomputed={vb!r}"
        if diff > A1_RTOL * scale:
            n_violations += 1
    return {
        "n_compared": len(compared),
        "n_bitwise_identical": n_bitwise,
        "n_violations": n_violations,
        "max_rel": max_rel,
        "max_rel_at": max_rel_at,
        "max_abs": worst_abs,
        "max_abs_at": worst_abs_at,
        "keys_only_in_stored": only_stored,
        "keys_only_in_recomputed": only_recomputed,
        "bitwise_identical": bool(n_bitwise == len(compared) and not only_stored
                                  and not only_recomputed),
        "pass": bool(n_violations == 0 and not only_stored and not only_recomputed),
    }


# ---------------------------------------------------------------------------- main


def load_e1(results_dir: str, shards: int) -> list:
    """Every E1 point payload, ordered by the E1 selection rather than by filename."""
    order = []
    for name in sorted(os.listdir(results_dir)):
        if name.startswith("p6_e1_x") and name.endswith(".json"):
            with open(os.path.join(results_dir, name), "r", encoding="utf-8") as fh:
                order.append(json.load(fh))
    order.sort(key=lambda p: (p["params"]["y"], p["params"]["x"]))
    return order


def merge_manifest(results_dir: str, shards: int) -> dict:
    """Merge ``p6_e1_manifest_shard*.json`` into ``results/p6_e1_manifest.json``."""
    merged = {"experiment": "P6-C/E1", "shards": [], "points": []}
    for i in range(shards):
        path = os.path.join(results_dir, f"p6_e1_manifest_shard{i}.json")
        if not os.path.exists(path):
            continue
        with open(path, "r", encoding="utf-8") as fh:
            part = json.load(fh)
        merged["shards"].append({"shard": part["shard"], "of": part["of"],
                                 "wall_seconds": part["wall_seconds"],
                                 "created_utc": part["created_utc"],
                                 "config_path": part["config_path"]})
        merged["points"].extend(part["points"])
    merged["points"].sort(key=lambda e: e["safe_key"])
    merged["total_wall_seconds"] = round(sum(e["wall_seconds"] for e in merged["points"]), 2)
    merged["source_digest"] = merged["points"][0]["source_digest"] if merged["points"] else None
    if merged["points"]:
        merged["selection"] = json.load(
            open(os.path.join(results_dir, "p6_e1_manifest_shard0.json"), encoding="utf-8")
        )["selection"]
    out = os.path.join(results_dir, "p6_e1_manifest.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(merged, fh, indent=2, sort_keys=True)
    return merged


def audit_implied_gaps(csv_path: str) -> dict:
    """``{(point, observable): (implied_gap, implied_rel, hist_mean)}`` from the P6-B audit CSV.

    The comparison target for A2 is the audit's *published* number, read back from its own artifact,
    not re-derived here: re-deriving it would test this file's arithmetic rather than the audit's
    claim.
    """
    out = {}
    if not os.path.exists(csv_path):
        return out
    with open(csv_path, "r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            if row["observable"] in ("order_up", "order_dn") and row["implied_chain_gap"]:
                out[(row["point"], row["observable"])] = (
                    float(row["implied_chain_gap"]),
                    float(row["implied_chain_gap_rel"]),
                    float(row["hist_mean"]),
                )
    return out


def write_chain_csv(path: str, payloads: list, audit: dict) -> list:
    """``docs/P6_E1_chain_comparison.csv`` -- one row per (point, spin) for the order observables."""
    rows = []
    for payload in payloads:
        point = payload["key"]
        x, y = payload["params"]["x"], payload["params"]["y"]
        for spin in ("up", "dn"):
            gap = payload["chain_gap"][spin]
            name = gap["observable"]
            a = audit.get((point, name), (float("nan"), float("nan"), float("nan")))
            c0 = payload["per_chain"]["chain0"]["estimates"][name]
            c1 = payload["per_chain"]["chain1"]["estimates"][name]
            rows.append({
                "point": point, "x": x, "y": y, "spin": spin, "observable": name,
                "chain0_mean": gap["chain0_mean"],
                "chain0_error": gap["chain0_error"],
                "chain0_tau_int": c0["tau_int"],
                "chain0_n_eff": c0["n_eff"],
                "chain1_mean": gap["chain1_mean"],
                "chain1_error": gap["chain1_error"],
                "chain1_tau_int": c1["tau_int"],
                "chain1_n_eff": c1["n_eff"],
                "pooled": gap["pooled"],
                "histogram_mean": gap["histogram_mean"],
                "histogram_n": gap["histogram_n"],
                "measured_gap": gap["measured_gap"],
                # Two normalisations, both stated because they are not the same number: the
                # symmetric one used throughout this analysis, and ``gap / mean(chain 0)``, which
                # is what the P6-B audit's ``implied_chain_gap_rel`` column used.  The *gaps* agree
                # exactly; only the denominators differ, so a reader comparing the two files must
                # not read the two percentages as a discrepancy.
                "measured_gap_rel_symmetric": gap["measured_gap_relative"],
                "measured_gap_over_chain0": (gap["measured_gap"] / gap["chain0_mean"]
                                             if gap["chain0_mean"] else float("nan")),
                "inferred_gap_2V_minus_h": gap["inferred_gap_from_2V_minus_h"],
                "audit_implied_gap": a[0],
                "audit_implied_gap_rel": a[1],
                "audit_hist_mean": a[2],
                "gap_minus_inference": gap["measured_gap"] - gap["inferred_gap_from_2V_minus_h"],
                "gap_over_combined_error": gap["gap_over_combined_error"],
                "histogram_equals_chain0": gap["histogram_equals_chain0"],
            })
    fields = list(rows[0].keys()) if rows else []
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    return rows


def write_reconstruction_csv(path: str, payloads: list, stored: dict) -> list:
    """``docs/P6_E1_statistical_reconstruction.csv`` -- stored versus recomputed statistics."""
    rows = []
    for payload in payloads:
        point = payload["key"]
        rec = stored.get(point, {}).get("observables", {})
        for name in OBSERVABLES:
            e = payload["estimates"][name]
            s = rec.get(name) or stored.get(point, {}).get("sign", {})
            rows.append({
                "point": point,
                "x": payload["params"]["x"], "y": payload["params"]["y"],
                "observable": name,
                "stored_value": s.get("value"),
                "stored_error": s.get("error"),
                "stored_binning_error": s.get("binning_error"),
                "stored_tau_int": s.get("tau_int"),
                "stored_n_eff": s.get("n_eff"),
                "stored_status": s.get("status"),
                "recomputed_value": e["value"],
                "recomputed_error_jackknife": e["error"],
                "recomputed_err_tau": e["err_tau"],
                "recomputed_binning_error": e["binning_error"],
                "tau_int": e["tau_int"],
                "tau_int_error": e["tau_int_error"],
                "window": e["window"],
                "window_limit": int(0.10 * e["n_samples"]),
                "plateau_lo": e["plateau"][0],
                "plateau_hi": e["plateau"][1],
                "n_eff": e["n_eff"],
                "n_samples": e["n_samples"],
                "status": e["status"],
                "window_branch": e["window_branch"],
                "estimator_branch": e["estimator_branch"],
                "max_of_two_holds": e["max_of_two_holds"],
                "error_lt_binning_error": bool(e["error"] < e["binning_error"]),
                "error_over_err_tau": e["error"] / e["err_tau"] if e["err_tau"] else float("nan"),
                "error_over_binning_error": (e["error"] / e["binning_error"]
                                             if e["binning_error"] else float("nan")),
            })
    fields = list(rows[0].keys()) if rows else []
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    return rows


def write_binning_csv(path: str, payloads: list, results_dir: str) -> list:
    """``docs/P6_E1_binning_plateau.csv`` -- whether the blocking curve has actually plateaued.

    ``binning_error`` is by construction the *last* point of the blocking curve, so it is a plateau
    value only if the curve has stopped rising there.  ``binning_error`` cannot check that itself --
    it defines the plateau as its own endpoint -- so the check has to be made from the curve, which
    is exactly what E1 recovered and the P5 artifact never stored.  The two columns that decide it
    are ``sigma_512_over_256`` (a ratio above 1 means still rising at the top of the ladder) and
    ``plateau_span`` (``hi - lo``; 0 means the "plateau" is a single point).
    """
    rows = []
    for payload in payloads:
        npz_path = os.path.join(results_dir, f"p6_e1_{payload['safe_key']}.npz")
        if not os.path.exists(npz_path):
            continue
        with np.load(npz_path) as z:
            for name in OBSERVABLES:
                if f"binning_var_{name}" not in z:
                    continue
                blocks = [int(b) for b in z[f"binning_blocks_{name}"]]
                sigma = {b: math.sqrt(max(float(v), 0.0))
                         for b, v in zip(blocks, z[f"binning_var_{name}"])}
                est = payload["estimates"][name]
                lo, hi = int(est["plateau"][0]), int(est["plateau"][1])
                s128, s256, s512 = (sigma.get(b, float("nan")) for b in (128, 256, 512))
                rows.append({
                    "point": payload["key"],
                    "x": payload["params"]["x"], "y": payload["params"]["y"],
                    "observable": name,
                    "n_samples": est["n_samples"],
                    "tau_int": est["tau_int"],
                    "window": est["window"],
                    "window_limit": int(0.10 * est["n_samples"]),
                    "b_max": max(blocks),
                    "sigma_128": s128, "sigma_256": s256, "sigma_512": s512,
                    "sigma_256_over_128": s256 / s128 if s128 else float("nan"),
                    "sigma_512_over_256": s512 / s256 if s256 else float("nan"),
                    "rising_at_top": bool(s256 and s512 and s512 > s256),
                    "plateau_lo": lo, "plateau_hi": hi, "plateau_span": hi - lo,
                    "binning_error": est["binning_error"],
                    "err_tau": est["err_tau"],
                    "error_jackknife": est["error"],
                    "status": est["status"],
                })
    fields = list(rows[0].keys()) if rows else []
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    return rows


def write_thermalisation_csv(path: str, payloads: list, results_dir: str) -> list:
    """``docs/P6_E1_thermalisation.csv`` -- is there a trend across the measurement blocks?

    E3's question, answered as far as E1's data can answer it.  The series is 3000-sweep
    thermalised, so a residual equilibration bias shows up as a *slope* in the per-block means
    rather than as an obvious initial transient.  A slope that is significant while ``tau_int`` is
    small is evidence for drift rather than correlation -- the two diagnostics are incompatible in
    that combination, which is what makes this table worth having next to the blocking curve.
    """
    rows = []
    for payload in payloads:
        npz_path = os.path.join(results_dir, f"p6_e1_{payload['safe_key']}.npz")
        if not os.path.exists(npz_path):
            continue
        with np.load(npz_path) as z:
            for i, chain_key in enumerate(sorted(payload["per_chain"])):
                ch = payload["per_chain"][chain_key]
                for name in ("n_up", "n_dn", "D_occ", "M_loc^2", "chi_loc",
                             "order_up", "order_dn"):
                    key = f"therm_ch{i}_{name}"
                    if key not in z:
                        continue
                    b = np.asarray(z[key], dtype=float)
                    if b.size < 3:
                        continue
                    t = np.arange(b.size, dtype=float)
                    slope, intercept = np.polyfit(t, b, 1)
                    resid = b - (slope * t + intercept)
                    s_slope = (math.sqrt(float(resid.var(ddof=2)) / float(((t - t.mean()) ** 2).sum()))
                               if b.size > 2 else float("nan"))
                    est = ch["estimates"][name]
                    rows.append({
                        "point": payload["key"],
                        "x": payload["params"]["x"], "y": payload["params"]["y"],
                        "chain": chain_key, "seed": ch["seed"], "observable": name,
                        "n_blocks": int(b.size),
                        "block_len": int(est["n_samples"] // b.size),
                        "block_mean_min": float(b.min()), "block_mean_max": float(b.max()),
                        "chain_mean": est["value"], "chain_error": est["error"],
                        "slope_per_block": float(slope),
                        "slope_sigma": s_slope,
                        "slope_over_sigma": abs(float(slope)) / s_slope if s_slope else float("nan"),
                        "total_drift_over_error":
                            abs(float(slope) * (b.size - 1)) / est["error"] if est["error"] else float("nan"),
                        "block0_minus_mean_over_error":
                            (float(b[0]) - est["value"]) / est["error"] if est["error"] else float("nan"),
                        "tau_int": est["tau_int"],
                        "drift_flag": bool(s_slope and abs(float(slope)) / s_slope > 3.0),
                    })
    fields = list(rows[0].keys()) if rows else []
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    return rows


def per_point_chains(payload: dict) -> list:
    """``[(chain_index, seed, tau_int by observable)]`` for the mixing table."""
    out = []
    for name, ch in sorted(payload["per_chain"].items()):
        out.append({"chain": name, "seed": ch["seed"],
                    "tau_int": {k: v["tau_int"] for k, v in ch["estimates"].items()},
                    "n_eff": {k: v["n_eff"] for k, v in ch["estimates"].items()},
                    "acceptance_insert_remove_up":
                        ch["acceptance"].get("insert_remove/up", {}).get("rate_incl_void"),
                    "acceptance_pair_complement_both":
                        ch["acceptance"].get("pair_complement/both", {}).get("rate_incl_void")})
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--p5", default=os.path.join(_ROOT, "results", "p5_coarse.jsonl"))
    ap.add_argument("--out", default=os.path.join(_ROOT, "results"))
    ap.add_argument("--docs", default=os.path.join(_ROOT, "docs"))
    ap.add_argument("--shards", type=int, default=2)
    args = ap.parse_args(argv)

    payloads = load_e1(args.out, args.shards)
    if not payloads:
        print("no E1 points found in", args.out)
        return 2
    manifest = merge_manifest(args.out, args.shards)
    stored = ps.read_scan(args.p5)["points"]
    audit = audit_implied_gaps(os.path.join(args.docs, "P6_point_diagnostics.csv"))

    print("=" * 78)
    print("P6-C / E1 -- A1: deterministic reproducibility")
    print(f"  comparison target : {args.p5} ({len(stored)} stored points)")
    print(f"  predeclared rule  : |a - b| <= {A1_RTOL:g} * max(|a|, |b|), every shared field")
    print("=" * 78)
    a1 = {}
    for payload in payloads:
        key = payload["key"]
        if key not in stored:
            print(f"  {key}: NOT IN STORED ARTIFACT -- cannot check A1")
            a1[key] = {"pass": False, "reason": "missing from stored artifact"}
            continue
        cmp_ = compare_records(stored[key], payload["reproduced_record"])
        a1[key] = cmp_
        print(f"  {key}")
        print(f"    fields compared          : {cmp_['n_compared']}")
        print(f"    bitwise identical        : {cmp_['n_bitwise_identical']}"
              f"{'  (ALL)' if cmp_['bitwise_identical'] else ''}")
        print(f"    violations at {A1_RTOL:g}  : {cmp_['n_violations']}")
        print(f"    max |rel|                : {cmp_['max_rel']:.3e}   at {cmp_['max_rel_at'][:110]}")
        if cmp_["keys_only_in_stored"]:
            print(f"    only in stored           : {cmp_['keys_only_in_stored'][:8]}")
        if cmp_["keys_only_in_recomputed"]:
            print(f"    only in recomputed       : {cmp_['keys_only_in_recomputed'][:8]}")
    a1_pass = all(v.get("pass") for v in a1.values())
    n_cmp = sum(v.get("n_compared", 0) for v in a1.values())
    n_bit = sum(v.get("n_bitwise_identical", 0) for v in a1.values())
    print(f"\n  A1 VERDICT: {'PASS' if a1_pass else 'FAIL'}  "
          f"({n_cmp} fields, {n_bit} bitwise identical, "
          f"{sum(v.get('n_violations', 0) for v in a1.values())} violations)")

    print()
    print("=" * 78)
    print("P6-C / E1 -- A2: chain discrepancy, measured against the P6-B inference")
    print("=" * 78)
    chain_rows = write_chain_csv(os.path.join(args.docs, "P6_E1_chain_comparison.csv"),
                                 payloads, audit)
    a2_ok = True
    for row in chain_rows:
        agree = abs(row["gap_minus_inference"]) <= 1e-9 * max(1.0, abs(row["measured_gap"]))
        a2_ok &= bool(agree and row["histogram_equals_chain0"])
        print(f"  {row['point']:24s} {row['spin']:>2s}  "
              f"m0={row['chain0_mean']:.6f}+-{row['chain0_error']:.4f}  "
              f"m1={row['chain1_mean']:.6f}+-{row['chain1_error']:.4f}  "
              f"gap={row['measured_gap']:+.6f} ({row['measured_gap_rel_symmetric']:+.1%} sym, "
              f"{row['measured_gap_over_chain0']:+.1%} of m0)  "
              f"2(V-h)={row['inferred_gap_2V_minus_h']:+.6f}  "
              f"audit={row['audit_implied_gap']:+.6f}  "
              f"gap/sigma={row['gap_over_combined_error']:+.1f}  "
              f"hist==chain0:{row['histogram_equals_chain0']}")
    print(f"\n  A2 VERDICT: {'PASS' if a2_ok else 'FAIL'}  "
          f"(measured gap == the inferred 2(V-h) at all {len(chain_rows)} pairs, and the stored "
          f"histogram is chain 0's in every case)")

    print()
    print("=" * 78)
    print("P6-C / E1 -- A3: statistical reconstruction")
    print("=" * 78)
    recon_rows = write_reconstruction_csv(
        os.path.join(args.docs, "P6_E1_statistical_reconstruction.csv"), payloads, stored)
    n_lt = sum(1 for r in recon_rows if r["error_lt_binning_error"])
    n_win = sum(1 for r in recon_rows if r["window_branch"])
    n_est = sum(1 for r in recon_rows if r["estimator_branch"])
    n_flagged = sum(1 for r in recon_rows if r["status"] != "OK")
    n_m2 = sum(1 for r in recon_rows if r["max_of_two_holds"])
    print(f"  rows (5 points x 8 observables)      : {len(recon_rows)}")
    print(f"  stored error < binning_error         : {n_lt}")
    print(f"  window branch fired                  : {n_win}")
    print(f"  estimator-disagreement branch fired  : {n_est}")
    print(f"  flagged INSUFFICIENT                 : {n_flagged}")
    print(f"  error == max(err_tau, err_bin) holds : {n_m2}/{len(recon_rows)}")
    print(f"  largest window / N                   : "
          f"{max(r['window'] / r['n_samples'] for r in recon_rows):.4f} "
          f"(limit 0.10)")

    print()
    print("  per-chain correlation times and the mixing counters they track:")
    for payload in payloads:
        for ch in per_point_chains(payload):
            print(f"    {payload['key']:24s} {ch['chain']} seed={ch['seed']}  "
                  f"tau(order_up)={ch['tau_int']['order_up']:8.1f}  "
                  f"tau(order_dn)={ch['tau_int']['order_dn']:8.1f}  "
                  f"tau(n_up)={ch['tau_int']['n_up']:7.1f}  "
                  f"tau(chi_loc)={ch['tau_int']['chi_loc']:7.1f}  "
                  f"insert_remove={ch['acceptance_insert_remove_up']:.4f}")

    print()
    print("  is the blocking 'plateau' a plateau?  (sigma at the top of the ladder)")
    binning_rows = write_binning_csv(
        os.path.join(args.docs, "P6_E1_binning_plateau.csv"), payloads, args.out)
    n_rising = sum(1 for r in binning_rows if r["rising_at_top"])
    n_span0 = sum(1 for r in binning_rows if r["plateau_span"] == 0)
    print(f"    rows: {len(binning_rows)}; sigma(512) > sigma(256): {n_rising}; "
          f"plateau_span == 0: {n_span0}")
    print(f"    ratio sigma(512)/sigma(256) ranges "
          f"{min(r['sigma_512_over_256'] for r in binning_rows):.3f}.."
          f"{max(r['sigma_512_over_256'] for r in binning_rows):.3f}")
    for r in binning_rows:
        if r["observable"] in ("n_up", "order_up", "order_dn"):
            print(f"    {r['point']:24s} {r['observable']:9s} "
                  f"tau_int={r['tau_int']:8.1f} window={r['window']:6d}  "
                  f"sigma: 128={r['sigma_128']:.5f} 256={r['sigma_256']:.5f} "
                  f"512={r['sigma_512']:.5f}  r2={r['sigma_512_over_256']:.3f}  "
                  f"plateau=[{r['plateau_lo']},{r['plateau_hi']}] "
                  f"({r['status']})")

    print()
    print("  thermalisation: slope of the block means, in units of its own error")
    therm_rows = write_thermalisation_csv(
        os.path.join(args.docs, "P6_E1_thermalisation.csv"), payloads, args.out)
    n_drift = sum(1 for r in therm_rows if r["drift_flag"])
    print(f"    rows: {len(therm_rows)}; |slope| > 3 sigma: {n_drift}")
    worst = sorted(therm_rows, key=lambda r: -r["slope_over_sigma"])[:8]
    for r in worst:
        print(f"    {r['point']:24s} {r['chain']} {r['observable']:9s} "
              f"slope={r['slope_per_block']:+.5f}/block  {r['slope_over_sigma']:5.1f} sigma  "
              f"total={r['total_drift_over_error']:5.2f} x err  tau_int={r['tau_int']:7.1f}")

    summary = {
        "a1_pass": a1_pass,
        "a1": {k: {kk: vv for kk, vv in v.items() if kk != "keys_only_in_stored"} for k, v in a1.items()},
        "a2_pass": bool(a2_ok),
        "a3": {"n_rows": len(recon_rows), "n_error_lt_binning": n_lt,
               "n_window_branch": n_win, "n_estimator_branch": n_est,
               "n_flagged": n_flagged, "n_max_of_two_holds": n_m2,
               "n_binning_rising_at_top": n_rising, "n_binning_plateau_span_zero": n_span0,
               "n_thermalisation_rows": len(therm_rows), "n_thermalisation_drift_3sigma": n_drift},
        "manifest": {"points": len(manifest["points"]),
                     "total_wall_seconds": manifest["total_wall_seconds"]},
    }
    with open(os.path.join(args.out, "p6_e1_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True)

    print()
    print(f"  A1 {'PASS' if a1_pass else 'FAIL'}; A2 {'PASS' if a2_ok else 'FAIL'}; "
          f"A3 reconstructed ({len(recon_rows)} rows).")
    print(f"  wrote docs/P6_E1_chain_comparison.csv, "
          f"docs/P6_E1_statistical_reconstruction.csv, docs/P6_E1_binning_plateau.csv, "
          f"docs/P6_E1_thermalisation.csv, results/p6_e1_manifest.json")
    return 0 if a1_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
