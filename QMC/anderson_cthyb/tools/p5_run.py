"""Run the P5 (x, y) scan, or one shard of it, from a JSON config.

Usage
-----
    python tools/p5_run.py --config config/p5_coarse.json --out results/p5_coarse.jsonl
    python tools/p5_run.py --config config/p5_coarse.json --out results/shard0.jsonl \
                           --shard 0 --count 2

The scan is split into interleaved shards so that it can be run on the two concurrent workers
the resource rules allow.  Each shard owns its own output file; :func:`merge` reads them back
together.  Every completed point is appended and ``fsync``-ed as it finishes, so a shard stopped
by the time budget keeps everything it has done and a re-run resumes rather than restarts.

``--limit`` bounds the number of *new* points in one invocation.  It exists so that a long scan
is advanced in bounded increments rather than in one unbounded loop.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))

import phase_scan as ps  # noqa: E402


def config_from_json(path: str) -> tuple:
    """``(ScanConfig, x_values, y_values)`` from the JSON file, with unknown keys refused."""
    with open(path, "r", encoding="utf-8") as fh:
        raw = json.load(fh)
    raw = {k: v for k, v in raw.items() if not k.startswith("_")}
    x = tuple(raw.pop("x"))
    y = tuple(raw.pop("y"))
    known = set(ps.ScanConfig.__dataclass_fields__)
    unknown = set(raw) - known
    if unknown:
        # A silently ignored key is a config that does not mean what it says, and the whole point
        # of writing the config down is that a later reader can see what was actually run.
        raise SystemExit(f"{path}: unknown config keys {sorted(unknown)}; known: {sorted(known)}")
    return ps.ScanConfig(**raw), x, y


def merge(paths, out_path: str) -> dict:
    """Merge shard files into one, refusing to reconcile two different configs."""
    manifest, points = None, {}
    for path in paths:
        scan = ps.read_scan(path)
        if scan["manifest"] is None:
            continue
        if manifest is None:
            manifest = scan["manifest"]
        elif scan["manifest"] != manifest:
            raise SystemExit(
                f"{path}: manifest differs from {paths[0]}'s -- refusing to merge shards that "
                f"were not run with the same resolved config"
            )
        points.update(scan["points"])
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(manifest, sort_keys=True) + "\n")
        for key in sorted(points):
            fh.write(json.dumps(points[key], sort_keys=True) + "\n")
    return {"manifest": manifest, "points": points, "path": out_path}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    # Not required: the merge path reads its config out of the shard manifests, and demanding a
    # --config there made the documented merge command exit 2 before it could reach merge().
    ap.add_argument("--config")
    ap.add_argument("--out", required=True)
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--count", type=int, default=1)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--merge", nargs="*", default=None,
                    help="merge these shard files into --out instead of running anything")
    args = ap.parse_args(argv)

    if args.merge is not None:
        out = merge(args.merge, args.out)
        print(f"merged {len(args.merge)} shard(s) -> {args.out}: {len(out['points'])} points")
        return 0

    if args.config is None:
        ap.error("--config is required unless --merge is given")
    config, x_values, y_values = config_from_json(args.config)
    points = [ps.point_of(x, y, config.beta, config.n_tau, config.gamma, config.D)
              for y in y_values for x in x_values]
    shard = ps._shard(points, args.shard, args.count)
    print(
        f"{args.config}: {len(points)} points, shard {args.shard}/{args.count} owns {len(shard)}; "
        f"beta={config.beta} n_tau={config.n_tau} h={config.beta / config.n_tau:.5f} "
        f"D={config.D} Gamma={config.gamma} N_b={config.n_bath}",
        flush=True,
    )
    result = ps.run_scan(points, config, args.out, shard=(args.shard, args.count),
                         limit=args.limit)
    print(f"shard {args.shard}/{args.count}: {result}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
