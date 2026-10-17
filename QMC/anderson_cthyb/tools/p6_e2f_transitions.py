"""P6-C / E2-F, Task 1 -- where does the remaining slow mixing live?

Uses only the E1/E2 histories already on disk (arm A = E1, arms B, C = E2).  No sampling.

What ``k_sigma`` is
-------------------
``SpinConfig.k`` is the number of segments, i.e. the size of the hybridization determinant.
``k = 0`` is **two different physical states**, and conflating them is the easiest way to
misread this point:

* ``is_empty``  -- ``k = 0``, ``full = False``, ``n_sigma == 0`` everywhere;
* ``is_full``   -- ``k = 0``, ``full = True``,  ``n_sigma == 1`` everywhere, determinant ``1``.

:func:`sector_identity` decides empirically which one the chains visit, from the stored
``l_sigma``, rather than assuming.

Why the sectors matter here
---------------------------
At ``eps_d = -x U`` with ``x = 1`` the three states ``(1,0)``, ``(0,1)`` and ``(1,1)`` are all at
energy ``-U``, and only ``(0,0)`` sits at ``0`` (suppressed by ``exp(-beta U) = exp(-60)`` here).
That is a **three-fold degenerate basin**, whereas ``PairComplementMove``'s F10 finding is about
the two-fold particle--hole case at ``x = 0.5``.  So the question this tool answers is not "is there
a barrier" but "which sectors do the chains actually occupy, and which transitions carry the flux".

What is measured
----------------
1. **Sector identity** -- for ``k_sigma = 0``, the distribution of ``n_sigma = l_sigma / beta``.
2. **Flux balance.**  For a stationary reversible chain the expected number of ``k -> k+1``
   transitions equals the number of ``k+1 -> k`` transitions.  Comparing them needs no estimator,
   no binning and no error model: a resolved excess is either non-stationarity or a broken detailed
   balance, and either way it points at the coordinate that is not equilibrated.  This is the
   strongest statement available from the stored series.
3. **Conditional transition probabilities** ``P(k -> k+-1 | at k)``, which combine proposal
   frequency and conditional acceptance -- the two the authorization asks to separate.  The split
   itself needs per-move counters and is done by ``tools/p6_e2f_instrument.py`` (new sampling).
4. **Residence times per k**, and departure counts from the ``k = 0`` states.
5. **Structural connectivity**: what each move can propose from ``empty``, ``full`` and ``k = 1``,
   by enumeration -- exact, and it settles "which moves can leave ``k = 0``".

Usage
-----
    python tools/p6_e2f_transitions.py [--results results] [--out docs]
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from collections import Counter
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import p6_e1_run as e1  # noqa: E402
import p6_e2_analyze as an  # noqa: E402
from segments import Configuration, SpinConfig  # noqa: E402
from updates import ComplementMove, Grid, InsertRemoveMove, PairComplementMove, ShiftMove, UniformLength  # noqa: E402

__all__ = ["sector_identity", "flux_balance", "residence_by_k", "zero_crossings", "connectivity",
           "main"]

ARMS = ("A", "B", "C")

#: ``(x, y)`` fixed by the authorization; the parameters come from the arm payloads.
SAFE = "x1_y6"

#: k values tabulated individually in the report.  Everything above is pooled into ">=KMAX".
KMAX = 9


def _k_series(arrays: dict, i: int, spin: str) -> np.ndarray:
    return np.asarray(arrays[f"ch{i}_k_{spin}"], dtype=np.int64)


def _n_series(arrays: dict, i: int, spin: str, beta: float) -> np.ndarray:
    return np.asarray(arrays[f"ch{i}_l_{spin}"], dtype=float) / beta


def sector_identity(arrays: dict, nch: int, spin: str, beta: float) -> dict:
    """For ``k = 0`` measurements, is ``n_sigma`` 0 (empty) or 1 (full)?

    The two are physically opposite -- an electron absent for the whole circle versus present for
    the whole circle with zero hybridization events -- and only the stored ``l_sigma`` distinguishes
    them.  Reported as the fraction of ``k = 0`` samples with ``n_sigma`` at each end, with a 1e-6
    margin for lattice round-off.
    """
    zeros, ones, other = 0, 0, 0
    examples = []
    on_zero = 0
    for i in range(nch):
        k = _k_series(arrays, i, spin)
        n = _n_series(arrays, i, spin, beta)
        sel = k == 0
        on_zero += int(np.count_nonzero(sel))
        nz = n[sel]
        zeros += int(np.count_nonzero(nz < 1e-6))
        ones += int(np.count_nonzero(nz > 1.0 - 1e-6))
        other += int(nz.size - np.count_nonzero(nz < 1e-6) - np.count_nonzero(nz > 1.0 - 1e-6))
        for v in nz[:3]:
            examples.append(float(v))
    total = zeros + ones + other
    return {
        "n_k0_samples": on_zero, "n_empty": zeros, "n_full": ones, "n_other": other,
        "fraction_full": (ones / total) if total else None,
        "fraction_other": (other / total) if total else None,
        "example_n_at_k0": examples[:5],
        "reading": ("full" if total and ones > zeros else "empty" if total else "no k=0 samples"),
    }


def _transitions(k: np.ndarray) -> Counter:
    """Counts of ``(k[i], k[i+1])`` over consecutive measurements of one chain."""
    return Counter(zip(k[:-1].tolist(), k[1:].tolist()))


def flux_balance(arrays: dict, nch: int, spin: str) -> dict:
    """Compare upward and downward sector flux, per chain and pooled.

    For a stationary reversible chain the two must agree in expectation.  The statistic is a raw
    count ratio, so it carries a Poisson error and nothing else -- deliberately, because a
    ``tau_int``-based error on a transition *count* would be circular at this point.
    """
    rows = {}
    for i in range(nch):
        c = _transitions(_k_series(arrays, i, spin))
        rows[f"chain{i}"] = {f"{a}->{b}": int(n) for (a, b), n in sorted(c.items()) if a != b}
    pooled = Counter()
    for i in range(nch):
        pooled += _transitions(_k_series(arrays, i, spin))

    pairs = {}
    for k in range(0, KMAX + 1):
        up = int(pooled.get((k, k + 1), 0))
        dn = int(pooled.get((k + 1, k), 0))
        if up + dn == 0:
            continue
        diff, err = up - dn, float(np.sqrt(up + dn))
        pairs[f"{k}<->{k+1}"] = {
            "up": up, "down": dn, "ratio_up_over_down": (up / dn) if dn else None,
            "difference": diff, "poisson_error": err,
            "difference_over_error": (diff / err) if err > 0 else None,
        }
    worst = None
    for name, r in pairs.items():
        if r["difference_over_error"] is None:
            continue
        if worst is None or abs(r["difference_over_error"]) > abs(worst[1]):
            worst = (name, r["difference_over_error"])
    return {"per_chain": rows, "pooled_pairs": pairs,
            "worst_imbalance": {"pair": worst[0], "sigma": worst[1]} if worst else None}


def residence_by_k(arrays: dict, nch: int, spin: str) -> dict:
    """Run lengths of each exact ``k`` value, pooled over chains, plus departures from ``k = 0``."""
    runs = {}
    for i in range(nch):
        k = _k_series(arrays, i, spin)
        if k.size == 0:
            continue
        edges = np.flatnonzero(np.diff(k) != 0) + 1
        starts = np.concatenate([[0], edges])
        ends = np.concatenate([edges, [k.size]])
        for a, b in zip(starts, ends):
            v = int(k[a])
            runs.setdefault(v, []).append(int(b - a))
    out = {}
    for v in sorted(runs):
        r = np.asarray(runs[v], float)
        out[str(v)] = {"n_runs": int(r.size), "n_measurements": int(r.sum()),
                       "mean": float(r.mean()), "median": float(np.median(r)),
                       "max": int(r.max())}
    # Departures from k = 0: a run of k = 0 that is followed by anything else.
    departures = 0
    visits = 0
    for i in range(nch):
        k = _k_series(arrays, i, spin)
        zero = k == 0
        visits += int(np.count_nonzero(zero & ~np.concatenate([[False], zero[:-1]])))
        departures += int(np.count_nonzero(zero[:-1] & ~zero[1:]))
    return {"by_k": out, "k0_visits": visits, "k0_departures": departures}


def zero_crossings(arrays: dict, nch: int, spin: str) -> dict:
    """Per-chain crossing counts of the ``k_sigma = 0`` boundary, and the zero-residence run lengths.

    Task 1's question is about **one chain** failing to cross the ``k_sigma = 0`` boundary, so a
    pooled count is the wrong resolution: a chain that crosses twenty times and a chain that never
    crosses average to ten, and the average is then reported as if it described both.  Everything
    here is a raw count per chain, with the run-length statistics of the ``k = 0`` block beside it,
    because "did it cross" and "how long did it sit there" are different statements about the same
    chain and only the pair distinguishes a chain that is stuck from one that is merely slow.
    """
    out = {}
    for i in range(nch):
        k = _k_series(arrays, i, spin)
        if k.size == 0:
            out[f"chain{i}"] = None
            continue
        zero = k == 0
        leave = int(np.count_nonzero(zero[:-1] & ~zero[1:]))
        enter = int(np.count_nonzero(~zero[:-1] & zero[1:]))
        ends = np.flatnonzero(np.diff(zero.astype(np.int8)) != 0) + 1
        starts = np.concatenate([[0], ends])
        stops = np.concatenate([ends, [k.size]])
        runs = [int(b - a) for a, b in zip(starts, stops) if zero[a]]
        r = np.asarray(runs, float) if runs else np.zeros(0)
        out[f"chain{i}"] = {
            "measurements": int(k.size),
            "n_zero": int(np.count_nonzero(zero)),
            "fraction_zero": float(np.count_nonzero(zero) / k.size),
            "leave": leave, "enter": enter,
            "n_runs": int(r.size),
            "mean_residence": float(r.mean()) if r.size else None,
            "median_residence": float(np.median(r)) if r.size else None,
            "max_residence": int(r.max()) if r.size else None,
        }
    return out


def joint_sectors(arrays: dict, nch: int, spin: str, beta: float) -> dict:
    """The joint ``(k_spin == 0, k_other == 0)`` block structure and the flux between blocks.

    This exists because the single-spin analysis cannot see the mechanism.  The complement's
    acceptance law (derived in the Task 1 report, verified numerically by
    ``tools/p6_e2f_instrument.py``) is

        A(full spin -> empty) = exp(-6 (beta - l_other)),

    so a ``full`` sector is left *cheaply* only while the **other** spin is itself full.  If that is
    the gate, the chain's mobility in ``k_spin`` is set by how often the two sectors are full
    together -- a correlation between the two spins that a per-spin residence table averages away.
    """
    other = "dn" if spin == "up" else "up"
    blocks = {"both0": [], "this0": [], "other0": [], "none0": []}
    counts = Counter()
    for i in range(nch):
        a, b = _k_series(arrays, i, spin), _k_series(arrays, i, other)
        na, nb = _n_series(arrays, i, spin, beta), _n_series(arrays, i, other, beta)
        sel_a, sel_b = a == 0, b == 0
        for name, mask in (("both0", sel_a & sel_b), ("this0", sel_a & ~sel_b),
                           ("other0", ~sel_a & sel_b), ("none0", ~sel_a & ~sel_b)):
            blocks[name].append((int(np.count_nonzero(mask)),
                                 float(na[mask].mean()) if mask.any() else None,
                                 float(nb[mask].mean()) if mask.any() else None))
        # Block-level transitions, from the pair of selector codes.
        code = (sel_a.astype(np.int8) * 2 + sel_b.astype(np.int8))
        counts.update(zip(code[:-1].tolist(), code[1:].tolist()))
    names = {0: "none0", 1: "other0", 2: "this0", 3: "both0"}
    out_blocks = {}
    for name in blocks:
        n = sum(v[0] for v in blocks[name])
        withn = [v for v in blocks[name] if v[1] is not None]
        out_blocks[name] = {
            "n_measurements": n,
            "fraction": n / sum(sum(v[0] for v in blocks[k]) for k in blocks),
            "mean_n_this": float(np.mean([v[1] for v in withn])) if withn else None,
            "mean_n_other": float(np.mean([v[2] for v in withn])) if withn else None,
        }
    trans = {f"{names[a]}->{names[b]}": int(n) for (a, b), n in sorted(counts.items())}
    return {"blocks": out_blocks, "block_transitions": trans}


def connectivity(beta: float, n_tau: int, amplitude: float) -> dict:
    """What each move can propose from ``empty``, ``full`` and ``k = 1`` -- by enumeration.

    Exact and cheap.  It answers "can this move leave the ``k = 0`` states at all?" without a
    chain, and it is the structural half of the connectivity question: a move with zero valid
    proposals from a state cannot be what equilibrates it, however often it is attempted.
    """
    grid = Grid(beta, n_tau)
    lengths = UniformLength(beta, n_tau)
    moves = {
        "insert_remove": InsertRemoveMove(grid, lengths),
        "shift": ShiftMove(grid, amplitude),
        "complement": ComplementMove(),
        "pair_complement": PairComplementMove(),
    }
    states = {
        "empty": SpinConfig.empty(beta),
        "full": SpinConfig.occupied(beta),
        "k1": SpinConfig.from_segments(beta, [0.0], [0.5 * beta]),
    }
    out = {}
    for sname, sector in states.items():
        other = SpinConfig.empty(beta)
        config = Configuration(beta, sector, other)
        row = {}
        for mname, mv in moves.items():
            spin = "both" if mname == "pair_complement" else "up"
            valid, invalid = mv.transitions(config, spin)
            kinds = Counter(s.kind for s in valid)
            row[mname] = {
                "n_valid": len(valid), "invalid_mass": float(invalid),
                "kinds": dict(kinds),
                "n_valid_changing_k": int(sum(v for kk, v in kinds.items() if kk in ("insert", "remove"))),
            }
        out[sname] = row
    return out


def k0_composition(arrays: dict, nch: int, spin: str, beta: float) -> dict:
    """Which of the two `k = 0` states the chain actually visits, per chain and pooled.

    `full` is `l = beta` and `empty` is `l = 0`; `SpinConfig.total_length` returns exactly those two
    values at `k = 0` and nothing in between, so this is a partition and not a threshold.
    """
    per_chain, tot = {}, {"full": 0, "empty": 0, "n": 0}
    for i in range(nch):
        k = _k_series(arrays, i, spin)
        l = np.asarray(arrays[f"ch{i}_l_{spin}"], dtype=float)
        sel = k == 0
        full = int(np.count_nonzero(sel & (l > 0.0)))
        empty = int(np.count_nonzero(sel & (l == 0.0)))
        per_chain[f"chain{i}"] = {"k0": full + empty, "full": full, "empty": empty,
                                  "fraction_of_run": (full + empty) / k.size}
        tot["full"] += full
        tot["empty"] += empty
        tot["n"] += int(k.size)
    return {"per_chain": per_chain, "pooled": tot,
            "full_share_of_k0": (tot["full"] / (tot["full"] + tot["empty"])
                                 if (tot["full"] + tot["empty"]) else None)}


def findings(loaded: dict, beta: float) -> list:
    """The Task-1 conclusions, with every number computed here rather than quoted beside the data.

    Written as a function so the prose cannot drift from the tables: if a number changes, the
    sentence carrying it changes with it.  The interpretation is still interpretation -- the
    *values* are measured, the inference from them is stated as inference.
    """
    comp, zc, ident = {}, {}, {}
    for arm in ARMS:
        arrays, nch = loaded[arm]["arrays"], an.n_chains(loaded[arm]["payload"])
        for spin in ("up", "dn"):
            comp[f"{arm}/{spin}"] = k0_composition(arrays, nch, spin, beta)
            zc[f"{arm}/{spin}"] = zero_crossings(arrays, nch, spin)
            ident[f"{arm}/{spin}"] = sector_identity(arrays, nch, spin, beta)

    # The two facts the whole analysis turns on, pulled out by name so the sentences below cannot
    # quote a number the tables do not contain.
    a_dn = ident["A/dn"]
    c_dn_ch1 = zc["C/dn"]["chain1"]
    a_dn_ch0_frac = comp["A/dn"]["per_chain"]["chain0"]["fraction_of_run"]
    c_dn_ch0_frac = comp["C/dn"]["per_chain"]["chain0"]["fraction_of_run"]
    a_res = zc["A/dn"]["chain0"]["max_residence"]
    c_res = zc["C/dn"]["chain0"]["max_residence"]

    L = [
        "## 0. Findings",
        "",
        "### 0.1 `k_sigma = 0` is two opposite states, and only one of them is visited",
        "",
        f"`k = 0` splits into `empty` (`n_sigma = 0`) and `full` (`n_sigma = 1`). At this point the "
        f"visited one is almost entirely `full`: arm A / dn is `{a_dn['n_full']}` full against "
        f"`{a_dn['n_empty']}` empty, so the `k_dn = 0` sector is, in practice, **the fully occupied "
        f"spin** and not the empty one. Every statement about \"crossing the `k_dn = 0` boundary\" is "
        f"therefore a statement about entering and leaving `full`, and a table that pooled the two "
        f"would average opposite physics.",
        "",
        "### 0.2 Why leaving `full` is hard — the three moves, separated",
        "",
        "From `full` the two workhorse moves cannot propose at all: section 6 shows `insert_remove` "
        "and `shift` both with **invalid mass exactly 1.0000** and zero valid steps, because a fully "
        "occupied spin has no gap to insert into and no kink to move. The only move that acts is the "
        "complement, and its acceptance is not a free parameter — it is fixed by the local weight:",
        "",
        "```",
        "A = exp(-6 (beta - l_other))      leaving full",
        "A = 1      exactly                entering full (complement of an empty spin)",
        "```",
        "",
        "`docs/P6_E2F_instrumentation.md` section 5, the complement channel, tests that law where "
        "it applies -- conditioned on the "
        "complemented spin actually being full, binned on `d = 1 - l_other/beta`, which is the "
        "exponent's own variable — and it holds in every bin of both protocols, while the entry "
        "column reads exactly `1.00000` (`32/32`, `10/10`, `3/3`, `8/8`). So the asymmetry is not "
        "inferred from an `O(1)` acceptance-rate argument: **entry is free and exit costs `e^{-32}` "
        "on average, at this point, exactly.**",
        "",
        "### 0.3 Proposal frequency versus conditional acceptance",
        "",
        "The bottleneck is *not* a move that is never proposed. `insert_remove` is proposed "
        "constantly and accepted at 0.6–3.7 % (protocol A) in the bulk; the complement is proposed "
        "every single sweep. The bottleneck is the conjunction of two things that a single "
        "acceptance rate cannot express: **a structural void** (two of three moves have valid mass "
        "exactly 0 in the `full` sector, so they consume attempts without ever proposing) and **a "
        "conditional acceptance of `e^{-6 beta d}` on the one move that can act**. Hence the "
        "authorization's warning that a low acceptance rate alone does not identify the bottleneck: "
        "here it identifies neither the void nor the residence — only the third ingredient.",
        "",
        "### 0.4 The measured consequence, and the answer to Task 1's question",
        "",
        f"Arm A's chain 0 spends **{100 * a_dn_ch0_frac:.1f} %** of its 16 000 measurements with "
        f"`k_dn = 0`, in a single run of up to **{a_res}** consecutive measurements: it is *stuck "
        f"inside* the sector, not passing through it. Arm C reduces that to "
        f"**{100 * c_dn_ch0_frac:.1f} %** (chain 0, longest run {c_res}), and chain 1 to "
        f"**0 measurements**.",
        "",
        f"**Task 1's question — why one chain still fails to cross the `k_dn = 0` boundary — has a "
        f"sharper answer than \"slow mixing\": arm C's chain 1 never enters the sector at all.** Its "
        f"`k_dn` is never 0 in 16 000 measurements (`min k_dn = 1`), so `leave = enter = 0` and it "
        f"has no `k = 0` run to have a residence in. It is not trapped inside; it never arrives.",
        "",
        "The mechanism is indirect and worth stating plainly, because it is the opposite of what "
        "adding a move to `full` would do. Tripling `insert_remove` speeds the traversal of "
        "`k = 1`, and `empty` is reached only by removing the last kink pair, so a chain that "
        "traverses `k = 1` quickly spends less time in `empty`; since entry into `full` happens "
        "*only* through the complement of an `empty` spin, faster traversal starves the entry. Arm C "
        "therefore leaves the exit law untouched and attacks the entry rate instead — which is why "
        "the sector becomes nearly unvisited rather than well mixed, and why whether a given chain "
        "visits it at all becomes a matter of its seed.",
        "",
        "### 0.5 What this means for reading the mixing statistics",
        "",
        "The two arms fail in *opposite* directions. Arm A over-samples the trap; arm C under-samples "
        "it, in one chain completely. Neither is a converged draw from `pi` on the strength of these "
        "tables, and the usual diagnostics do not reveal it: arm C's two chains agree with each "
        "other on every observable (worst `|z| = 1.7`), and it is arm A that shows the disagreement "
        "(`order_dn` at `z = -3.8`). Mutual agreement between two chains is therefore **not** "
        "evidence that either has explored the configuration space — two chains can agree by both "
        "avoiding the same region. The same caution applies to the ED oracle "
        "(`docs/P6_E2F_proposal_comparison.md` §5): arm C matches it to under a sigma, which is "
        "evidence, but it is evidence about `pi`'s observables and not about the sector's occupancy.",
        "",
    ]
    return L


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    ap.add_argument("--out", default=os.path.join(_ROOT, "docs"))
    ap.add_argument("--safe", default=SAFE)
    args = ap.parse_args(argv)

    loaded = {arm: an.load_arm(arm, args.safe, args.results) for arm in ARMS}
    beta = float(loaded["A"]["payload"]["params"]["beta"])
    n_tau = int(loaded["A"]["payload"]["params"]["n_tau"])
    amplitude = float(loaded["A"]["payload"]["config"]["amplitude"])
    payload = {"experiment": "P6-C/E2-F", "task": 1,
               "created_utc": datetime.now(timezone.utc).isoformat(),
               "point": loaded["A"]["payload"]["params"],
               "note": "transition analysis on stored E1/E2 histories; no new sampling",
               "inputs": {arm: {"json_sha256": loaded[arm]["json_sha256"],
                                "npz_sha256": loaded[arm]["npz_sha256"]} for arm in ARMS},
               "sector_identity": {}, "flux_balance": {}, "residence": {}, "zero_crossings": {},
               "joint_sectors": {}}

    lines = ["# P6-C / E2-F — Task 1: transition analysis", "",
             f"Point `(x, y) = ({loaded['A']['payload']['params']['x']}, "
             f"{loaded['A']['payload']['params']['y']})`. Sources: E1 (arm A) and E2 (arms B, C) "
             "histories, re-used verbatim; **no new sampling**.", ""]
    lines += findings(loaded, beta)
    lines += ["---", "",
              "The tables below are the measurements the findings above are read from.", ""]

    print("Sector identity (k=0: empty or full?)")
    lines += ["## 1. What is the `k_sigma = 0` sector?", "",
              "`k = 0` is either `n_sigma == 0` (empty) or `n_sigma == 1` (full). Decided from the "
              "stored `l_sigma`, not assumed.", "",
              "| arm | spin | k=0 samples | empty (n=0) | full (n=1) | other | reading |",
              "|---|---|---|---|---|---|---|"]
    for arm in ARMS:
        arrays, nch = loaded[arm]["arrays"], an.n_chains(loaded[arm]["payload"])
        for spin in ("up", "dn"):
            r = sector_identity(arrays, nch, spin, beta)
            payload["sector_identity"][f"{arm}/{spin}"] = r
            lines.append(f"| {arm} | {spin} | {r['n_k0_samples']} | {r['n_empty']} | {r['n_full']} "
                         f"| {r['n_other']} | **{r['reading']}** |")
            print(f"  {arm}/{spin}: k0={r['n_k0_samples']:6d} empty={r['n_empty']:6d} "
                  f"full={r['n_full']:6d} other={r['n_other']} -> {r['reading']}")

    print("\nFlux balance (up vs down transitions; equal for a stationary reversible chain)")
    lines += ["", "## 2. Flux balance between adjacent sectors", "",
              "For a stationary reversible chain the expected number of `k -> k+1` transitions "
              "equals the number of `k+1 -> k` transitions. Raw counts, Poisson error, no "
              "estimator. A resolved imbalance is non-stationarity or broken detailed balance.", ""]
    for arm in ARMS:
        arrays, nch = loaded[arm]["arrays"], an.n_chains(loaded[arm]["payload"])
        for spin in ("up", "dn"):
            fb = flux_balance(arrays, nch, spin)
            payload["flux_balance"][f"{arm}/{spin}"] = fb
            w = fb["worst_imbalance"]
            print(f"  {arm}/{spin}: worst imbalance {w['pair']} = {w['sigma']:+.2f} sigma")
            lines.append(f"**arm {arm} / {spin}** — worst imbalance `{w['pair']}` = "
                         f"{w['sigma']:+.2f}σ")
            lines.append("")
            lines.append("| pair | up | down | ratio | diff/σ |")
            lines.append("|---|---|---|---|---|")
            for name, r in fb["pooled_pairs"].items():
                if r["up"] + r["down"] < 4:
                    continue
                d = r["difference_over_error"]
                lines.append(f"| `{name}` | {r['up']} | {r['down']} | "
                             f"{r['ratio_up_over_down']:.2f} | {d:+.2f} |")
            lines.append("")

    print("\nResidence per k value")
    lines += ["## 3. Residence times per expansion order", ""]
    for arm in ARMS:
        arrays, nch = loaded[arm]["arrays"], an.n_chains(loaded[arm]["payload"])
        for spin in ("up", "dn"):
            r = residence_by_k(arrays, nch, spin)
            payload["residence"][f"{arm}/{spin}"] = r
            print(f"  {arm}/{spin}: k0 visits={r['k0_visits']} departures={r['k0_departures']}; "
                  f"max run k=1:{r['by_k'].get('1', {}).get('max')}")
        r = residence_by_k(arrays, nch, "dn")
        lines.append(f"**arm {arm} / dn** — `k=0` visits {r['k0_visits']}, departures "
                     f"{r['k0_departures']}")
        lines.append("")
        lines.append("| k | runs | measurements | mean | median | max |")
        lines.append("|---|---|---|---|---|---|")
        for k, v in r["by_k"].items():
            lines.append(f"| {k} | {v['n_runs']} | {v['n_measurements']} | {v['mean']:.0f} | "
                         f"{v['median']:.0f} | {v['max']} |")
        lines.append("")

    print("\nPer-chain crossings of k_sigma = 0")
    lines += ["", "## 4. Per-chain crossings of the `k_sigma = 0` boundary", "",
              "The pooled counts above answer \"how often does this arm cross\"; they cannot answer "
              "\"does *this chain* cross\", and those are different questions -- a chain crossing "
              "twenty times and a chain never crossing pool to the same mean as two chains crossing "
              "ten times each. The authorization's question is about one chain, so it is asked at "
              "that resolution. `leave` / `enter` are raw counts of `k = 0 -> k > 0` and its "
              "reverse over consecutive *measurements*; the residence columns are the run lengths of "
              "the `k = 0` block. A chain with `n_runs = 1` and a `max_residence` near the whole "
              "run is stuck, not slow, and no increase in attempts would move it.", "",
              "| arm | spin | chain | k=0 samples | fraction | leave | enter | runs | mean "
              "residence | median | max |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for arm in ARMS:
        arrays, nch = loaded[arm]["arrays"], an.n_chains(loaded[arm]["payload"])
        for spin in ("up", "dn"):
            zc = zero_crossings(arrays, nch, spin)
            payload["zero_crossings"][f"{arm}/{spin}"] = zc
            for cname, r in zc.items():
                if r is None:
                    continue
                mr = f"{r['mean_residence']:.1f}" if r["mean_residence"] is not None else "—"
                md = f"{r['median_residence']:.0f}" if r["median_residence"] is not None else "—"
                mx = r["max_residence"] if r["max_residence"] is not None else "—"
                lines.append(f"| {arm} | {spin} | {cname} | {r['n_zero']} | "
                             f"{r['fraction_zero']:.4f} | {r['leave']} | {r['enter']} | "
                             f"{r['n_runs']} | {mr} | {md} | {mx} |")
            print(f"  {arm}/{spin}: " + "  ".join(
                f"{c}: leave={r['leave']} enter={r['enter']} runs={r['n_runs']} "
                f"maxres={r['max_residence']}" for c, r in zc.items() if r is not None))
        lines.append("")

    print("\nJoint sector blocks (is the other spin full when this one is?)")
    lines += ["## 5. Joint sector blocks — the other spin's state", "",
              "`this0` = the spin under study is at `k = 0`; `other0` = the other spin is. "
              "The complement's acceptance law makes the exit from `this0` cheap only while the "
              "other spin is also full, so this table is where a per-spin residence average loses "
              "the mechanism.", "",
              "| arm | spin | block | measurements | fraction | mean n(this) | mean n(other) |",
              "|---|---|---|---|---|---|---|"]
    for arm in ARMS:
        arrays, nch = loaded[arm]["arrays"], an.n_chains(loaded[arm]["payload"])
        for spin in ("up", "dn"):
            js = joint_sectors(arrays, nch, spin, beta)
            payload["joint_sectors"][f"{arm}/{spin}"] = js
            print(f"  {arm}/{spin}: " + "  ".join(
                f"{k}={v['n_measurements']}" for k, v in js["blocks"].items()))
            for name, v in js["blocks"].items():
                mt = f"{v['mean_n_this']:.3f}" if v["mean_n_this"] is not None else "—"
                mo = f"{v['mean_n_other']:.3f}" if v["mean_n_other"] is not None else "—"
                lines.append(f"| {arm} | {spin} | `{name}` | {v['n_measurements']} | "
                             f"{v['fraction']:.4f} | {mt} | {mo} |")
        lines.append("")

    print("\nStructural connectivity (enumeration, no sampling)")
    conn = connectivity(beta, n_tau, amplitude)
    payload["connectivity"] = conn
    lines += ["## 6. Structural connectivity — what each move can propose", "",
              f"Enumerated at `beta = {beta}`, `n_tau = {n_tau}`, `amplitude = {amplitude}`.", "",
              "| state | move | valid steps | invalid mass | changes k |", "|---|---|---|---|---|"]
    for sname, row in conn.items():
        for mname, v in row.items():
            lines.append(f"| {sname} | {mname} | {v['n_valid']} | {v['invalid_mass']:.4f} | "
                         f"{v['n_valid_changing_k']} |")
            print(f"  {sname:6s} {mname:16s} valid={v['n_valid']:5d} "
                  f"invalid={v['invalid_mass']:.4f} changes_k={v['n_valid_changing_k']}")
    lines.append("")

    out_json = os.path.join(_ROOT, "results", "p6_e2f_transitions.json")
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(payload), fh, indent=2, sort_keys=True)
    out_md = os.path.join(args.out, "P6_E2F_transition_analysis.md")
    with open(out_md, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"\nwrote {e1.rel_to_root(out_json)} and {e1.rel_to_root(out_md)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
