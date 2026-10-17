"""P6-C / E2-F, Task 2 -- verification of M4, run **before** any sampling.

The authorization requires four things before the alternative is executed: the forward/reverse
proposal probabilities derived; detailed balance verified; exact physical invariants tested; and the
statistical comparison criteria predeclared.  This file is the first three.  (The fourth is
``docs/P6_E2F_criteria.md``.)  Nothing here samples: every statement is exact, by enumeration or by
algebra, so a failure is a defect and not a fluctuation.

What is checked, and why each check is worth its runtime
-------------------------------------------------------
1. **Proposal normalisation**, ``sum_valid q_forward + invalid_mass == 1`` for every state of the
   closed single-spin space.  This is the check that catches a wrong branch mass.  M1's invalid mass
   is ``BRANCH (total - len(props))/total + BRANCH [k == 0]``; M4's is the *same expression applied
   to the complemented sector*, and if that were wrong by a term the chain would still be
   reversible -- D1 would pass -- while sampling a slightly wrong measure.  Enumerating the mass
   directly is the only way to see it.
2. **The conjugation identity** ``K(split(C)) == K(C).with_inserted`` exactly, for every split and
   merge step from every state.  M4 is *defined* as M1 conjugated by the complement, so this asserts
   the definition, not a numerical agreement.  If it holds, M4's proposal geometry is M1's -- which
   is already covered by Tests D1/D2 since P3 -- and there is nothing new to verify about insertion.
3. **D1** (pairwise acceptance identity, in all three of its forms) and **D2** (transition matrix by
   enumeration, against the independent ``p3_reference`` target) with M4 added to the P3 move set.
   Run through the *frozen* P3 harness rather than a copy, so the tolerance, the reference and the
   three sub-assertions are the accepted ones.
4. **No absorbing sector** for the combined move set: every state of the closed space has at least
   one valid M1 *or* M4 step.  Stated alongside the negated version -- M1 alone has exactly one
   frozen state, the fully occupied sector -- this is the diagnosis and the fix in one table, and it
   is exact rather than statistical.
5. **Sign positivity** over the whole joint space: re-stated for M4's reachable set because
   AGENTS.md makes ``<sign> < 1`` a bug report rather than physics.

Usage
-----
    python tools/p6_e2f_verify.py
"""

from __future__ import annotations

import json
import os
import sys
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, os.path.join(_ROOT, "tests"))
sys.path.insert(0, _HERE)

import p3_reference as ref  # noqa: E402
import test_p3_detailed_balance as db  # noqa: E402  - the frozen P3 harness, imported not copied
from conftest import assert_close  # noqa: E402
from segments import Configuration, SpinConfig  # noqa: E402
from updates import Grid, InsertRemoveMove, UniformLength, log_acceptance  # noqa: E402

import p6_e2f_updates as e2f  # noqa: E402
import p6_e1_run as e1  # noqa: E402

BETA, N_TAU = db.BETA, db.N_TAU
M1 = db.MOVES["M1"]
M4 = e2f.SplitMergeMove(db.GRID, db.LENGTHS)

#: The P3 move set plus M4 -- the arm-D move set.  ``M1`` is the same object the frozen harness
#: holds, so a discrepancy in its rows is impossible by construction and the comparison is clean.
MOVES = dict(db.MOVES)
MOVES["M4"] = M4
SPIN_MOVES = dict(db.SPIN_MOVES)
SPIN_MOVES["M4"] = M4

DERIVATION = r"""# M4 proposal probabilities, derived

Notation: `K` is `SpinConfig.complement()`, an involution that exchanges segments and gaps and
preserves `k`; `h = beta / n_tau`; `p_l` is the length proposal (`UniformLength`, `pdf = 1/(beta-h)`
on `{h, ..., beta-h}`); a *lattice position* is drawn with density `1/beta` and on the same lattice
`Grid.sample_position` returns one of the `n_tau` sites uniformly.

The move is defined by conjugation with `K`:

    split(C; s, l) = K( K(C).with_inserted(s, l) )        k -> k + 1
    merge(C; j)    = K( K(C).with_removed(j) )            k -> k - 1

## split, forward

Draw the branch with probability `BRANCH = 1/2`; draw `s` with density `1/beta`; draw `l ~ p_l`.
Proposal succeeds iff the interval `[s, s+l]` lies strictly inside a *segment* of `C`, equivalently
(under `K`) strictly inside a *gap* of `K(C)` -- which is exactly M1's admissibility rule, so M1's
enumeration decides it and no second rule exists to disagree with the first.

    q(C -> C') = BRANCH * (1/beta) * p_l(l)

## split, reverse

`C'` has `k + 1` segments.  Its merge branch picks one of its `k + 1` gaps uniformly:

    q(C' -> C) = BRANCH * 1/(k + 1)

## merge, forward

Draw the branch with probability `BRANCH`; pick one of the `k` gaps of `C` uniformly:

    q(C -> C') = BRANCH * 1/k

## merge, reverse

`C'` has `k - 1` segments; the split must recreate the filled gap exactly.  `K(C')` is the sector
with that one segment removed, and removing a segment merges it with its two neighbouring gaps, so
the gap to be re-filled is `1 + len(segment) + 1` slices wide or wider and the re-insertion is
strictly inside it -- the reverse always exists.  The length re-drawn is that gap's length `g`, which
is the removed segment's length read in the complemented sector:

    q(C' -> C) = BRANCH * (1/beta) * p_l(g)

## details alive in the implementation

* The `BRANCH` factors are common to both directions and cancel in every acceptance ratio, but they
  are kept explicit because the enumerated transition matrix of Test D2 needs the branch mass.
* The invalid mass is M1's, evaluated on `K(C)`: an inadmissible split is a proposal that lands on
  no configuration and is *not* a rejection, so it belongs on the diagonal with acceptance one.
  Under `K` the roles of `k = 0` and `k = n_tau` swap relative to M1:

      from `full`  (k = 0, n = 1): M4's split branch is fully admissible, the merge branch void
      from `empty` (k = 0, n = 0): M4 is void entirely -- M1's job, and M1 does it

  This is the whole point of the move.  `full` has no gap, so M1 cannot propose anything from it and
  its invalid mass there is exactly 1; `K(full) = empty` does have an insertion site, so M4 can.
"""


# ---------------------------------------------------------------------------- 1. normalisation


def normalisation() -> dict:
    """Every state of the closed single-spin space: valid proposal mass + invalid mass == 1."""
    rows, worst = [], 0.0
    for spin in ("up", "dn"):
        for move in MOVES.values():
            worst_row, worst_src = 0.0, None
            for _, src_bits in ref.all_bits(N_TAU):
                sector = db._bits_to_spin(src_bits)
                cfg = Configuration(BETA, sector, SpinConfig.empty(BETA))
                if spin == "dn":
                    cfg = Configuration(BETA, SpinConfig.empty(BETA), sector)
                steps, invalid = move.transitions(cfg, spin)
                mass = float(sum(np.exp(s.log_q_forward) for s in steps)) + invalid
                if abs(mass - 1.0) > worst_row:
                    worst_row, worst_src = abs(mass - 1.0), src_bits
            rows.append({"move": move.name, "spin": spin, "max_deviation": worst_row,
                         "worst_state": worst_src})
            worst = max(worst, worst_row)
    return {"rows": rows, "worst": worst}


# ---------------------------------------------------------------------------- 2. conjugation


def conjugation_identity() -> dict:
    """``K(split(C)) == K(C).with_inserted`` and ``K(merge(C)) == K(C).with_removed``, exactly.

    Compared as reference bit strings (:func:`test_p3_detailed_balance._bits_of`) rather than as
    ``SpinConfig`` objects, so the comparison is of the physical configuration and cannot be
    satisfied by two different float encodings of the same state.
    """
    per_move, mismatches, n = {}, 0, 0
    for _, src_bits in ref.all_bits(N_TAU):
        for partner in (SpinConfig.empty(BETA), SpinConfig.occupied(BETA)):
            for spin in ("up", "dn"):
                cfg = Configuration(BETA, partner, partner)
                cfg = cfg.with_spin(spin, db._bits_to_spin(src_bits))
                sector = cfg.spin(spin)
                inner = sector.complement()
                steps, _ = M4.transitions(cfg, spin)
                got = {"split": set(), "merge": set()}
                for s in steps:
                    got[s.kind].add(db._bits_of(s.config.spin(spin)))
                want = {
                    "split": {db._bits_of(inner.with_inserted(a, m).complement())
                              for a, m in M4._split_proposals(sector)},
                    "merge": {db._bits_of(inner.with_removed(j).complement())
                              for j in range(sector.k)},
                }
                for kind in ("split", "merge"):
                    per_move[kind] = per_move.get(kind, 0) + len(want[kind])
                    if got[kind] != want[kind]:
                        mismatches += 1
                n += 1
    return {"comparisons": n, "mismatches": mismatches, "steps_checked": per_move}


# ---------------------------------------------------------------------------- 3a. D1


def d1(rng, trials: int = 60) -> dict:
    """Test D1's three assertions for every move in the arm-D set, M4 included.

    Mirrors ``test_d1_pairwise_acceptance_identity``; the ``k <= 2`` pool and the three separate
    assertions are the accepted ones.  Reported per move so a single failure names its move.
    """
    pool = [s for s in db._all_spins() if ref.order(db._bits_of(s)) <= 2]
    log_rho = db._ReferenceLogRho()
    counts, worst_q, worst_a = {}, {}, {}
    for _ in range(trials):
        a = pool[int(rng.integers(len(pool)))]
        b = pool[int(rng.integers(len(pool)))]
        cfg = Configuration(BETA, a, b)
        lr_from = log_rho(cfg)
        for name, move in MOVES.items():
            for spin in ("up", "dn"):
                if name not in db.PER_SPIN_MOVES and spin == "dn":
                    break
                steps, _invalid = move.transitions(cfg, spin)
                for step in steps:
                    dest = step.config
                    back, _ = move.transitions(dest, spin)
                    matches = [s for s in back if db._key(s.config) == db._key(cfg)]
                    assert matches, (f"{name}: no reverse proposal from {db._key(dest)} to "
                                     f"{db._key(cfg)}")
                    rev = matches[0]
                    # (3) mutual consistency of the recorded densities -- the assertion that
                    # catches an asymmetric proposal set, which (1) and (2) cannot see
                    assert_close(step.log_q_reverse, rev.log_q_forward, 1e-14, 1e-14,
                                 f"{name} q(C'->C)")
                    assert_close(step.log_q_forward, rev.log_q_reverse, 1e-14, 1e-14,
                                 f"{name} q(C->C')")
                    lr_to = log_rho(dest)
                    log_R = lr_to - lr_from + step.log_q_reverse - step.log_q_forward
                    a_fwd = float(np.exp(log_acceptance(step, lr_from, lr_to)))
                    a_rev = float(np.exp(log_acceptance(rev, lr_to, lr_from)))
                    # (1) the sample-space statement
                    assert_close(a_fwd, min(1.0, np.exp(log_R)), 1e-12, 1e-12, f"{name} A")
                    # (2) reversibility
                    assert_close(a_rev, min(1.0, np.exp(-log_R)), 1e-12, 1e-12, f"{name} A'")
                    if a_rev > 0.0:
                        assert_close(a_fwd / a_rev, np.exp(log_R), 1e-12, 1e-12,
                                     f"{name} A/A'")
                    q = abs(step.log_q_forward - rev.log_q_reverse)
                    worst_q[name] = max(worst_q.get(name, 0.0), q)
                    worst_a[name] = max(worst_a.get(name, 0.0), abs(a_fwd / a_rev - np.exp(log_R))
                                        if a_rev > 0.0 else 0.0)
                    counts[name] = counts.get(name, 0) + 1
    return {"pool_size": len(pool), "steps_checked": counts,
            "worst_q_mismatch": worst_q, "worst_AA_ratio": worst_a}


# ---------------------------------------------------------------------------- 3b. D2


def _d2(spin_list, frozen_iter) -> dict:
    """The D2 body, parameterised so the single-spin and joint variants share one implementation."""
    log_joint = ref.joint_log_rho(db.KERNEL, db.KERNEL, db.EPS_D, db.U, BETA, N_TAU)
    pi_joint = ref.normalised_pi(log_joint)
    n = 1 << N_TAU
    worst = {"column": 0.0, "stationarity": 0.0, "db": 0.0, "what": ""}
    per_move = {}
    log_rho = db._ReferenceLogRho()
    for spin, partner_bits in frozen_iter:
        other = "dn" if spin == "up" else "up"
        frozen = Configuration.empty(BETA).with_spin(other, db._bits_to_spin(partner_bits))
        idx = int("".join(str(b) for b in partner_bits), 2)
        pi = pi_joint[:, idx] if spin == "up" else pi_joint[idx, :]
        pi = pi / pi.sum()
        for name, move in SPIN_MOVES.items():
            p = db._transition_matrix(move, spin, frozen, log_rho)
            out = db._db_and_stationarity(p, pi, f"{name}/{spin}/{partner_bits}")
            m = per_move.setdefault(name, {"column": 0.0, "stationarity": 0.0, "db": 0.0})
            for key in ("column", "stationarity", "db"):
                m[key] = max(m[key], out[key])
                if out[key] > worst[key]:
                    worst[key], worst["what"] = out[key], out["what"]
    assert n == 1 << N_TAU  # the closed space D2 relies on
    return {"worst": worst, "per_move": per_move}


def d2_single() -> dict:
    """D2 on the closed single-spin space, with both extreme partners for the other spin."""
    n = 1 << N_TAU
    partners = (ref.bits_of(0, N_TAU), ref.bits_of(n - 1, N_TAU))
    return _d2(["up", "dn"], [(s, pb) for s in ("up", "dn") for pb in partners])


def d2_joint() -> dict:
    """D2 on the joint space: the other sector takes every one of its ``2^n`` values in turn."""
    n = 1 << N_TAU
    return _d2(["up"], [("up", ref.bits_of(b, N_TAU)) for b in range(n)])


# ---------------------------------------------------------------------------- 4. reachability


def reachability() -> dict:
    """Valid-proposal counts from the three ``k <= 1`` geometries, M1 vs M4.

    The claim the whole task rests on: from the fully occupied sector M1 has exactly **zero** valid
    steps and M4 has many.  Enumerated, not sampled.
    """
    k1 = None
    for s in db._all_spins():
        if s.k == 1:
            k1 = s
            break
    assert k1 is not None
    rows = []
    for label, sector in (("k=0 full", SpinConfig.occupied(BETA)),
                          ("k=0 empty", SpinConfig.empty(BETA)),
                          ("k=1", k1)):
        cfg = Configuration(BETA, sector, SpinConfig.empty(BETA))
        for name, move in (("M1", M1), ("M4", M4)):
            steps, invalid = move.transitions(cfg, "up")
            rows.append({"state": label, "move": name, "valid": len(steps),
                         "invalid_mass": invalid,
                         "destinations": sorted({db._bits_of(s.config.spin("up")) for s in steps})})

    # no absorbing state for the combined set: implies M1 alone is *not* enough, since M1 alone
    # freezes exactly the state where the union has M4 to fall back on
    frozen_m1, frozen_union = [], []
    for _, src_bits in ref.all_bits(N_TAU):
        sector = db._bits_to_spin(src_bits)
        cfg = Configuration(BETA, sector, SpinConfig.empty(BETA))
        if not M1.transitions(cfg, "up")[0]:
            frozen_m1.append(src_bits)
        if not M1.transitions(cfg, "up")[0] and not M4.transitions(cfg, "up")[0]:
            frozen_union.append(src_bits)
    return {"rows": rows, "frozen_under_M1_alone": frozen_m1,
            "frozen_under_M1_or_M4": frozen_union}


# ---------------------------------------------------------------------------- 5. signs


def signs() -> dict:
    """``w >= 0`` for every joint configuration, from the independent reference."""
    n_neg, total = 0, 0
    for _, bu in ref.all_bits(N_TAU):
        for _, bd in ref.all_bits(N_TAU):
            _, sign = ref.log_rho(db.KERNEL, db.KERNEL, db.EPS_D, db.U, BETA, N_TAU, bu, bd)
            n_neg += int(sign < 0.0)
            total += 1
    return {"configurations": total, "negative_signs": n_neg}


# ------------------------------------------------------------------- the production lattice

#: The point Task 3 will sample.  D1/D2 cannot run here -- `2^64` states is not enumerable -- but the
#: *accounting* checks can, and they are the ones the diagnosis rests on: "from `full`, M1 has no
#: valid proposal" is a statement about this lattice, not about `beta = 6, n_tau = 6`.
PROD_BETA, PROD_N_TAU = 10.0, 64


def _prod_spin(bits, beta=PROD_BETA, n=PROD_N_TAU) -> SpinConfig:
    """Reference bit string -> ``SpinConfig`` on the production lattice (mirrors ``db._bits_to_spin``)."""
    if all(bits):
        return SpinConfig.occupied(beta)
    starts, ends = ref.segments_of_bits(bits, beta, n)
    if starts.size == 0:
        return SpinConfig.empty(beta)
    return SpinConfig(beta, starts, ends - starts)


def _prod_bits(sector, beta=PROD_BETA, n=PROD_N_TAU):
    """``SpinConfig`` -> reference bit string on the production lattice."""
    return ref.bits_of_segments(sector.starts, sector.unwrapped_ends(), beta, n,
                                full=sector.is_full)


def _prod_sample(k: int, rng, beta=PROD_BETA, n=PROD_N_TAU) -> SpinConfig:
    """A valid ``k``-segment sector, built from a random cyclic gap/segment composition.

    The ``2k`` parts alternate gap-first, so the last part is a segment and the first is a gap: no
    segment wraps the boundary, and the run count is exactly ``k`` by construction rather than by
    filtering.  Every part is at least one slice, which is the lattice's own kink separation.
    """
    if k == 0:
        return SpinConfig.occupied(beta) if rng.integers(2) else SpinConfig.empty(beta)
    parts = np.sort(rng.choice(np.arange(1, n), size=2 * k - 1, replace=False))
    parts = np.diff(np.concatenate(([0], parts, [n])))
    h = beta / n
    starts, lens, pos = [], [], 0
    for i, part in enumerate(parts):
        if i % 2 == 1:                       # odd parts are the segments
            starts.append(pos * h)
            lens.append(part * h)
        pos += int(part)
    return SpinConfig.from_segments(beta, starts, lens)


def production_lattice(n_sample: int = 60, seed: int = 20261012) -> dict:
    """Accounting checks on the lattice that will actually be sampled.

    A deterministic sample of sectors with ``k <= 5`` (bounded because ``M4.transitions`` touches
    every admissible split, and a ``k = 30`` sector would make this a minute of work for no extra
    coverage of the accounting), plus the two ``k = 0`` states and one state of every single-segment
    length -- the last is where M1's invalid mass is largest and M4's is smallest, so it is exactly
    the regime the two moves disagree about.
    """
    beta, n_tau = PROD_BETA, PROD_N_TAU
    grid = Grid(beta, n_tau)
    lengths = UniformLength(beta, n_tau)
    m1 = InsertRemoveMove(grid, lengths)
    m4 = e2f.SplitMergeMove(grid, lengths)
    rng = np.random.default_rng(seed)
    h = beta / n_tau

    states = [("k=0 full", SpinConfig.occupied(beta)), ("k=0 empty", SpinConfig.empty(beta))]
    for m in (1, 2, 3, n_tau - 3, n_tau // 2, n_tau - 2):
        states.append((f"k=1 seg = {m} slices", SpinConfig.from_segments(beta, [0.0], [m * h])))
    for i in range(n_sample):
        k = 1 + (i % 5)
        states.append((f"sampled k={k} #{i}", _prod_sample(k, rng, beta, n_tau)))

    rows = []
    worst_count_dev = 0.0
    for i, (label, sector) in enumerate(states):
        cfg = Configuration(beta, sector, SpinConfig.empty(beta))
        row = {"state": label, "k": sector.k}
        for name, move in (("M1", m1), ("M4", m4)):
            steps, invalid = move.transitions(cfg, "up")
            row[f"{name}_valid"] = len(steps)
            row[f"{name}_invalid"] = invalid
        row["count_deviation"] = None
        if i < 12:                      # the brute force is O(n_tau^2) per state; a dozen suffices
            row["count_deviation"] = _check_accounting(m1, m4, cfg, beta, n_tau, row)
            worst_count_dev = max(worst_count_dev, abs(row["count_deviation"]))
        # the conjugation identity, on the same states
        steps, _ = m4.transitions(cfg, "up")
        got = {"split": set(), "merge": set()}
        for s in steps:
            got[s.kind].add(_prod_bits(s.config.spin("up")))
        inner = sector.complement()
        want = {
            "split": {_prod_bits(inner.with_inserted(a, m).complement())
                      for a, m in m4._split_proposals(sector)},
            "merge": {_prod_bits(inner.with_removed(j).complement()) for j in range(sector.k)},
        }
        row["conjugation_ok"] = bool(got == want)
        rows.append(row)

    full_row = next(r for r in rows if r["state"] == "k=0 full")
    return {"states_checked": len(rows), "brute_force_states": 12,
            "worst_count_deviation": worst_count_dev,
            "all_conjugation_ok": all(r["conjugation_ok"] for r in rows),
            "rows": rows, "n_tau": n_tau, "beta": beta,
            "h": h, "split_pairs": n_tau * (n_tau - 1),
            "full_sector": {k: full_row[k] for k in full_row}}


def _check_accounting(m1, m4, cfg, beta, n_tau, row) -> float:
    """Re-derive both moves' proposal accounting by **exhaustive scan**, not by the gap formula.

    The moves count their admissible insertions from the gap structure
    (``InsertRemoveMove._insert_proposals`` walks each gap and computes ``(g-1)(g-2)/2`` intervals);
    this tries every one of the ``n_tau (n_tau - 1)`` lattice pairs through ``with_inserted`` and
    counts the ones that do not raise.  Two independent methods for the same integer, so agreement
    is evidence and a disagreement localises to the enumeration rather than to the geometry.

    The *densities* are deliberately not summed here.  At ``h != 1`` the recorded
    ``log_q_forward`` is a density per unit ``(s, l)`` -- it uses ``1/beta`` and ``pdf = 1/(beta-h)``
    -- while ``invalid_mass`` is a probability over the ``n_tau (n_tau - 1)`` lattice pairs.  The two
    are in different units and their sum is ``n_tau^2/beta^2``-scaled, not 1; they agree only at
    ``h = 1``, which is why Test D2 is run at ``beta = n_tau``.  This is the frozen continuum
    convention of ``updates.py`` (the spec's (5.5) has no ``h`` either), the sampler never reads
    ``invalid_mass``, and the ``O(h)`` bias of evaluating a continuum measure on a lattice is the
    documented P4-R2 result.  Summing them and calling the result a normalisation failure would be
    wrong, so the check is the integer count.
    """
    h = beta / n_tau
    total = n_tau * (n_tau - 1)
    sector = cfg.spin("up")
    inner = sector.complement()

    def scan(target) -> int:
        ok = 0
        for a in range(n_tau):
            for m in range(1, n_tau):
                try:
                    target.with_inserted(a * h, m * h)
                except ValueError:
                    continue
                ok += 1
        return ok

    # M1 splits a gap of the sector; M4 splits a segment, which under K is a gap of K(sector)
    n_m1 = scan(sector)
    n_m4 = scan(inner)
    assert n_m1 == row["M1_valid"] - (sector.k if sector.k else 0), (n_m1, row)
    assert n_m4 == row["M4_valid"] - (inner.k if inner.k else 0), (n_m4, row)
    want_m1 = m1.BRANCH * (total - n_m1) / total + (m1.BRANCH if sector.k == 0 else 0.0)
    want_m4 = m4.BRANCH * (total - n_m4) / total + (m4.BRANCH if inner.k == 0 else 0.0)
    return max(abs(row["M1_invalid"] - want_m1), abs(row["M4_invalid"] - want_m4))


# ---------------------------------------------------------------------------- driver


def _fmt_rows(rows, keys) -> list:
    lines = ["| " + " | ".join(keys) + " |", "|" + "---|" * len(keys)]
    for r in rows:
        cells = []
        for k in keys:
            v = r[k]
            cells.append(f"{v:.3e}" if isinstance(v, float) else str(v))
        lines.append("| " + " | ".join(cells) + " |")
    return lines


def main(argv=None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join(_ROOT, "docs"))
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    args = ap.parse_args(argv)

    print(f"M4 verification at beta={BETA:g}, n_tau={N_TAU} (h={BETA / N_TAU:g}), "
          f"eps_d={db.EPS_D:g}, U={db.U:g}; closed single-spin space = {1 << N_TAU} states")

    print("\n[1/5] proposal normalisation ...")
    norm = normalisation()
    for r in norm["rows"]:
        print(f"  {r['move']:<10} {r['spin']}  max|sum q + invalid - 1| = {r['max_deviation']:.3e}")
    assert norm["worst"] < 1e-12, norm

    print("\n[2/5] conjugation identity K(M4(C)) == M1-style step on K(C) ...")
    conj = conjugation_identity()
    print(f"  {conj['comparisons']} (state, partner, spin) comparisons; "
          f"steps checked {conj['steps_checked']}; mismatches {conj['mismatches']}")
    assert conj["mismatches"] == 0, conj
    assert conj["steps_checked"]["split"] > 0 and conj["steps_checked"]["merge"] > 0, conj

    print("\n[3/5] D1 (pairwise acceptance identity) with M4 added ...")
    rng = np.random.default_rng(20261010)
    out_d1 = d1(rng)
    for name in sorted(out_d1["steps_checked"]):
        print(f"  {name:<10} steps={out_d1['steps_checked'][name]:<6} "
              f"max q mismatch={out_d1['worst_q_mismatch'][name]:.3e} "
              f"max |A/A' - R|={out_d1['worst_AA_ratio'][name]:.3e}")

    print("\n[4/5] D2 (transition matrix by enumeration) with M4 added ...")
    out_d2s, out_d2j = d2_single(), d2_joint()
    for label, out in (("single-spin", out_d2s), ("joint", out_d2j)):
        print(f"  {label}: max|colsum-1|={out['worst']['column']:.3e}  "
              f"max|piP-pi|={out['worst']['stationarity']:.3e}  "
              f"max rel DB={out['worst']['db']:.3e}  (worst: {out['worst']['what']})")
        for name, m in sorted(out["per_move"].items()):
            print(f"    {name:<10} stationarity={m['stationarity']:.3e}  db={m['db']:.3e}")
    assert out_d2s["worst"]["column"] < 1e-12, out_d2s
    assert out_d2s["worst"]["stationarity"] < 1e-14, out_d2s
    assert out_d2s["worst"]["db"] < 1e-12, out_d2s
    assert out_d2j["worst"]["column"] < 1e-12, out_d2j
    assert out_d2j["worst"]["stationarity"] < 1e-13, out_d2j
    assert out_d2j["worst"]["db"] < 1e-12, out_d2j

    print("\n[5/5] reachability and sign ...")
    reach = reachability()
    for r in reach["rows"]:
        print(f"  {r['state']:<10} {r['move']}  valid={r['valid']:<4} "
              f"invalid_mass={r['invalid_mass']:.4f}  destinations={len(r['destinations'])}")
    print(f"  states frozen under M1 alone      : {reach['frozen_under_M1_alone']}")
    print(f"  states frozen under M1 or M4      : {reach['frozen_under_M1_or_M4']}")
    assert len(reach["frozen_under_M1_alone"]) == 1, reach["frozen_under_M1_alone"]
    assert reach["frozen_under_M1_or_M4"] == [], reach["frozen_under_M1_or_M4"]
    sign = signs()
    print(f"  sign: {sign['configurations']} configurations, {sign['negative_signs']} negative")
    assert sign["negative_signs"] == 0, sign

    print(f"\n[+] the same accounting on the production lattice "
          f"(beta={PROD_BETA:g}, n_tau={PROD_N_TAU}) ...")
    prod = production_lattice()
    for r in prod["rows"][:8]:
        print(f"  {r['state']:<22} k={r['k']:<2} "
              f"M1 valid={r['M1_valid']:<5} invalid={r['M1_invalid']:.4f}   "
              f"M4 valid={r['M4_valid']:<5} invalid={r['M4_invalid']:.4f}")
    print(f"  ... {prod['states_checked']} states total; exhaustive-scan accounting agrees on the "
          f"{prod['brute_force_states']} checked (worst deviation "
          f"{prod['worst_count_deviation']:.3e}); "
          f"conjugation holds everywhere: {prod['all_conjugation_ok']}")
    assert prod["worst_count_deviation"] < 1e-15, prod
    assert prod["all_conjugation_ok"], prod
    assert prod["full_sector"]["M1_valid"] == 0, prod["full_sector"]
    assert prod["full_sector"]["M1_invalid"] == 1.0, prod["full_sector"]
    assert prod["full_sector"]["M4_valid"] == PROD_N_TAU * (PROD_N_TAU - 1), prod["full_sector"]

    payload = {
        "experiment": "P6-C/E2-F", "task": 2, "kind": "pre-sampling verification of M4",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "lattice": {"beta": BETA, "n_tau": N_TAU, "h": BETA / N_TAU,
                    "eps_d": db.EPS_D, "U": db.U, "gamma": db.GAMMA, "D": db.D,
                    "e_k": list(db.E_K), "v_k": list(db.V_K)},
        "harness": "tests/test_p3_detailed_balance.py, imported (not copied) from the frozen P3 set",
        "normalisation": norm, "conjugation": conj, "d1": out_d1,
        "d2_single_spin": out_d2s, "d2_joint": out_d2j, "reachability": reach, "signs": sign,
        "production_lattice": prod,
        "verdict": ("PASS: M4 satisfies D1 and D2 with the P3 tolerances, its proposal mass is "
                    "normalised on the closed space, it is exactly the complement conjugate of M1, "
                    "and it removes the single absorbing state that M1 alone has.  The same "
                    "accounting checks pass on the production lattice (beta=10, n_tau=64)."),
    }
    path = os.path.join(args.results, "p6_e2f_verify.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(payload), fh, indent=2, sort_keys=True)
    print(f"\nwrote {e1.rel_to_root(path)}")

    lines = ["# P6-C / E2-F -- pre-sampling verification of M4", "",
             f"Lattice: `beta = {BETA:g}`, `n_tau = {N_TAU}` (`h = {BETA / N_TAU:g}`), "
             f"`eps_d = {db.EPS_D:g}`, `U = {db.U:g}`, `gamma = {db.GAMMA:g}`, `D = {db.D:g}`. "
             f"Closed single-spin space: `2^{N_TAU} = {1 << N_TAU}` states.", "",
             "Every number below is exact -- enumeration or algebra, no sampling -- so a failure is "
             "a defect and not a fluctuation.  The D1/D2 harness is `tests/"
             "test_p3_detailed_balance.py`, **imported**: the tolerances, the three D1 "
             "sub-assertions and the independent `p3_reference` target are the accepted P3 ones, not "
             "a re-derivation.", "",
             "```", DERIVATION.strip(), "```", "",
             "## 1. Proposal normalisation", "",
             "`sum_valid q_forward + invalid_mass == 1` for every state of the closed space, per "
             "move and spin.  A wrong branch mass leaves the chain reversible -- D1 passes -- while "
             "sampling a slightly wrong measure, so this is enumerated rather than inferred.", ""]
    lines += _fmt_rows(norm["rows"], ["move", "spin", "max_deviation"])
    lines += ["", f"Worst deviation over all rows: **{norm['worst']:.3e}** (criterion `< 1e-12`).", "",
              "## 2. Conjugation identity", "",
              "M4 is *defined* as M1 conjugated by `K = complement`, so this asserts the definition: "
              "the destination set of `split` from `C` must be exactly "
              "`{K(K(C).with_inserted(s, l))}`, and likewise for `merge`.  Compared as reference bit "
              "strings, so two float encodings of the same physical configuration cannot pass.", "",
              f"* comparisons: **{conj['comparisons']}**",
              f"* split steps checked: **{conj['steps_checked']['split']}**, "
              f"merge steps checked: **{conj['steps_checked']['merge']}**",
              f"* mismatches: **{conj['mismatches']}**", "",
              "## 3. D1 -- pairwise acceptance identity", "",
              "All three of D1's assertions per step: (1) `A = min(1, R)`, (2) `A A' = min(A, A')`, "
              "and (3) the *mutual consistency of the recorded proposal densities*, which is the one "
              "that catches an asymmetric-but-self-consistent `q` pair.", "",
              f"Sample pool: `k <= 2` single-spin states, {out_d1['pool_size']} of them; "
              f"{sum(out_d1['steps_checked'].values())} steps checked.", "",
              "| move | steps | max q mismatch | max abs(A/A' - R) |", "|---|---|---|---|"]
    for name in sorted(out_d1["steps_checked"]):
        lines.append(f"| `{name}` | {out_d1['steps_checked'][name]} | "
                     f"{out_d1['worst_q_mismatch'][name]:.3e} | "
                     f"{out_d1['worst_AA_ratio'][name]:.3e} |")
    lines += ["", "## 4. D2 -- transition matrix by enumeration", "",
              "`pi` comes from `p3_reference`, which shares no code with `determinant.py`, so this "
              "is the implementation's proposal geometry and acceptance rule against an "
              "independently computed target.", ""]
    for label, out in (("single-spin space (2 partners for the other spin)", out_d2s),
                       ("joint space (all 2^n partners for the other spin)", out_d2j)):
        w = out["worst"]
        lines += [f"### {label}", "",
                  f"* `max |colsum - 1|` = **{w['column']:.3e}**",
                  f"* `max |pi P - pi|` = **{w['stationarity']:.3e}**",
                  f"* `max` relative detailed-balance residual = **{w['db']:.3e}**",
                  f"* worst offender: `{w['what']}`", "",
                  "| move | stationarity | DB residual |", "|---|---|---|"]
        for name, m in sorted(out["per_move"].items()):
            lines.append(f"| `{name}` | {m['stationarity']:.3e} | {m['db']:.3e} |")
        lines.append("")
    lines += ["## 5. Reachability -- the diagnosis and the fix", "",
              "| state | move | valid steps | invalid mass | distinct destinations |",
              "|---|---|---|---|---|"]
    for r in reach["rows"]:
        lines.append(f"| `{r['state']}` | `{r['move']}` | {r['valid']} | "
                     f"{r['invalid_mass']:.4f} | {len(r['destinations'])} |")
    lines += ["",
              f"States with no valid M1 step (M1 alone): **{reach['frozen_under_M1_alone']}** -- one "
              "state, the fully occupied sector, which is therefore absorbing under M1 and M2.",
              "",
              f"States with no valid step from M1 **or** M4: **{reach['frozen_under_M1_or_M4']}** -- "
              "the union has no absorbing state.", "",
              "## 6. Sign", "",
              f"`{sign['configurations']}` joint configurations enumerated through the independent "
              f"reference: **{sign['negative_signs']} negative weights**.  Per AGENTS.md a sampled "
              f"`<sign> < 1` would be a bug; here it is excluded exactly, not statistically.", "",
              f"## 7. The production lattice (`beta = {PROD_BETA:g}`, `n_tau = {PROD_N_TAU}`)", "",
              "D1/D2 cannot run here -- `2^64` states is not enumerable -- but the *accounting* can, "
              "and the accounting is what the diagnosis rests on.  Section 5's claim that M1 has no "
              "valid proposal from the fully occupied sector is asserted there on a `n_tau = 6` "
              "lattice; the move that fixes it will be executed at `n_tau = 64`, so it is re-checked "
              "here.  The sample is deterministic: both `k = 0` states, one single-segment state per "
              "representative length (where M1's invalid mass is largest and M4's smallest, so the "
              "two moves disagree most), and 60 random cyclic gap/segment compositions with "
              "`k <= 5`.", "",
              f"* states checked: **{prod['states_checked']}**",
              f"* conjugation identity holds on every state: **{prod['all_conjugation_ok']}**",
              f"* the admissible-insertion count, re-derived by exhaustive scan over all "
              f"`{prod['split_pairs']}` lattice pairs on {prod['brute_force_states']} states, "
              f"agrees with the gap enumeration: worst deviation "
              f"**{prod['worst_count_deviation']:.3e}**", "",
              "Section 1's `sum q + invalid == 1` is **not** repeated here, and the reason is worth "
              "recording because it looks like a violation.  At `h != 1` the recorded "
              "`log_q_forward` is a density per unit `(s, l)` -- it carries `1/beta` and "
              "`pdf = 1/(beta - h)` -- while `invalid_mass` is a probability over the "
              "`n_tau (n_tau - 1)` lattice pairs.  The two are in different units and their sum is "
              "`n_tau^2 / beta^2`-scaled rather than 1; they coincide only at `h = 1`, which is "
              "exactly why Test D2 is run at `beta = n_tau`.  This is the frozen continuum "
              "convention of `updates.py` (the spec's (5.5) carries no `h` either), the sampler "
              "never reads `invalid_mass`, and evaluating a continuum measure on a lattice carries "
              "the documented `O(h)` bias of the P4-R2 study.  The h-independent statement is the "
              "integer count, so that is what is checked.", "",
              "| state | k | M1 valid | M1 invalid | M4 valid | M4 invalid | scan deviation |",
              "|---|---|---|---|---|---|---|"]
    for r in prod["rows"][:12]:
        dev = "—" if r["count_deviation"] is None else f"{r['count_deviation']:.1e}"
        lines.append(f"| `{r['state']}` | {r['k']} | {r['M1_valid']} | {r['M1_invalid']:.4f} | "
                     f"{r['M4_valid']} | {r['M4_invalid']:.4f} | {dev} |")
    fs = prod["full_sector"]
    lines += ["",
              f"The `k = 0 full` row is the entire diagnosis, enumerated at production parameters: "
              f"M1 offers **{fs['M1_valid']}** valid proposals with invalid mass exactly "
              f"**{fs['M1_invalid']:.4f}** -- every M1 attempt there is void -- while M4 offers "
              f"**{fs['M4_valid']}** = `n_tau (n_tau - 1)`, i.e. every lattice interval, and no void "
              f"proposal in its split branch.  `n_tau = 6` was not a special case.", ""]
    md = os.path.join(args.out, "P6_E2F_verification.md")
    with open(md, "w", encoding="utf-8") as fh:
        fh.writelines("\n".join(lines) + "\n")
    print(f"wrote {e1.rel_to_root(md)}")
    print("\nVERDICT: PASS -- pre-sampling verification complete, M4 may be executed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
