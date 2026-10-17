"""F8-C diagnostic 3 -- measure the proposal normalisation directly (section 9 step 4).

Diagnostic 2 established *empirically* that the chain's stationary measure is ``h^(2k) w``.  The
mechanism behind that was read out of the source, not measured: ``Grid.log_position_density``
returns ``-ln beta`` and ``UniformLength.pdf`` returns ``1/(beta - h)``, both *densities*, while
the actual proposals draw from finite lattice sets with probabilities ``1/n_tau = h/beta`` and
``1/(n_tau - 1) = h/(beta - h)``.  Each factor is therefore low by exactly ``h``, so every
recorded insertion ``q_forward`` is the true probability divided by ``h^2``.

This script measures that, so the mechanism is a result rather than a reading.  It needs no
Monte Carlo and no weight function: the proposal space is finite, so the whole question is what
``sum_valid q + invalid`` equals, and whether the sampled frequencies match ``exp(log_q_forward)``
or ``h^2`` times them.

The sharpest single statement is the normalisation identity, because it is exact arithmetic with
no statistics at all.  Writing ``q_rec`` for what the code records and ``q_true`` for the lattice
probability it actually implements:

    insert steps:   q_true = q_rec * h^2        (two factors of h, one per proposal coordinate)
    remove steps:   q_true = q_rec              (``1/k``, already a probability)
    so:             h^2 * sum_insert q_rec + sum_remove q_rec + invalid_mass = 1

exactly.  If the recorded densities were genuine probabilities the ``h^2`` would be absent and the
sum would be ``1/h^2``.  The script asserts the identity to round-off and also measures the
frequencies, so both the arithmetic and the sampler are checked.

Nothing here is fitted, and no tolerance is chosen to make anything pass.
"""

from __future__ import annotations

import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
for _p in (_ROOT, os.path.join(_ROOT, "src"), os.path.join(_ROOT, "tools"), _HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from segments import Configuration, SpinConfig  # noqa: E402
from updates import Grid, UniformLength, InsertRemoveMove  # noqa: E402

BETA = 2.0
N_TAU = 4                                   # h = 0.5, deliberately coarse: q_rec/q_true = 0.25
N_DRAW = 200_000
SEED = 424242


def _rng(seed):
    return np.random.Generator(np.random.PCG64(seed))


def _cases():
    """Two configurations: the empty circle (insert branch only) and a ``k = 1`` sector (both)."""
    empty = Configuration(BETA, SpinConfig.empty(BETA), SpinConfig.empty(BETA))
    one = SpinConfig(BETA, starts=(0.0,), lengths=(BETA / N_TAU,))
    return [("empty (k=0)", empty), ("one segment (k=1)", Configuration(BETA, one, SpinConfig.empty(BETA)))]


def main() -> None:
    grid = Grid(BETA, N_TAU)
    lengths = UniformLength(BETA, N_TAU)
    move = InsertRemoveMove(grid, lengths)
    h = grid.h
    print("=" * 100)
    print("F8-C diagnostic 3 -- is each recorded insertion ``q_forward`` low by exactly h^2 ?")
    print("=" * 100)
    print(f"  beta = {BETA}   n_tau = {N_TAU}   h = {h}   h^2 = {h ** 2}")
    print(f"  Grid.log_position_density() = {grid.log_position_density():.12f}  "
          f"(true lattice log probability of one position: {np.log(h / BETA):.12f})")
    print(f"  UniformLength.pdf(h)        = {lengths.pdf(h):.12f}  "
          f"(true probability of one length:             {1.0 / (N_TAU - 1):.12f})")
    print()
    print("  Both recorded densities are low by a factor h (one per proposal coordinate), so the")
    print("  recorded product is low by h^2.  Measured below, not assumed.")
    print()

    ok = True
    for label, config in _cases():
        valid, invalid = move.transitions(config, "up")
        ins = [s for s in valid if s.kind == "insert"]
        rem = [s for s in valid if s.kind == "remove"]
        q_rec_ins = sum(float(np.exp(s.log_q_forward)) for s in ins)
        q_rec_rem = sum(float(np.exp(s.log_q_forward)) for s in rem)
        rng = _rng(SEED)
        counts: dict = {}
        n_void = 0
        for _ in range(N_DRAW):
            st = move.step(config, "up", rng)
            if not st.valid:
                n_void += 1
            else:
                counts[repr(st.config)] = counts.get(repr(st.config), 0) + 1

        print(f"  --- {label}: {len(ins)} insert proposal(s), {len(rem)} removal proposal(s), "
              f"invalid_mass = {invalid:.12f}")
        #: EXACT normalisation identity: no statistics involved.
        total = h ** 2 * q_rec_ins + q_rec_rem + invalid
        print(f"      h^2 * sum(insert q_rec) + sum(remove q_rec) + invalid_mass = {total:.15f}"
              f"   (must be 1)")
        if abs(total - 1.0) > 1e-12:
            ok = False
            print("      *** identity violated -- the h^2 mechanism is NOT what the code does ***")

        #: Frequency test: the sampler's own draws vs the recorded density.
        emp_valid = (N_DRAW - n_void) / N_DRAW
        pred_valid = sum(float(np.exp(s.log_q_forward)) for s in valid)
        print(f"      valid fraction: sampled {emp_valid:.6f}, recorded q_rec sums to "
              f"{pred_valid:.6f}, implied q_true sums to "
              f"{(h ** 2 * q_rec_ins + q_rec_rem):.6f}, exact true mass {1.0 - invalid:.6f}")
        if ins:
            per_out = {repr(s.config): float(np.exp(s.log_q_forward)) for s in ins}
            worst = 0.0
            for key, q_rec in per_out.items():
                f = counts.get(key, 0) / N_DRAW
                if q_rec > 0 and f > 0:
                    worst = max(worst, abs(f / q_rec - h ** 2) / h ** 2)
            print(f"      per-outcome  sampled_freq / q_rec  vs  h^2 = {h ** 2}: "
                  f"worst relative deviation {worst:.4f}")
            if worst > 0.05:
                ok = False
                print("      *** sampled frequencies do not match h^2 * q_rec ***")
        else:
            print("      (no admissible insertion from this configuration -- removal branch only)")
        print()

    print("=" * 100)
    if ok:
        print("  => The recorded insertion q_forward is the true lattice probability divided by")
        print("     h^2, exactly.  Therefore the sampler's invariant measure is pi = h^(2k) w --")
        print("     the discretised physical measure -- and NOT w.  Diagnostic 2's measured")
        print("     agreement with h^(2k)w is explained, and it is the *correct* physical target.")
    else:
        print("  => Mechanism NOT confirmed.  Stop and re-derive before trusting diagnostic 2.")
    print("=" * 100)


if __name__ == "__main__":
    main()
