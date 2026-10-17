"""F8-C, part 1 -- exact lattice stationarity of the chain, with nothing extrapolated.

What this tests, and what it does NOT test
------------------------------------------
F8-C needs the sampler to hit the *physical* target.  That is established by three legs, and it is
important not to confuse them:

* **F8-B (already done, separate script).**  The production weight ``w(C)`` equals the exact
  Hamiltonian weight: ``sum_C w(C)/Z_at`` reproduces the F8-E oracle's ``c_{k_up,k_dn}``, the
  ``(1,0)`` calibration extrapolating to ``0.999998`` against a number it was never fitted to, and
  the discriminating ``(2,0)`` ratio to ``0.997107`` (candidate C would need ``2``).
* **F8-C part 1 (this script).**  The *chain* samples ``pi(C) = h^(2k(C)) w(C)`` -- the production
  weight times the lattice cell volume -- exactly, on a lattice, measured against that same
  measure obtained by brute-force enumeration of all ``2^n_tau x 2^n_tau`` spin-configuration
  pairs.  No extrapolation in ``h``, no discretisation error: both sides are the same lattice, so
  the only thing under test is whether the move set leaves the chain stationary at ``h^(2k) w``
  rather than at, say, ``h^(2k) w/(k_up! k_dn!)``.  (``pi`` is *not* ``w``; see the cell-volume
  section below, which records the error the first version of this script made.)
* **F8-C part 2 (``F8C_sampler_validation.py``).**  The chain's ``(k_up,k_dn)`` ratios extrapolated
  to ``h -> 0`` and compared with the oracle's continuum coefficients.

Leg 1 can decide B vs C **for the sampler's target**: candidate C carries the same ``h^(2k)`` cell
volume (the ``h^(2k)`` comes from the proposal convention, not from ``w``), so under C the
discriminating rows are still exactly halved, and the enumeration evaluates that alternative
exactly.  What leg 1 cannot do is pin ``w`` itself to the Hamiltonian -- if ``w`` were wrong, both
sides would be wrong together, which is exactly the failure mode section 5 warns about.  So leg 1
is *necessary but not sufficient*; leg 2 pins the weight to the Hamiltonian and leg 3 closes the
chain-vs-Hamiltonian loop.  All three are run.

Why part 1 is the sharp leg
---------------------------
Part 2's discriminating signal is noise-amplified by the ``h -> 0`` extrapolation: it recovers
``R(2,0) = 0.0730 +- 0.0201`` against an exact ``0.0736`` (candidate C: ``0.0368``), so it prefers
B by a wide margin but only excludes C at about ``1.8 sigma``.  Part 1 has no extrapolation at all
and no normalisation to estimate: the discriminating rows are compared against exactly enumerated
numbers, so the whole question is whether the chain's counting error on them is small enough.  The
cell-volume weighting makes those rows *small* -- ``h^(2k)`` suppresses high ``k`` -- so this is
the one place where the statistical cost is real, and the run reports the achieved error rather
than assuming it.

THE CELL VOLUME, and an error this script made on its first run
---------------------------------------------------------------
The lattice stationary measure of the chain is **not** ``pi(C) ∝ w(C)``.  It is

    pi(C)  ∝  h^(2 k(C)) * w(C),

the cell volume times the weight -- the discretisation of the physical measure ``w(C) ds dl``.
The ``h^2`` per insertion comes from the proposal convention: :meth:`Grid.log_position_density`
returns the continuum *density* ``1/beta`` where the lattice proposal *probability* is
``1/n_tau = h/beta``, and ``UniformLength.pdf`` returns the density ``1/(beta - h)`` where one
lattice length carries probability ``h/(beta - h)``.  The recorded ``q_forward`` is therefore the
true probability divided by ``h^2``, while the recorded removal ``q_reverse = 1/(k+1)`` is exact,
so the recorded acceptance is ``h^2`` times the true Metropolis ratio per insertion.

**The first run of this script compared the chain against ``pi ∝ w`` and FAILED at 381 sigma on
``P(0,0)`` (chain 0.719, "exact" 0.0077).**  The failure was in this script, not in production:
``tools/p3_reference.py`` states the identity as holding *on a lattice with ``beta = n_tau``
(``h = 1``)*, which is exactly the regime P3's exact tests use, and this script had applied that
``h = 1`` identity at ``h = 0.2``.  ``docs/_f8c_diag1.py``/``_f8c_diag2.py`` located it: the chain
is equilibrated (10x the sweeps moved ``<k_up>`` by 1e-4) and its frequencies match ``h^(2k) w``
to 2.7 sigma while rejecting ``w`` at 3312 sigma.  The corrected target below is that one.

This also settles what would otherwise look like a licence to "fix" the sampler: adding a
``2k ln h`` term to the weight would double-count the cell volume and break it.  Section 4's
instruction not to introduce one was right.

Nothing in this file is fitted, and no tolerance is chosen to make a comparison succeed.

The enumeration is exhaustive, not sampled
------------------------------------------
``sum_C w(C)`` runs over every pair of spin configurations, so the exact side carries no error bar
at all and the normalisation is exact (there is no ``k > deg`` tail: this is the lattice measure,
whose state space is finite).  That is why this script, unlike part 2, never has to estimate a
normalisation.

Environment: numpy + ``src/`` + ``tools/p3_reference.py`` geometry.  Deterministic given the seeds.
"""

from __future__ import annotations

import math
import os
import sys
import time

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
for _p in (_ROOT, os.path.join(_ROOT, "src"), os.path.join(_ROOT, "tools")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import p3_reference as ref  # noqa: E402
from hybridization import Hybridization  # noqa: E402
from local_weight import WeightModel  # noqa: E402
from model import Parameters  # noqa: E402
from sampler import Sampler, lattice_kernel  # noqa: E402
from segments import Configuration, SpinConfig  # noqa: E402
from updates import Grid, UniformLength  # noqa: E402

# Same model as F8-C part 2 and as the F8-E oracle.
BETA = 2.0
EPS_D, U = -0.5, 1.2
GAMMA, D = 1.0, 10.0
E_K = [-0.7, 0.6]
V_K = [0.4, 0.3]

#: Sized by measured cost, not by taste.  ``log_weight`` on a configuration that actually carries
#: segments costs ~75 us (the 1.8 us figure is the trivial empty-empty fast path), and the
#: enumeration visits ``2**n_tau`` squared pairs, so:
#:     n_tau = 8  -> 65536 pairs      -> ~31 s
#:     n_tau = 10 -> 1048576 pairs    -> ~8 min      <-- chosen
#:     n_tau = 12 -> 16777216 pairs   -> ~100 min    (over the per-benchmark ceiling)
#: A coarse lattice costs nothing here: both sides of the comparison are the *same* lattice, so
#: there is no discretisation error to converge away.  ``h = 0.2`` is fine.
N_TAU = 10
N_SEEDS = 8
SEED0 = 20261011
N_THERM = 2000
N_MEAS = 30000
MEASURE_EVERY = 1
P_COMPLEMENT = 1.0
SHIFT_AMPLITUDE = 0.5
N_BLOCKS = 32

#: Sectors reported.  The full sector table is enumerated; these are the rows compared to the chain.
SECTORS = [(0, 0), (0, 1), (1, 0), (1, 1), (2, 0), (0, 2), (2, 1), (1, 2)]
REF = (1, 0)

_HYB = Hybridization(BETA, gamma=GAMMA, D=D)
KERNEL = lambda t: _HYB.tau_discrete(E_K, V_K, t)  # noqa: E731


def build_model(n_tau: int):
    kern = lattice_kernel(KERNEL, BETA, n_tau)
    return WeightModel(Parameters(eps_d=EPS_D, U=U, beta=BETA, gamma=GAMMA, D=D), kern, kern)


def spin_of_bits(bits):
    """Bit string -> :class:`SpinConfig`, with the convention-C1 extremes handled explicitly.

    ``all-ones`` is the **fully occupied** sector (``k = 0``, determinant 1, no segments), not an
    ``n_tau``-segment sector; ``all-zeros`` is the empty one.  Both have ``k = 0``.  Getting this
    wrong is what produced a spurious factor ``3.42`` in the first run of the F8-B discriminator.
    """
    if all(int(b) for b in bits):
        return SpinConfig.occupied(BETA)
    starts, ends = ref.segments_of_bits(bits, BETA, len(bits))
    if starts.size == 0:
        return SpinConfig.empty(BETA)
    return SpinConfig(BETA, starts=tuple(starts), lengths=tuple(ends - starts))


def exact_lattice_sectors(model, n_tau: int):
    """``(S, total, S_c, total_c)``: exhaustive sums over **all** configuration pairs, one pass.

    Every configuration is visited exactly once: ``2**n_tau`` bit strings per spin, paired.  The
    ``(k_up, k_dn)`` label is ``(ref.order(bits_up), ref.order(bits_dn))`` -- the independent
    bit-string geometry of ``tools/p3_reference.py``, not the sampler's own bookkeeping.

    ``S`` is the exact lattice measure of the production weight ``w``.  ``S_c`` is the same
    enumeration with the candidate-C weight ``w/(k_up! k_dn!)``, formed from the *same* weight
    calls so the two are directly comparable; it is the alternative hypothesis, computed rather
    than asserted.
    """
    per_spin = []
    for state in range(1 << n_tau):
        bits = ref.bits_of(state, n_tau)
        per_spin.append((ref.order(bits), spin_of_bits(bits)))
    S: dict = {}
    S_c: dict = {}
    total = 0.0
    total_c = 0.0
    for ku, up in per_spin:
        for kd, dn in per_spin:
            log_abs, sign = model.log_weight(Configuration(BETA, up, dn))
            if sign < 0.0:
                raise AssertionError(
                    "negative weight in the enumeration -- AGENTS.md: <sign> < 1 for this model "
                    "means a bug, not physics"
                )
            w = float(np.exp(log_abs))
            S[(ku, kd)] = S.get((ku, kd), 0.0) + w
            total += w
            wc = w / (math.factorial(ku) * math.factorial(kd))
            S_c[(ku, kd)] = S_c.get((ku, kd), 0.0) + wc
            total_c += wc
    return S, total, S_c, total_c


def sampled_sectors(model, n_tau: int):
    """``(P, dP, sign_min, chi2)``: pooled per-sector frequencies from ``N_SEEDS`` chains."""
    grid = Grid(BETA, n_tau)
    lengths = UniformLength(BETA, n_tau)
    series = {k: [] for k in SECTORS}
    per_seed = {k: [] for k in SECTORS}
    sign_min, tau_max = 1.0, 0.0
    for j in range(N_SEEDS):
        sampler = Sampler(model, grid, lengths, SHIFT_AMPLITUDE,
                          seed=SEED0 + 1000 * n_tau + j, p_complement=P_COMPLEMENT)
        chain = sampler.run(n_therm=N_THERM, n_meas=N_MEAS, measure_every=MEASURE_EVERY)
        if chain.n_negative_sign:
            raise AssertionError(f"negative weight sign: <sign> = {chain.mean_sign}")
        sign_min = min(sign_min, chain.mean_sign)
        ku, kd = chain.k_up.astype(np.int64), chain.k_dn.astype(np.int64)
        for k in SECTORS:
            s = ((ku == k[0]) & (kd == k[1])).astype(float)
            series[k].append(s)
            per_seed[k].append(float(s.mean()))
        tau_max = max(tau_max, ref.tau_int(series[SECTORS[0]][-1])[0])

    P, dP, chi2s = {}, {}, []
    for k in SECTORS:
        pooled = np.concatenate(series[k])
        block = max(1, pooled.size // N_BLOCKS)
        bm = ref.block_means(pooled, block)
        P[k] = float(bm.mean())
        dP[k] = float(bm.std(ddof=1) / np.sqrt(bm.size))
        v = np.asarray(per_seed[k])
        sigma_seed = dP[k] * np.sqrt(N_SEEDS)
        if sigma_seed > 0:
            chi2s.append((float(v.std(ddof=1)) / sigma_seed) ** 2)
    return P, dP, sign_min, float(np.mean(chi2s)), tau_max


def main() -> None:
    print("=" * 100)
    print("F8-C part 1 -- exact lattice stationarity: chain frequencies vs exhaustive enumeration")
    print("=" * 100)
    print(f"  beta = {BETA}   eps_d = {EPS_D}   U = {U}   eps_k = {E_K}   V_k = {V_K}")
    print(f"  n_tau = {N_TAU}   (h = {BETA / N_TAU:.4f})   "
          f"{1 << N_TAU} x {1 << N_TAU} = {(1 << N_TAU) ** 2} configuration pairs")
    print()

    model = build_model(N_TAU)
    h = BETA / N_TAU
    t0 = time.time()
    S, total, S_c, total_c = exact_lattice_sectors(model, N_TAU)
    print(f"  exhaustive enumeration: {len(S)} occupied sectors, sum_C w(C) = {total:.12e}"
          f"   [{time.time() - t0:.1f} s]")
    print()

    #: THE CELL VOLUME.  ``h**(2k)`` with ``k = k_up + k_dn`` -- the volume of one lattice cell of
    #: the ``2k``-dimensional subspace of segment starts and lengths that the ``k`` insertions
    #: parameterise.  This is what makes ``pi`` a measure rather than a density; see the module
    #: docstring.  Applied to *both* hypotheses, since it comes from the proposals, not the weight.
    cell = {k: h ** (2 * (k[0] + k[1])) for k in S}
    tot_pi = sum(S[k] * cell[k] for k in S)
    tot_pi_c = sum(S_c[k] * cell[k] for k in S)

    P_exact = {k: S[k] * cell[k] / tot_pi for k in SECTORS}
    P_cand_c = {k: S_c[k] * cell[k] / tot_pi_c for k in SECTORS}
    print(f"  cell-volume-weighted lattice measure: tot_pi = sum_k h^(2k) S_k = {tot_pi:.12e}")
    print(f"    (this is the lattice approximation to Z/Z_bath = 10.4680959082 from the F8-E oracle,")
    print(f"     with the expected O(h) deficit; reported for orientation only, NOT a pass criterion)")
    print()
    print(f"  {'sector':>9} {'h^(2k)':>12} {'sum_C w(C)':>18} {'P_exact (B)':>18} {'P/P_ref':>12}")
    for k in SECTORS:
        print(f"  {str(k):>9} {cell[k]:12.3e} {S[k]:18.12e} {P_exact[k]:18.12e} "
              f"{P_exact[k] / P_exact[REF]:12.6f}")
    print()

    P_s, dP, sign_min, chi2, tau = sampled_sectors(model, N_TAU)
    print(f"  chain: {N_SEEDS} seeds x {N_MEAS} measurements (therm {N_THERM}); "
          f"tau_int = {tau:.2f}, chi2_red(seed) = {chi2:.2f}, <sign> = {sign_min:.5f}")
    print()
    print("  The exact side has NO error bar: it is a complete enumeration, not a sample.  So every")
    print("  pull below is 'chain value vs an exactly known number', and the only uncertainty is")
    print("  the chain's own.")
    print()
    print(f"  {'sector':>9} {'P_chain':>18} {'+-':>11} {'P_exact':>18} {'pull':>8} "
          f"{'P_chain/P_exact':>16}")
    worst, failed = 0.0, []
    for k in SECTORS:
        pull = (P_s[k] - P_exact[k]) / dP[k]
        rel = P_s[k] / P_exact[k]
        flag = ""
        if abs(pull) >= 4.0:
            failed.append(k)
            flag = "  <-- OUTSIDE 4 sigma"
        worst = max(worst, abs(pull))
        print(f"  {str(k):>9} {P_s[k]:18.12e} {dP[k]:11.3e} {P_exact[k]:18.12e} {pull:8.2f} "
              f"{rel:16.6f}{flag}")
    print()

    #: The hypothetical target under candidate C, for the discriminating comparison.  Computed by
    #: the same exhaustive enumeration in the same pass as ``S``, so it is the alternative
    #: hypothesis evaluated exactly rather than asserted.
    print("  Candidate C, evaluated exactly rather than asserted.  Under ``rho = w/(k_up! k_dn!)``")
    print("  the sector sum is ``sum_{C in sector} w/k_up!k_dn!`` (taken over all pairs in the same")
    print("  pass as the B sums) and the cell volume is unchanged -- it comes from the proposals, not")
    print("  from the weight.  Rows with ``k_up <= 1`` and ``k_dn <= 1`` have all factorials equal to")
    print("  1 and cannot discriminate; the power is in (2,0), (0,2), (2,1), (1,2).")
    print(f"  {'sector':>9} {'P_chain':>18} {'+-':>11} {'P_B (exact)':>18} {'pull_B':>8} "
          f"{'P_C (exact)':>18} {'pull_C':>8} {'closer':>7}")
    worst_c = 0.0
    for k in SECTORS:
        pb, pc = P_exact[k], P_cand_c[k]
        pullb = (P_s[k] - pb) / dP[k]
        pullc = (P_s[k] - pc) / dP[k]
        if k not in ((0, 0), (0, 1), (1, 0), (1, 1)):
            worst_c = max(worst_c, min(abs(pullb), abs(pullc)))
        closer = "B" if abs(pullb) < abs(pullc) else "C"
        print(f"  {str(k):>9} {P_s[k]:18.12e} {dP[k]:11.3e} {pb:18.12e} {pullb:8.2f} "
              f"{pc:18.12e} {pullc:8.2f} {closer:>7}")
    print()

    print(f"  worst |pull| vs the exact cell-volume-weighted lattice measure (candidate B) = "
          f"{worst:.2f}")
    if not failed:
        print("  => F8-C part 1 PASS: the chain is stationary at ``h^(2k) w`` itself, on a lattice")
        print("     where that exact measure is known by complete enumeration.  No extrapolation,")
        print("     no discretisation error, no estimated normalisation, no fitted tolerance.")
    else:
        print(f"  => F8-C part 1 FAILED at {failed}.  The chain is not sampling h^(2k) w.  STOP.")

    print()
    print("  Scope of this result.  It shows the chain's target IS the production weight w times the")
    print("  lattice cell volume h^(2k) -- i.e. the chain samples the discretised *physical measure*")
    print("  w(C) ds dl, which is the thing the physics asks for.  It does NOT by itself show w is")
    print("  the Hamiltonian (that is F8-B and leg 2), and the C columns here test the sampler's own")
    print("  target, not w's correctness.  The three legs together close the loop; each is reported")
    print("  with this scope attached rather than being allowed to overclaim.")


if __name__ == "__main__":
    main()
