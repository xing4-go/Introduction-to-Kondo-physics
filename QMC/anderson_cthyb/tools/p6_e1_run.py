"""P6-C / E1 -- recover the raw measurement series that P5 generated and never wrote.

Why this is a *read* and not a new experiment
---------------------------------------------
``Chain`` retains the full per-measurement arrays in memory (``src/sampler.py:429-447``); the P5
scan driver reduces them to summary ``Estimate``s and drops the series, the per-chain means, the
Sokal ``window``, the binning ``plateau`` and ``err_tau`` at write time.  The sampler is a pure
function of its seed, so re-executing the **identical** configuration regenerates the identical
series -- what is missing from the artifact is provenance, not samples.  This module therefore
re-runs the production path and writes down what the production path threw away.

It is deliberately cheap *because* of that, and falsifiable for the same reason: criterion A1
compares the recomputed record against ``results/p5_coarse.jsonl`` field by field.  If the
determinism claim is wrong, A1 fails and nothing downstream of it is worth running.

What is reproduced, and how
---------------------------
The chain construction below is ``phase_scan.run_point``'s body, line for line, built from the same
``build_model``/``Grid``/``UniformLength``/``Sampler`` calls and the same resolved ``ScanConfig``
(loaded through ``p5_run.config_from_json``, so an unknown config key is refused here exactly as it
was refused there).  The record it emits is assembled through ``phase_scan``'s own serialisers
(``_observables_dict``, ``_estimate_dict``, ``_acceptance_dict``, ``_validation``), so the A1
comparison is a comparison of *structures*, not of two hand-written dicts that happen to agree.

Nothing in ``src/`` is modified, wrapped or monkey-patched.  This module imports the frozen solver
and calls it; the private names it reaches for (``_weighted``, ``_estimate_dict``, ...) are imported,
never edited, which is the distinction P6 constraint 1 turns on.

What it adds to the artifact
----------------------------
Per point, per chain: the seven raw channels, the acceptance counters, the order histogram, the
per-chain ``Estimate`` for every observable.  Per point, pooled: the same ``Estimate`` *with* the
fields ``_estimate_dict`` omits (``window``, ``plateau``, ``err_tau``, ``tau_int_error``), the two
flag branches computed separately, the autocorrelation to lag 5000, the full binning curve, the
running-mean thermalisation profile, ``cov(n_up, n_dn)``, and 32-bin jackknife errors for the two
derived quantities (``n_d``, ``C_eff``) that P5 stored with no error or with a zero-covariance
assumption.

Usage
-----
    python tools/p6_e1_run.py --config config/p5_coarse.json --out results/
    python tools/p6_e1_run.py --config config/p5_coarse.json --out results/ --shard 0 --of 2

Every point owns its own ``.npz``/``.json`` pair, so shards cannot collide; each shard writes its own
manifest fragment, merged afterwards by ``tools/p6_e1_analyze.py``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import sys
import time
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import phase_scan as ps  # noqa: E402
from observables import PER_MEASUREMENT, _weighted, observables_from_chains  # noqa: E402
from p5_run import config_from_json  # noqa: E402
from sampler import Sampler  # noqa: E402
from statistics import (  # noqa: E402
    AGREEMENT_TOL,
    WINDOW_FRACTION,
    autocorrelation,
    binning_curve,
    estimate,
    tau_int_error,
)
from updates import Grid, UniformLength  # noqa: E402

__all__ = ["E1_POINTS", "safe_key", "capture", "main"]


#: The five points, with the explicit selection criterion from
#: ``docs/P6_targeted_experiment_plan.md`` §2.2.  Chosen to span the axes the audit identified,
#: not to be representative of the grid.
E1_POINTS = (
    (1.0, 6.0, "worst case: tau_int(order_dn)=1664, N_eff=9.6, insert_remove 0.003, "
               "largest inferred chain gap (98%)"),
    (1.0, 3.0, "the anomaly: the only point where three observables' chains disagree at once"),
    (0.0, 1.0, "the control: best mixing, smallest tau_int, the well-behaved end"),
    (0.5, 6.0, "symmetry: particle-hole symmetric, pair_complement acceptance exactly 1.000"),
    (0.25, 6.0, "mid-x strong coupling: a 20.4% inferred gap away from both edges"),
)

#: The raw channels written out, in the order they are stored.  ``sign`` is always +1 for this
#: model and is stored anyway: the rule is that it is tracked, not that it is assumed.
CHANNELS = ("k_up", "k_dn", "l_up", "l_dn", "l_up_dn", "l_single", "sign")

#: The seven sign-weighted observables of ``observables.PER_MEASUREMENT`` plus ``mean_sign``.  The
#: keys are the names the P5 artifact uses, so an A1 comparison is a lookup and not a translation.
ESTIMATED = ("n_up", "n_dn", "D_occ", "M_loc^2", "chi_loc", "order_up", "order_dn", "mean_sign")

#: Binning diagnostic block sizes (the plan's ``b in {1,2,4,...,512}``).
BIN_BLOCKS = [2**k for k in range(0, 10)]

#: Autocorrelation truncated here.  ``tau_int`` never needs more than ``N/2``, but 5000 is 15 % of
#: the series and covers every correlation time measured anywhere on the grid (max 1664).
RHO_LAGS = 5000

#: Number of contiguous blocks for the running-mean thermalisation profile (E3's input).
THERM_BLOCKS = 10


# ---------------------------------------------------------------------------- helpers


def safe_key(point: ps.Point) -> str:
    """``x=1.000000,y=6.000000`` -> ``x1_y6``: the record key, made filename-safe.

    ``point.key`` is kept verbatim *inside* every file; this is only the basename, and it is
    derived from ``(x, y)`` rather than from the key string so that a change to the key format
    cannot silently start writing over an unrelated file.
    """
    return f"x{point.x:g}_y{point.y:g}"


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def source_digest() -> tuple:
    """``(combined, {relpath: sha256})`` over every ``src/*.py`` -- a property of the revision.

    The P6 baseline manifest hashes the same files; this is the *run-time* record, so a report can
    state which bytes produced it rather than which bytes were supposed to.
    """
    per_file, combined = {}, hashlib.sha256()
    src = os.path.join(_ROOT, "src")
    for name in sorted(f for f in os.listdir(src) if f.endswith(".py")):
        path = os.path.join(src, name)
        digest = sha256_file(path)
        per_file[f"src/{name}"] = digest
        combined.update(f"{name}:{digest}\n".encode())
    return combined.hexdigest(), per_file


def rel_to_root(path: str) -> str:
    """Repo-relative path when it is on the same drive, absolute otherwise.

    ``os.path.relpath`` raises across Windows drives, and the smoke-test configuration writes to a
    temporary directory on another drive.  A provenance string that cannot be formed is reported as
    the absolute path rather than crashing a 13-minute run at the point of writing its manifest.
    """
    try:
        return os.path.relpath(path, _ROOT).replace("\\", "/")
    except ValueError:
        return path.replace("\\", "/")


def safe_corr(a: np.ndarray, b: np.ndarray) -> float:
    """Pearson correlation, ``nan`` when a series is constant instead of a warning and a NaN.

    A chain that never moves between two measurements gives a zero standard deviation (the smoke
    test at 300 sweeps hits this; production at 16 000 does not).  ``np.corrcoef`` divides by that
    zero and emits a RuntimeWarning on the way to returning NaN, which would put a warning into a
    production log for a quantity that is simply undefined.
    """
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.std() == 0.0 or b.std() == 0.0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def plain(obj):
    """Recursively convert numpy scalars/arrays to JSON-native types.

    ``json.dumps`` refuses ``np.float64`` on some versions and silently accepts it on others; a
    result file whose contents depend on the numpy build is not a result file.
    """
    if isinstance(obj, dict):
        return {str(k): plain(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [plain(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return plain(obj.tolist())
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    return obj


# ---------------------------------------------------------------------------- estimators


def full_estimate(est, values: np.ndarray) -> dict:
    """``Estimate`` -> dict **including** the fields ``phase_scan._estimate_dict`` drops.

    ``_estimate_dict`` writes value/error/tau_int/n_eff/n_samples/binning_error/status.  The audit's
    §7 list of quantities the artifact cannot supply is exactly the complement of that set, so it is
    written here: ``window``, ``plateau``, ``err_tau`` and ``tau_int_error``.

    Both flag branches are recomputed separately rather than read off ``status``, which ORs them.
    The audit could bound the window branch from ``SOKAL_C`` and ``n`` alone but could not *read*
    which one fired; with the series in hand it becomes a read.  The two are:

    * ``window_branch`` -- ``window > WINDOW_FRACTION * n`` (spec §7.3: the run is too short for its
      own correlation time);
    * ``estimator_branch`` -- ``|err_tau - err_bin| > AGREEMENT_TOL * err_bin`` (spec §7.4: the two
      error estimators disagree).

    ``error`` is the jackknife over bins that ``observables._weighted`` computes and stores, and
    ``err_tau``/``err_bin`` are the two estimators behind ``statistics.estimate``.  Reporting all
    three is the point: the P5 documents describe ``error`` as ``max(err_tau, err_bin)`` of the
    latter two, and 13 of 175 stored rows contradict that.
    """
    n = int(values.size)
    tau = float(est.tau_int)
    var = float(values.var(ddof=1)) if n > 1 else 0.0
    err_tau = float(np.sqrt(2.0 * tau * var / n))
    err_bin = float(est.binning_error)
    return {
        "value": float(est.value),
        "error": float(est.error),
        "bin_jackknife_error": float(est.error),
        "err_tau": err_tau,
        "binning_error": err_bin,
        "tau_int": tau,
        "tau_int_error": float(tau_int_error(values)),
        "window": int(est.window),
        "n_eff": float(est.n_eff),
        "n_samples": n,
        "plateau": [int(est.plateau[0]), int(est.plateau[1])],
        "status": str(est.status),
        "window_branch": bool(est.window > WINDOW_FRACTION * n),
        "estimator_branch": bool(err_bin > 0.0 and abs(err_tau - err_bin) > AGREEMENT_TOL * err_bin),
        "max_of_two_holds": bool(np.isclose(float(est.error), max(err_tau, err_bin),
                                            rtol=1e-12, atol=0.0)),
    }


#: The P5 record names the order observables ``order_up``/``order_dn``; ``PER_MEASUREMENT`` keys
#: them by the configuration variable they average, ``k_up``/``k_dn``.  The mapping is written out
#: rather than inferred so that a rename on either side fails loudly here instead of silently
#: returning the wrong channel.
PER_MEASUREMENT_KEY = {"order_up": "k_up", "order_dn": "k_dn"}


def series_of(chain, name: str) -> np.ndarray:
    """One channel of one chain, by the name the P5 record uses.

    ``mean_sign`` is the constant series and is handled here rather than special-cased by callers,
    so every name in :data:`ESTIMATED` can be asked for the same way.
    """
    if name == "mean_sign":
        return np.asarray(chain.sign, dtype=float)
    return np.asarray(PER_MEASUREMENT[PER_MEASUREMENT_KEY.get(name, name)](chain), dtype=float)


def bin_jackknife(values_list, sign: np.ndarray, func, n_bins: int = 32) -> tuple:
    """``(value, error)`` for a derived quantity, by the *same* 32-bin jackknife ``_weighted`` uses.

    ``observables._weighted`` bin-jackknifes a single channel; the two quantities this is for are
    functions of *two* correlated channels (``n_d = n_up + n_dn``, ``C_eff = 4 chi_loc / beta``), and
    the P5 artifact gives ``n_d`` an error of ``hypot(err_up, err_dn)`` -- i.e. assumes zero
    covariance -- and gives ``C_eff`` no error at all.  Binning the channels together and
    jackknifing the functional carries the covariance automatically, including its sign, which is
    what makes this a reconstruction rather than a re-derivation of the same assumption.

    The bin edges, the divisibility walk-down and the leave-one-out weighting reproduce
    ``_weighted`` exactly, so applying this to a single channel returns that channel's stored
    ``error`` to round-off -- which is the check that it is the same estimator and not a similar one.
    """
    n = int(sign.size)
    bins = max(2, min(int(n_bins), n // 2))
    while n % bins != 0 and bins > 2:
        bins -= 1
    edges = np.linspace(0, n, bins + 1).astype(int)
    counts = np.diff(edges)
    cols = [[float((sign[a:b] * v[a:b]).sum() / sign[a:b].sum()) for v in values_list]
            for a, b in zip(edges[:-1], edges[1:])]
    per_bin = np.asarray(cols, dtype=float)
    full = func([float((sign * v).sum() / sign.sum()) for v in values_list])
    loo = np.empty(bins)
    for i in range(bins):
        keep = np.ones(bins, dtype=bool)
        keep[i] = False
        loo[i] = func(np.average(per_bin[keep], axis=0, weights=counts[keep]))
    error = float(np.sqrt((bins - 1) / bins * ((loo - loo.mean()) ** 2).sum()))
    return float(full), error


def block_means(series: np.ndarray, n_blocks: int = THERM_BLOCKS) -> list:
    """Running-mean profile: the mean of each of ``n_blocks`` contiguous blocks.

    E1's series is 3000-sweep-thermalised, so a *drift* across these blocks is what an inadequate
    ``n_therm`` would look like from inside the measurement window.  It is a profile, not a test;
    E3 is the test.
    """
    n = series.size
    edges = np.linspace(0, n, n_blocks + 1).astype(int)
    return [float(series[a:b].mean()) for a, b in zip(edges[:-1], edges[1:])]


# ---------------------------------------------------------------------------- capture


def capture(point: ps.Point, config: ps.ScanConfig):
    """Re-execute the production run at one point and return ``(chains, wall_seconds)``.

    This is ``phase_scan.run_point``'s sampler construction, verbatim: one ``Sampler`` per seed,
    one shared ``model``/``grid``/``lengths``, so the chains differ only in their RNG stream.  The
    reduction to observables is done by the caller through ``observables_from_chains``, the same
    function ``run_point`` calls, so there is no second implementation of the physics anywhere in
    this file.
    """
    model, _, _ = ps.build_model(point, config)
    grid = Grid(point.beta, int(point.n_tau))
    lengths = UniformLength(point.beta, int(point.n_tau))
    t0 = time.time()
    chains = []
    for seed in config.seeds:
        chains.append(
            Sampler(model, grid, lengths, config.amplitude,
                    seed=int(seed), p_complement=config.p_complement)
            .run(n_therm=config.n_therm, n_meas=config.n_meas,
                 measure_every=config.measure_every)
        )
    return chains, time.time() - t0


def reproduce_record(point: ps.Point, config: ps.ScanConfig, chains: list, wall: float) -> dict:
    """The record ``phase_scan.run_point`` would have written, assembled by *its* serialisers.

    Built here rather than by calling ``run_point`` because ``run_point`` discards the chains, and
    re-running the sampler twice per point to get both the record and the chains would double a
    cost that is only defensible because it adds no samples.  The equivalence is not asserted: A1
    compares this dict against the stored one field by field, which is a stronger statement than
    having called the same function.
    """
    n_negative = int(sum(ch.n_negative_sign for ch in chains))
    obs = observables_from_chains(chains)
    ps._check_sign(point, n_negative, float(obs.mean_sign.value))
    record = {
        "key": point.key,
        "params": point.as_dict(),
        "config": config.as_dict(),
        "observables": ps._observables_dict(obs),
        "sign": ps._estimate_dict(obs.mean_sign),
        "n_negative_sign": n_negative,
        "acceptance": ps._acceptance_dict(obs.acceptance),
        "order_histogram": {
            spin: [int(v) for v in chains[0].order_histogram(spin)] for spin in ("up", "dn")
        },
        "chi2_over_chains": {
            name: {"chi2": float(d["chi2"]), "dof": int(d["dof"]), "ratio": float(d["ratio"]),
                   "p": float(d["p"])}
            for name, d in obs.chi2_over_chains.items()
        },
        "wall_seconds": round(wall, 2),
    }
    record["validation"] = ps._validation(obs, chains, n_negative, config)
    return record


def one_point(point: ps.Point, config: ps.ScanConfig, out_dir: str) -> dict:
    """Run, measure, and write one point's ``.npz`` + ``.json``.  Returns its manifest entry."""
    key = safe_key(point)
    npz_path = os.path.join(out_dir, f"p6_e1_{key}.npz")
    json_path = os.path.join(out_dir, f"p6_e1_{key}.json")
    digest, per_file = source_digest()
    started = datetime.now(timezone.utc).isoformat()

    chains, wall = capture(point, config)
    record = reproduce_record(point, config, chains, wall)
    obs = observables_from_chains(chains)

    sign = np.concatenate([np.asarray(ch.sign, dtype=float) for ch in chains])
    pooled = {name: np.concatenate([series_of(ch, name) for ch in chains]) for name in ESTIMATED}

    # ---------------------------------------------------------------- raw series (npz)
    arrays = {}
    for i, ch in enumerate(chains):
        for name in CHANNELS:
            arrays[f"ch{i}_{name}"] = np.asarray(getattr(ch, name))
        arrays[f"ch{i}_occupation_up_zero"] = np.asarray(ch.occupation_up_zero)
        arrays[f"ch{i}_occupation_dn_zero"] = np.asarray(ch.occupation_dn_zero)
        arrays[f"ch{i}_order_histogram_up"] = np.asarray(ch.order_histogram("up"), dtype=np.int64)
        arrays[f"ch{i}_order_histogram_dn"] = np.asarray(ch.order_histogram("dn"), dtype=np.int64)
    for name in ESTIMATED:
        arrays[f"pooled_{name}"] = pooled[name]
    rho_lags = min(RHO_LAGS, sign.size - 1)
    arrays["rho_lags"] = np.arange(rho_lags + 1)
    for name in ("n_up", "n_dn", "D_occ", "M_loc^2", "chi_loc", "order_up", "order_dn"):
        arrays[f"rho_{name}"] = autocorrelation(pooled[name])[: rho_lags + 1]
    for i, ch in enumerate(chains):
        for name in ("order_up", "order_dn"):
            arrays[f"rho_ch{i}_{name}"] = autocorrelation(series_of(ch, name))[: rho_lags + 1]
    for name in ("n_up", "n_dn", "D_occ", "M_loc^2", "chi_loc", "order_up", "order_dn"):
        curve = binning_curve(pooled[name], blocks=BIN_BLOCKS)
        arrays[f"binning_blocks_{name}"] = np.array([b for b, _ in curve], dtype=np.int64)
        arrays[f"binning_var_{name}"] = np.array([v for _, v in curve], dtype=float)
    for i, ch in enumerate(chains):
        for name in ("order_up", "order_dn", "n_up", "n_dn"):
            arrays[f"therm_ch{i}_{name}"] = np.array(block_means(series_of(ch, name)))
    np.savez_compressed(npz_path, **arrays)

    # ---------------------------------------------------------------- estimates (json)
    per_chain = {
        f"chain{i}": {
            "seed": int(ch.seed),
            "n_therm": int(ch.n_therm), "n_meas": int(ch.n_meas),
            "measure_every": int(ch.measure_every),
            "mean_sign": float(ch.mean_sign),
            "n_negative_sign": int(ch.n_negative_sign),
            "order_histogram": {spin: [int(v) for v in ch.order_histogram(spin)]
                                for spin in ("up", "dn")},
            "acceptance": ps._acceptance_dict(ch.acceptance_rates()),
            "estimates": {
                name: full_estimate(_weighted(np.asarray(ch.sign, dtype=float),
                                              series_of(ch, name)), series_of(ch, name))
                for name in ESTIMATED
            },
        }
        for i, ch in enumerate(chains)
    }

    estimates = {
        name: full_estimate(_weighted(sign, pooled[name]), pooled[name]) for name in ESTIMATED
    }

    # Derived quantities whose P5 provenance is weakest (audit §5).  ``C_eff`` is a bare float in
    # the P5 record -- no error, no tau_int, no flag -- and ``n_d``'s error assumes zero covariance.
    beta = float(point.beta)
    n_d_value, n_d_error = bin_jackknife([pooled["n_up"], pooled["n_dn"]], sign,
                                         lambda v: v[0] + v[1])
    c_eff_value, c_eff_error = bin_jackknife([pooled["chi_loc"]], sign, lambda v: 4.0 * v[0] / beta)
    # The single-channel control: this must reproduce the stored chi_loc error, or the jackknife
    # here is a different estimator from the one the artifact used.
    chi_check_value, chi_check_error = bin_jackknife([pooled["chi_loc"]], sign, lambda v: v[0])

    cov = float(np.cov(pooled["n_up"], pooled["n_dn"], ddof=1)[0, 1])
    corr = safe_corr(pooled["n_up"], pooled["n_dn"])
    cov_chains = [
        {"seed": int(ch.seed),
         "cov": float(np.cov(series_of(ch, "n_up"), series_of(ch, "n_dn"), ddof=1)[0, 1]),
         "corr": safe_corr(series_of(ch, "n_up"), series_of(ch, "n_dn"))}
        for ch in chains
    ]

    # Order-observable chain gap: the audit's inference (mean1 - mean0 = 2(V - h)) against the
    # directly measured per-chain means, for both spins.
    chain_gap = {}
    for spin, name in (("up", "order_up"), ("dn", "order_dn")):
        m0 = per_chain["chain0"]["estimates"][name]["value"]
        m1 = per_chain["chain1"]["estimates"][name]["value"]
        v_pool = estimates[name]["value"]
        hist = np.asarray(chains[0].order_histogram(spin), dtype=float)
        h = float((np.arange(hist.size) * hist).sum() / hist.sum())
        gap = m1 - m0
        scale = 0.5 * (abs(m0) + abs(m1))
        err0 = per_chain["chain0"]["estimates"][name]["error"]
        err1 = per_chain["chain1"]["estimates"][name]["error"]
        chain_gap[spin] = {
            "observable": name,
            "chain0_mean": m0, "chain0_error": err0,
            "chain1_mean": m1, "chain1_error": err1,
            "pooled": v_pool,
            "histogram_mean": h,
            "histogram_n": int(hist.sum()),
            "histogram_equals_chain0": bool(np.array_equal(
                hist.astype(np.int64), chains[0].order_histogram(spin))),
            "measured_gap": gap,
            "measured_gap_relative": gap / scale if scale > 0 else float("nan"),
            "inferred_gap_from_2V_minus_h": 2.0 * (v_pool - h),
            "inferred_v_minus_h": v_pool - h,
            "gap_over_combined_error": gap / float(np.hypot(err0, err1)),
        }

    payload = plain({
        "experiment": "P6-C/E1",
        "key": point.key,
        "safe_key": key,
        "params": point.as_dict(),
        "config": config.as_dict(),
        "provenance": {
            "started_utc": started,
            "finished_utc": datetime.now(timezone.utc).isoformat(),
            "wall_seconds": round(wall, 2),
            "sampler_wall_seconds": round(wall, 2),
            "source_digest": digest,
            "source_files": per_file,
            "baseline_manifest": "checkpoints/P6_baseline/p5_baseline_sha256.txt",
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "platform": platform.platform(),
            "note": ("Re-execution of the production configuration; no sampler, proposal, "
                     "Hamiltonian or sweep count was changed.  The series is recovered, not "
                     "resampled."),
        },
        "reproduced_record": record,
        "estimates": estimates,
        "per_chain": per_chain,
        "chain_gap": chain_gap,
        "derived": {
            "n_d": {"value": n_d_value, "error_bin_jackknife": n_d_error,
                    "value_stored_route": float(obs.n_d),
                    "error_stored_route_hypot": float(np.hypot(obs.n_up.error, obs.n_dn.error)),
                    "cov_n_up_n_dn": cov, "corr_n_up_n_dn": corr,
                    "covariance_term_2cov": 2.0 * cov},
            "C_eff": {"value": c_eff_value, "error_bin_jackknife": c_eff_error,
                      "value_stored_route": float(obs.c_eff)},
            "chi_loc_jackknife_control": {"value": chi_check_value, "error": chi_check_error},
            "cov_n_up_n_dn": cov, "corr_n_up_n_dn": corr, "per_chain": cov_chains,
        },
    })
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())
    return {
        "key": point.key, "safe_key": key,
        "npz": rel_to_root(npz_path),
        "npz_sha256": sha256_file(npz_path),
        "json": rel_to_root(json_path),
        "json_sha256": sha256_file(json_path),
        "wall_seconds": round(wall, 2),
        "source_digest": digest,
        "order_up_pooled": estimates["order_up"]["value"],
        "order_dn_pooled": estimates["order_dn"]["value"],
        "mean_sign": estimates["mean_sign"]["value"],
    }


# ---------------------------------------------------------------------------- driver


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--out", required=True, help="output directory (results/)")
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--of", type=int, default=1)
    args = ap.parse_args(argv)

    config, _, _ = config_from_json(args.config)
    points = [ps.point_of(x, y, config.beta, config.n_tau, config.gamma, config.D)
              for x, y, _ in E1_POINTS]
    mine = points[args.shard::args.of]
    os.makedirs(args.out, exist_ok=True)
    print(
        f"P6-C/E1: {len(points)} points, shard {args.shard}/{args.of} owns {len(mine)} "
        f"[{', '.join(safe_key(p) for p in mine)}]; beta={config.beta} n_tau={config.n_tau} "
        f"n_therm={config.n_therm} n_meas={config.n_meas} seeds={list(config.seeds)}",
        flush=True,
    )

    entries, t0 = [], time.time()
    for point in mine:
        entry = one_point(point, config, args.out)
        entries.append(entry)
        print(
            f"  [{len(entries)}/{len(mine)}] {entry['key']}  "
            f"<k_up>={entry['order_up_pooled']:.4f} <k_dn>={entry['order_dn_pooled']:.4f}  "
            f"<sign>={entry['mean_sign']:.6f}  ({entry['wall_seconds']:.0f}s)",
            flush=True,
        )

    manifest = {
        "experiment": "P6-C/E1",
        "shard": args.shard, "of": args.of,
        "config_path": args.config,
        "config": config.as_dict(),
        "source_digest": source_digest()[0],
        "wall_seconds": round(time.time() - t0, 2),
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "points": entries,
        "selection": [{"x": x, "y": y, "criterion": why} for x, y, why in E1_POINTS],
    }
    mpath = os.path.join(args.out, f"p6_e1_manifest_shard{args.shard}.json")
    with open(mpath, "w", encoding="utf-8") as fh:
        json.dump(plain(manifest), fh, indent=2, sort_keys=True)
    print(f"shard {args.shard}/{args.of}: {len(entries)} points -> {mpath}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
