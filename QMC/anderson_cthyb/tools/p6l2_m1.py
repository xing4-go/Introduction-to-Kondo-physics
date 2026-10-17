"""P6-L2 task 2 -- reconstruct M1, and reconstruct it *correctly*.

What is reproduced
------------------
The frozen M1 test, exactly as ``docs/P6_K_production_criteria.md`` writes it and exactly as
``tools/p6l1_analyze.py::m1`` implements it: for every chain,

    z_hypot = (n_up - n_dn) / hypot(sigma_up, sigma_dn),   reject if |z_hypot| > 3

and likewise for the mean expansion order.  The reproduction is asserted against
``results/p6l1_analysis.json`` value for value, so that everything below is a statement about the
same failures P6-L1 reported and not about a re-implementation that happens to differ.

What is corrected
-----------------
``hypot(sigma_up, sigma_dn)`` is the standard error of a difference **of two independent
estimators**.  ``n_up`` and ``n_dn`` are not independent: both are read off the same configuration
at the same sweep, so the pairing is exact and the honest error of the difference is the error of
the *paired difference series* ``g_t = n_up(t) - n_dn(t)``.  Two independent routes are computed:

* **paired route** -- run the repository's own frozen estimator on ``g``.  This is "use paired
  measurements whenever possible" taken literally: no independence assumption is made anywhere,
  because the covariance and the autocorrelation of the difference are both carried by the series
  itself.
* **covariance route** -- the algebraic identity
  ``Var(gbar) = Var(ubar) + Var(dbar) - 2 Cov_sym`` evaluated with the same Sokal window for every
  term, so that the identity is exact by construction and each piece is separately attributable.

The two must agree; if they do not, the estimator is not measuring what this stage claims.

The mechanism, stated as an identity rather than a story
--------------------------------------------------------
Because the decomposition is exact, the *entire* discrepancy between ``hypot`` and the truth sits
in the covariance term -- there is no third contribution for a "tau_int mismatch" to occupy.  What
P6-L1 reported as two mechanisms (spin anticorrelation, and a slower spin mode) is one mechanism
seen twice: an anti-correlated pair has ``gamma_gg(s) = gamma_uu + gamma_dd - 2 gamma_ud`` larger at
every lag, so its integrated autocorrelation time is longer by construction.  This tool measures
both views and reports them as one, rather than listing them as independent causes.

No Monte Carlo sampling.  Everything here is computed from the 72 frozen chains.

Usage
-----
    python -I tools/p6l2_m1.py [--boot 200]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, _HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))

import p6l1_analyze as L1  # noqa: E402
from statistics import autocorrelation, tau_int  # noqa: E402

BETA = 10.0
OUT = os.path.join(_ROOT, "results", "p6l2_m1.json")
L1_ANALYSIS = os.path.join(_ROOT, "results", "p6l1_analysis.json")
CELLS = tuple(f"x1_y6_ntau{r}_{a}" for r in (64, 96, 128) for a in ("D", "E"))
#: The cells the frozen M1 rejects, for the reproduction assertion.  Hard-coded rather than read
#: from the analysis file so that a change in the file cannot silently redefine "reproduced".
M1_FAILING_CELLS_FROZEN = ("x1_y6_ntau64_E", "x1_y6_ntau128_D", "x1_y6_ntau128_E")


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ------------------------------------------------------------------ cross-covariance machinery

def cross_cov(u: np.ndarray, d: np.ndarray, max_lag: int) -> np.ndarray:
    """``gamma_ud(s)`` for ``s = 0..max_lag``, the *biased* lag-s cross covariance ``/ N``.

    Written as an explicit lag loop rather than by FFT.  The FFT route is O(N log N) instead of
    O(N * max_lag), but it hides a sign/direction convention in an index that is easy to get
    backwards and impossible to notice: a transposed cross spectrum still returns a plausible
    symmetric-looking array.  At ``N = 16000`` and ``max_lag ~ 100`` the loop is ~1.6 M multiplies
    per series, which is nothing, and the direction is then checkable by eye.

    ``gamma_ud(s) = (1/N) sum_{t<N-s} (u_t - ubar)(d_{t+s} - dbar)``, so ``u`` leads ``d``.
    """
    uc = u - u.mean()
    dc = d - d.mean()
    n = u.size
    out = np.empty(max_lag + 1, dtype=float)
    for s in range(max_lag + 1):
        out[s] = float((uc[: n - s] * dc[s:]).sum() / n)
    return out


def long_run_covariance(u: np.ndarray, d: np.ndarray, window: int) -> dict:
    """The covariance of the two *means*, ``Cov(ubar, dbar)``, summed to ``window``.

    ``Cov(ubar, dbar) = (1/N) [ gamma_ud(0) + sum_{s>=1} (gamma_ud(s) + gamma_du(s)) ]``.

    The same ``window`` must be used for every term of the decomposition, which is why it is passed
    in rather than chosen here: with a common window the identity
    ``Var(gbar) = Var(ubar) + Var(dbar) - 2 Cov`` holds term by term, so the three pieces can be
    attributed without a residual to hide in.
    """
    gu = cross_cov(u, u, window)
    gd = cross_cov(d, d, window)
    gud = cross_cov(u, d, window)
    gdu = cross_cov(d, u, window)
    n = u.size
    var_u = float((gu[0] + 2.0 * gu[1:].sum()) / n)
    var_d = float((gd[0] + 2.0 * gd[1:].sum()) / n)
    cov = float((gud[0] + (gud[1:] + gdu[1:]).sum()) / n)
    var_g = float(var_u + var_d - 2.0 * cov)
    return {"window": int(window), "var_mean_u": var_u, "var_mean_d": var_d,
            "cov_mean_u_d": cov, "var_mean_gap_from_decomposition": var_g,
            "gamma_ud_0": float(gud[0]), "n_lags_summed": int(window),
            # The properly normalised long-run correlation.  Unlike the lag-0-only ratio P6-L1
            # reported, this one is bounded by +-1 by construction, so a value outside that range
            # here would be a bug rather than a diagnostic.
            "r_long_run": (cov / math.sqrt(var_u * var_d)) if (var_u > 0 and var_d > 0) else None}


# ---------------------------------------------------------------------------- per chain

def chain_m1(ch: dict) -> dict:
    a = ch["arrays"]
    l_up = a["l_up"].astype(float)
    l_dn = a["l_dn"].astype(float)
    k_up = a["k_up"].astype(float)
    k_dn = a["k_dn"].astype(float)

    u, d = l_up / BETA, l_dn / BETA
    g = u - d
    kg = k_up - k_dn

    su, sd, sg = L1.est(u), L1.est(d), L1.est(g)
    sku, skd, skg = L1.est(k_up), L1.est(k_dn), L1.est(kg)

    # --- the frozen M1, verbatim: hypot denominator, 3 sigma, both quantities
    gap = su["value"] - sd["value"]
    s_hyp = math.hypot(su["error"], sd["error"])
    z_hyp = gap / s_hyp if s_hyp > 0 else float("nan")
    kgap = sku["value"] - skd["value"]
    ks_hyp = math.hypot(sku["error"], skd["error"])
    kz_hyp = kgap / ks_hyp if ks_hyp > 0 else float("nan")

    # --- the paired correction: the estimator applied to the difference series itself
    z_pair = gap / sg["error"] if sg["error"] > 0 else float("nan")
    kz_pair = kgap / skg["error"] if skg["error"] > 0 else float("nan")

    # --- the covariance route, with a common window so the identity is exact
    win = int(tau_int(g)[1])
    cov_occ = long_run_covariance(u, d, win)
    win_k = int(tau_int(kg)[1])
    cov_ord = long_run_covariance(k_up, k_dn, win_k)
    s_cov = math.sqrt(max(cov_occ["var_mean_gap_from_decomposition"], 0.0))
    ks_cov = math.sqrt(max(cov_ord["var_mean_gap_from_decomposition"], 0.0))

    # The tau-branch of the frozen estimator, so the decomposition can be compared against the
    # paired route without the binning branch's max() obscuring which one is in play.
    def tau_err(e, n):
        return math.sqrt(2.0 * e["tau_int"] * float(np.var(n, ddof=1)) / n.size)

    return {
        "index": ch["index"], "seed": ch["seed"],
        "occupation": {
            "n_up": su["value"], "n_dn": sd["value"], "gap": gap,
            "sigma_hypot": s_hyp, "sigma_paired": sg["error"],
            "sigma_paired_tau_branch": tau_err(sg, g),
            "sigma_covariance_route": s_cov,
            "z_hypot": z_hyp, "z_paired": z_pair,
            "ratio_sigma_paired_over_hypot": (sg["error"] / s_hyp) if s_hyp > 0 else None,
            "tau_int_up": su["tau_int"], "tau_int_dn": sd["tau_int"],
            "tau_int_gap": sg["tau_int"],
            "var_up_series": float(np.var(u, ddof=1)), "var_dn_series": float(np.var(d, ddof=1)),
            "var_gap_series": float(np.var(g, ddof=1)),
            "lag0_variance_ratio": (float(np.var(g, ddof=1))
                                    / (float(np.var(u, ddof=1)) + float(np.var(d, ddof=1)))),
            "lag0_pearson_r": float(np.corrcoef(u, d)[0, 1]),
            "window_used": int(su["window"]), "n_eff_gap": sg["n_eff"],
            "status_up": su["status"], "status_dn": sd["status"], "status_gap": sg["status"],
            "which_error_won_up": ("binning" if su["binning_error"] >= su["tau_int_error"]
                                   else "tau_int"),
            "which_error_won_dn": ("binning" if sd["binning_error"] >= sd["tau_int_error"]
                                   else "tau_int"),
            "which_error_won_gap": ("binning" if sg["binning_error"] >= sg["tau_int_error"]
                                    else "tau_int"),
            "decomposition": cov_occ,
            "identity_residual_var": float(
                cov_occ["var_mean_gap_from_decomposition"] - sg["error"] ** 2),
            # hypot vs truth, split into "the part hypot already had" and "the covariance it
            # omitted".  These two numbers ARE the mechanism.
            "share_of_sigma_gap_sq_from_each_own_variance":
                (cov_occ["var_mean_u"] + cov_occ["var_mean_d"])
                / cov_occ["var_mean_gap_from_decomposition"]
                if cov_occ["var_mean_gap_from_decomposition"] > 0 else None,
            "share_of_sigma_gap_sq_from_covariance":
                (-2.0 * cov_occ["cov_mean_u_d"]) / cov_occ["var_mean_gap_from_decomposition"]
                if cov_occ["var_mean_gap_from_decomposition"] > 0 else None,
        },
        "order": {
            "mean_k_up": sku["value"], "mean_k_dn": skd["value"], "gap": kgap,
            "sigma_hypot": ks_hyp, "sigma_paired": skg["error"],
            "z_hypot": kz_hyp, "z_paired": kz_pair,
            "ratio_sigma_paired_over_hypot": (skg["error"] / ks_hyp) if ks_hyp > 0 else None,
            "tau_int_up": sku["tau_int"], "tau_int_dn": skd["tau_int"],
            "tau_int_gap": skg["tau_int"],
            "window_used": int(sku["window"]), "n_eff_gap": skg["n_eff"],
            "status_gap": skg["status"],
            "decomposition": cov_ord,
            "sigma_covariance_route": ks_cov,
        },
        "frozen_m1_chain_pass": bool(abs(z_hyp) <= 3.0 and abs(kz_hyp) <= 3.0),
    }


# ------------------------------------------------------------------------ bootstrap machinery

def analytic_relative_sd_of_sigma(e: dict) -> float:
    """``sd(sigma_hat)/sigma_hat`` for the frozen ``tau_int``-branch estimator, in closed form.

    ``err_tau^2 = 2 tau V / N`` is a product of three estimated quantities:

        ``(d err_tau / err_tau)^2 = 1/4 [ Var(tau)/tau^2 + Var(V)/V^2 ]``
        ``Var(tau)/tau^2 = 2(2W+1)/N``                (Wolff's formula, src/statistics.py)
        ``Var(V)/V^2     = 2/n_eff,  n_eff = N/(2 tau)``

    This is the estimator's *own* uncertainty, and it is the right scale for asking whether an
    isolated z is a statement about the sampler or about the error bar.  It is reported instead of
    the block bootstrap's spread because the bootstrap is measurably biased here -- see
    :func:`block_bootstrap_sigma`.
    """
    n = e["n_samples"]
    tau = e["tau_int"]
    w = e["window"] or 0
    var_rel = 0.25 * (2.0 * (2 * w + 1) / n + 2.0 / max(n / (2.0 * tau), 1.0))
    return float(math.sqrt(var_rel))


def block_bootstrap_sigma(series: np.ndarray, tau: float, boot: int, seed: int,
                          block_mult: float = 4.0) -> dict:
    """Distribution of the estimator's own standard error under a block bootstrap of ``series``.

    **This estimator is biased low at every block length, and the bias is measured rather than
    assumed away.**  Resampling whole blocks with replacement sets the between-block correlation to
    zero, so the resampled series' autocorrelation function is

        ``rho*(s) ~= rho(s) * (1 - s/L)``

    -- each lag ``s`` keeps only the ``(1 - s/L)`` fraction of its pairs that fall inside one block.
    The Sokal window here is ``W ~= 5-6 tau``, so a block of ``4 tau`` truncates the very sum the
    estimator is integrating, and ``tau_hat`` comes out short.  Verified on an AR(1) with
    ``tau = 24.5`` exactly (``src/statistics.py::AR1_TAU_INT``): at ``L = 4 tau`` the bootstrap
    recovers 84 % of the reported ``sigma``, at ``8 tau`` 91 %, at ``20 tau`` 96 %, converging only
    as ``L -> infinity``.

    What survives the bias is the *shape* of the distribution, because the shrinkage factor is
    nearly constant across replicates and so cancels out of the spread.  Only the spread is
    therefore used from this function; the location is reported beside the analytic value so the
    discrepancy is visible rather than silently trusted.  Its own second use -- the standardized
    ``t`` statistic in the M2 calibration -- is immune, because the normalizer is recomputed from
    the *same* resampled series and carries the same shrinkage as the numerator.
    """
    n = series.size
    block = max(2, int(math.ceil(block_mult * max(tau, 0.5))))
    n_blocks = max(1, n // block)
    usable = n_blocks * block
    rng = np.random.default_rng(seed)
    blocks = series[:usable].reshape(n_blocks, block)
    vals = np.empty(boot, dtype=float)
    for b in range(boot):
        idx = rng.integers(0, n_blocks, size=n_blocks)
        vals[b] = L1.est(blocks[idx].reshape(-1))["error"]
    return {"block_length": int(block), "n_blocks": int(n_blocks), "boot": int(boot),
            "sigma_mean": float(vals.mean()), "sigma_sd": float(vals.std(ddof=1)),
            "sigma_lo": float(np.percentile(vals, 2.5)),
            "sigma_hi": float(np.percentile(vals, 97.5)),
            "relative_sd": float(vals.std(ddof=1) / vals.mean()) if vals.mean() > 0 else None,
            "_what": ("the sampling distribution of the ESTIMATOR's own error for this series.  "
                      "Its SPREAD is used; its LOCATION is biased low by block truncation and is "
                      "reported only so that the bias stays visible (compare sigma_mean with the "
                      "observed sigma in the same record).")}


# ------------------------------------------------------------------------------------ main

def reproduce(quiet: bool = True) -> tuple:
    """Re-derive every frozen-M1 quantity and assert it against the P6-L1 artifact."""
    ref = json.load(open(L1_ANALYSIS, encoding="utf-8"))["cells"]
    per_chain, repro, diffs = {}, {}, []
    for cell in CELLS:
        chains, reason = L1.load_chains(cell)
        if reason is not None:
            raise SystemExit(f"STOP: {cell} did not load: {reason}")
        rows = {}
        for ch in chains:
            rows[f"chain{ch['index']}"] = chain_m1(ch)
        per_chain[cell] = rows
        failing = sorted(k for k, v in rows.items() if not v["frozen_m1_chain_pass"])
        r = ref[cell]["M1"]
        for k, row in rows.items():
            a = r["per_chain"][k]
            for mine, theirs, tol in ((row["occupation"]["z_hypot"], a["z"], 1e-9),
                                      (row["occupation"]["gap"], a["gap"], 1e-12),
                                      (row["occupation"]["sigma_hypot"], a["sigma_hypot"], 1e-12),
                                      (row["order"]["z_hypot"], a["mean_k_z"], 1e-9),
                                      (row["order"]["gap"], a["mean_k_gap"], 1e-12)):
                if not (abs(mine - theirs) <= tol * max(1.0, abs(theirs))):
                    diffs.append({"cell": cell, "chain": k, "mine": mine, "p6l1": theirs})
        repro[cell] = {
            "failing_chains": failing,
            "frozen_cell_pass": bool(r["pass"]),
            "reproduced_cell_pass": bool(not failing),
            "worst_abs_z_hypot": max(abs(v["occupation"]["z_hypot"]) for v in rows.values()),
            "worst_abs_z_hypot_p6l1": float(r["worst_abs_z"]),
            "worst_abs_mean_k_z_hypot": max(abs(v["order"]["z_hypot"]) for v in rows.values()),
            "worst_abs_mean_k_z_hypot_p6l1": float(r["worst_abs_mean_k_z"]),
        }
        if not quiet:
            print(f"  {cell:16s} frozen pass={r['pass']!s:5s} reproduced pass="
                  f"{not failing!s:5s} failing={failing}")
    ok = (not diffs
          and all(repro[c]["frozen_cell_pass"] == repro[c]["reproduced_cell_pass"] for c in CELLS)
          and tuple(sorted(c for c in CELLS if not repro[c]["reproduced_cell_pass"]))
          == tuple(sorted(M1_FAILING_CELLS_FROZEN)))
    return per_chain, repro, {"per_chain_value_differences": diffs,
                              "failing_cells_frozen": list(M1_FAILING_CELLS_FROZEN),
                              "failing_cells_reproduced":
                                  sorted(c for c in CELLS
                                         if not repro[c]["reproduced_cell_pass"]),
                              "exact_reproduction": bool(ok)}


def summarise(per_chain: dict) -> dict:
    """The two questions the reconstruction has to answer, pooled over all 72 chains.

    The sharpest test available here costs nothing and needs no oracle: **the chain-to-chain
    scatter of z is itself the calibration check.**  If a denominator is the right one, the z it
    produces has unit variance across independent chains; if it is too small by a factor rho, the z
    it produces has standard deviation rho.  That is a direct measurement of which denominator is
    correct, made on the same 72 chains, with no assumption about the sampler.
    """
    out = {}
    for key, sub in (("occupation", "occupation"), ("order", "order")):
        zh = np.array([v[sub]["z_hypot"] for rows in per_chain.values() for v in rows.values()])
        zp = np.array([v[sub]["z_paired"] for rows in per_chain.values() for v in rows.values()])
        rho = np.array([v[sub]["ratio_sigma_paired_over_hypot"] for rows in per_chain.values()
                        for v in rows.values()])
        n = zh.size
        out[key] = {
            "n_chains": int(n),
            "sd_z_hypot": float(zh.std(ddof=1)), "mean_z_hypot": float(zh.mean()),
            "se_of_sd_z_hypot": float(zh.std(ddof=1) / math.sqrt(2.0 * (n - 1))),
            "sd_z_paired": float(zp.std(ddof=1)), "mean_z_paired": float(zp.mean()),
            "se_of_sd_z_paired": float(zp.std(ddof=1) / math.sqrt(2.0 * (n - 1))),
            "max_abs_z_hypot": float(np.abs(zh).max()),
            "max_abs_z_paired": float(np.abs(zp).max()),
            "n_exceed_3_hypot": int((np.abs(zh) > 3.0).sum()),
            "n_exceed_3_paired": int((np.abs(zp) > 3.0).sum()),
            "sigma_ratio_min": float(rho.min()), "sigma_ratio_median": float(np.median(rho)),
            "sigma_ratio_max": float(rho.max()),
            "_reading": ("sd(z) = 1 is the signature of a correctly sized denominator.  sd(z_hypot) "
                         "> 1 means the denominator is too small and the 3-sigma cut fires more "
                         "often than its text intends; sd(z_paired) should come out at 1 if the "
                         "paired estimator is the right one.  Both are measured on the same 72 "
                         "chains, so the comparison needs no oracle and no extra sampling."),
        }
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--boot", type=int, default=200,
                    help="block-bootstrap replicates per chain for the finite-chain uncertainty")
    ap.add_argument("--boot-failing", type=int, default=1000,
                    help="replicates for chains that the frozen M1 rejects (resolution matters there)")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)

    print("P6-L2 task 2 -- reconstruct M1 on the frozen 72-chain dataset")
    per_chain, repro, repro_meta = reproduce(quiet=args.quiet)
    print(f"  exact reproduction of P6-L1's frozen M1: {repro_meta['exact_reproduction']}")
    if repro_meta["per_chain_value_differences"]:
        print(f"  !! {len(repro_meta['per_chain_value_differences'])} value differences")

    summary = summarise(per_chain)
    for k, v in summary.items():
        print(f"  {k:11s} sd(z_hypot)={v['sd_z_hypot']:.4f}  sd(z_paired)={v['sd_z_paired']:.4f}"
              f"   exceed 3: hypot {v['n_exceed_3_hypot']} paired {v['n_exceed_3_paired']}"
              f"   rho med {v['sigma_ratio_median']:.4f}")

    # --- per-cell view of the same two statistics
    per_cell = {}
    for cell, rows in per_chain.items():
        zh = np.array([v["occupation"]["z_hypot"] for v in rows.values()])
        zp = np.array([v["occupation"]["z_paired"] for v in rows.values()])
        kh = np.array([v["order"]["z_hypot"] for v in rows.values()])
        kp = np.array([v["order"]["z_paired"] for v in rows.values()])
        pool = {"n_up": float(np.mean([v["occupation"]["n_up"] for v in rows.values()])),
                "n_dn": float(np.mean([v["occupation"]["n_dn"] for v in rows.values()]))}
        per_cell[cell] = {
            "arm": cell.rsplit("_", 1)[1], "rung": int(cell.split("ntau")[1].split("_")[0]),
            "sd_z_occupation_hypot": float(zh.std(ddof=1)),
            "sd_z_occupation_paired": float(zp.std(ddof=1)),
            "sd_z_order_hypot": float(kh.std(ddof=1)),
            "sd_z_order_paired": float(kp.std(ddof=1)),
            "max_abs_z_occupation_hypot": float(np.abs(zh).max()),
            "max_abs_z_occupation_paired": float(np.abs(zp).max()),
            "mean_n_up": pool["n_up"], "mean_n_dn": pool["n_dn"],
            "worst_chain_occupation": max(rows, key=lambda k: abs(rows[k]["occupation"]["z_hypot"])),
        }

    # --- finite-chain uncertainty on the chains the frozen gate rejects, plus a control sample
    print(f"  finite-chain uncertainty: analytic (Wolff) primary, block bootstrap "
          f"(boot={args.boot_failing} failing / {args.boot} otherwise) as a spread cross-check")
    boot = {}
    for cell, rows in per_chain.items():
        boot[cell] = {}
        chains, _ = L1.load_chains(cell)
        for k, v in rows.items():
            failing = not v["frozen_m1_chain_pass"]
            b = args.boot_failing if failing else args.boot
            ch = chains[int(k.replace("chain", ""))]
            a = ch["arrays"]
            g = a["l_up"].astype(float) / BETA - a["l_dn"].astype(float) / BETA
            seed = 20261013 + 1000 * list(CELLS).index(cell) + int(k.replace("chain", ""))
            r = block_bootstrap_sigma(g, v["occupation"]["tau_int_gap"], b, seed)
            # The unbiased scale: the estimator's own closed-form relative uncertainty, applied to
            # the OBSERVED sigma.  Using the bootstrap's location would have centred the band ~25 %
            # too low (see block_bootstrap_sigma).
            gap = v["occupation"]["gap"]
            sobs = v["occupation"]["sigma_paired"]
            e_gap = L1.est(g)
            rel = analytic_relative_sd_of_sigma(e_gap)
            boot[cell][k] = dict(
                r, failing_chain=bool(failing),
                z_paired=v["occupation"]["z_paired"], z_hypot=v["occupation"]["z_hypot"],
                sigma_observed=sobs,
                bootstrap_location_bias_ratio=(r["sigma_mean"] / sobs if sobs > 0 else None),
                analytic_relative_sd_of_sigma=rel,
                bootstrap_relative_sd=r["relative_sd"],
                # The band on z from sigma being +-1 sd and +-2 sd off its own value, evaluated with
                # the UNBIASED scale.  If 3 sits outside the 1-sd band the failure is not a
                # finite-chain artefact; if it sits inside, it is not established either.
                z_band_1sd=[gap / (sobs * (1.0 + rel)), gap / (sobs * (1.0 - rel))],
                z_band_2sd=[gap / (sobs * (1.0 + 2 * rel)), gap / (sobs * (1.0 - 2 * rel))],
                exceeds_3_at_point_estimate=bool(abs(v["occupation"]["z_paired"]) > 3.0),
                exceeds_3_within_1sd=bool(min(abs(x) for x in
                                              [gap / (sobs * (1.0 + rel)),
                                               gap / (sobs * (1.0 - rel))]) > 3.0),
            )

    # --- cross-chain variability of the correction itself
    ratios = np.array([v["occupation"]["ratio_sigma_paired_over_hypot"]
                       for rows in per_chain.values() for v in rows.values()])
    rl = np.array([v["occupation"]["decomposition"]["r_long_run"]
                   for rows in per_chain.values() for v in rows.values()])
    rl0 = np.array([v["occupation"]["lag0_pearson_r"]
                    for rows in per_chain.values() for v in rows.values()])
    ident = np.array([v["occupation"]["identity_residual_var"]
                      for rows in per_chain.values() for v in rows.values()])
    cov_share = np.array([v["occupation"]["share_of_sigma_gap_sq_from_covariance"]
                          for rows in per_chain.values() for v in rows.values()])
    cross_chain = {
        "sigma_ratio_paired_over_hypot": {
            "min": float(ratios.min()), "median": float(np.median(ratios)),
            "max": float(ratios.max()), "sd": float(ratios.std(ddof=1)), "n": int(ratios.size)},
        "r_long_run": {"min": float(rl.min()), "median": float(np.median(rl)),
                       "max": float(rl.max()),
                       "n_outside_unit_interval": int(((rl < -1.0) | (rl > 1.0)).sum())},
        "lag0_pearson_r": {"min": float(rl0.min()), "median": float(np.median(rl0)),
                           "max": float(rl0.max())},
        "identity_residual_var_sigma_paired_sq_minus_decomposition": {
            "max_abs": float(np.abs(ident).max()),
            "_what": "the two independent routes must agree; this is their residual, in units of "
                     "the variance itself"},
        "share_of_sigma_gap_squared_from_the_omitted_covariance": {
            "min": float(cov_share.min()), "median": float(np.median(cov_share)),
            "max": float(cov_share.max())},
        "_reading": ("The decomposition is an identity, so 'anticorrelation' and 'the spin mode is "
                     "slower' are the same fact written twice: gamma_gap(s) = gamma_uu + gamma_dd - "
                     "2 gamma_ud is larger at every lag when gamma_ud < 0, which both raises "
                     "Var(gap) and lengthens the gap's integrated autocorrelation time.  "
                     "r_long_run is the properly normalised correlation and is bounded by +-1; the "
                     "lag-0 ratio P6-L1 reported is not, which is why it went below -1."),
    }

    payload = {
        "stage": "P6-L2", "task": "2 -- reconstruct M1 and its corrected denominator",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "new_sampling": False,
        "frozen_m1_definition": ("per chain and pooled: |n_up - n_dn| <= 3 sigma with "
                                 "sigma = hypot(sigma_up, sigma_dn), and likewise for the mean "
                                 "expansion order (docs/P6_K_production_criteria.md, M1)"),
        "inputs": {"p6l1_analysis": {"path": "results/p6l1_analysis.json",
                                     "sha256": sha256_file(L1_ANALYSIS)},
                   "analyzer": {"path": "tools/p6l1_analyze.py",
                                "sha256": sha256_file(os.path.join(_HERE, "p6l1_analyze.py"))}},
        "reproduction": repro_meta, "reproduction_by_cell": repro,
        "summary_over_72_chains": summary,
        "per_cell": per_cell,
        "cross_chain_variability": cross_chain,
        "finite_chain_uncertainty": boot,
        "per_chain": per_chain,
    }
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=1, sort_keys=False)
        fh.write("\n")
    print(f"  -> {os.path.relpath(OUT, _ROOT)}")
    return 0 if repro_meta["exact_reproduction"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
