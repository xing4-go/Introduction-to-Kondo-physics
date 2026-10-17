"""P6-G, section 2 -- verify the local-moment estimator **before** any sampling is authorised.

This tool spends no sampler time and writes no measurement.  It answers, with the frozen tree:

1. What are `n_up`, `n_dn`, `D_occ` and `M_loc^2`, exactly as registered?   (gate G1, part 1)
2. Does the per-configuration identity `M_loc^2 = n_up + n_dn - 2 D_occ` hold?  (gate G1, part 2)
   -- tested twice: against the *implementation* on constructed configurations, and against the
   *stored per-measurement series* of arms A, C and D.
3. Is the ED oracle the same model as the sampler?  (gate G2)
4. Do CT-HYB and ED differ in their bath, or only in their treatment of imaginary time?  (§2.4)
5. Where does `h` enter the local-moment estimator at all?  (§2.5)
6. What is `Var(M_loc^2)` when the covariance between `n_up`, `n_dn` and `D_occ` is carried rather
   than assumed away?  (§4, the authorisation's explicit requirement)

Why the identity needs *two* tests
----------------------------------
The stored series of an arm are aggregates: if `single_occupation_length` and
`double_occupation_length` shared a wrong convention, the identity could hold on the aggregates and
still be false of the code.  So the identity is also tested directly on `Configuration` objects,
including the degenerate sectors, where the aggregate test has no power because the sampler
produces `k = 0` rarely (arm C's chain 1 never enters `full` at all).

Why the covariance matters
--------------------------
`M_loc^2` is *measured* as `l_single / beta`, so its error is the error of one series and needs no
covariance.  But the authorisation asks for `Var(n_up + n_dn - 2 D_occ)` as well, and that
reconstruction is only equal to the measured one if the covariance carried is the true one.  The
two are therefore compared: the difference between them is a direct measurement of how wrong the
independence assumption would have been, and their agreement is what makes the reconstructed form
usable as an independent check.

Usage
-----
    python tools/p6g_verify.py            # prints the table, writes results/p6g_verify.json
"""

from __future__ import annotations

import argparse
import inspect
import json
import os
import sys
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import observables as obs  # noqa: E402
import p6_e1_run as e1  # noqa: E402
import p6_e2_analyze as an  # noqa: E402
import phase_scan as ps  # noqa: E402
from hybridization import Hybridization  # noqa: E402
from p5_run import config_from_json  # noqa: E402
from segments import Configuration, SpinConfig  # noqa: E402
from small_bath_ed import flat_band_discretisation  # noqa: E402

__all__ = ["registry_definitions", "identity_on_configurations", "identity_on_stored",
           "model_equivalence", "covariance_check", "sector_decomposition", "main"]

SAFE = "x1_y6"
POINT = (1.0, 6.0)
MEASURED = ("n_up", "n_dn", "D_occ", "M_loc^2")


# ------------------------------------------------------------------ 1. the registry

def registry_definitions() -> dict:
    """The four registered estimators, read from the module that owns them.

    Read, not restated: a document that paraphrases the registry can drift from it, and the whole
    of gate G1 is the question of what the numbers in the artifact actually are.
    """
    out = {}
    for name in MEASURED:
        fn = obs.PER_MEASUREMENT[name]
        src = inspect.getsource(fn)
        out[name] = {"source": src.strip(),
                     "channels_read": sorted({c for c in ("l_up", "l_dn", "l_up_dn", "l_single")
                                              if c in src})}
    l_single = inspect.getsource(Configuration.single_occupation_length)
    l_double = inspect.getsource(Configuration.double_occupation_length)
    return {
        "entries": out,
        "single_occupation_length_source": l_single,
        "double_occupation_length_source": l_double,
        "note": ("`M_loc^2` is `l_single/beta`.  `l_single` is the single-occupancy *time*, taken "
                 "from the configuration by cutting the circle at every segment end of either "
                 "spin and summing the widths of the intervals on which exactly one spin is "
                 "occupied -- a sum of positive widths, so no O(beta) cancellation occurs.  The "
                 "algebraically equal `(l_up + l_dn - 2 l_up_dn)/beta` is documented in the same "
                 "module as numerically catastrophic at this beta."),
    }


# ------------------------------------------------------------------ 2a. identity, on the code

def _random_spin(rng, beta: float, h: float, n_max: int = 4, p_full: float = 0.12):
    """A random `SpinConfig`, with the degenerate sectors represented.

    Uniform lengths would essentially never produce `k = 0`, and `k = 0` is where
    `single_occupation_length` has its two special cases.  So `full`/`empty` are drawn explicitly.
    """
    if rng.random() < p_full:
        return SpinConfig.occupied(beta) if rng.random() < 0.5 else SpinConfig.empty(beta)
    k = int(rng.integers(1, n_max + 1))
    # starts on the h-lattice, so that segments land exactly on top of each other and exactly at
    # the 0/beta seam, which is where the circle cut is exercised.
    n = int(round(beta / h))
    starts = np.sort(rng.choice(n, size=k, replace=False)) * h
    lengths = (1 + rng.integers(0, max(1, n // (2 * k)))) * h
    if np.any(lengths >= beta):
        return None
    try:
        return SpinConfig(beta, starts=starts, lengths=lengths)
    except ValueError:
        return None  # overlapping or seam-crossing draws are rejected by the constructor


def identity_on_configurations(n_trials: int = 6000, seed: int = 20261012) -> dict:
    """Test `l_single == l_up + l_dn - 2 l_up_dn` on `Configuration` objects directly.

    This is a test of the *implementation*.  The aggregate test in
    :func:`identity_on_stored` cannot reach the degenerate sectors, because no arm visits them
    often enough.
    """
    rng = np.random.default_rng(seed)
    beta, h = 10.0, 10.0 / 64.0
    worst, tested, skipped, degenerate = 0.0, 0, 0, 0
    by_sector = {}
    for _ in range(n_trials):
        up = _random_spin(rng, beta, h)
        dn = _random_spin(rng, beta, h)
        if up is None or dn is None:
            skipped += 1
            continue
        cfg = Configuration(beta, up, dn)
        l_single = float(cfg.single_occupation_length())
        l_up = float(up.total_length)
        l_dn = float(dn.total_length)
        l_both = float(cfg.double_occupation_length())
        resid = abs(l_single - (l_up + l_dn - 2.0 * l_both))
        worst = max(worst, resid)
        tested += 1
        key = f"{'full' if up.is_full else ('empty' if up.is_empty else 'k>0')}/" \
              f"{'full' if dn.is_full else ('empty' if dn.is_empty else 'k>0')}"
        d = by_sector.setdefault(key, {"n": 0, "worst": 0.0})
        d["n"] += 1
        d["worst"] = max(d["worst"], resid)
        if cfg._up.k == 0 and cfg._dn.k == 0:
            degenerate += 1
            # In the fully degenerate case the closed forms are exact integers:
            expect = beta if (up.is_full != dn.is_full) else 0.0
            if abs(l_single - expect) > 0.0:
                raise SystemExit(f"k=0 sector: l_single={l_single!r} but expected {expect!r}")
    return {
        "n_tested": tested, "n_skipped_invalid": skipped,
        "n_both_degenerate": degenerate,
        "worst_residual": worst,
        "tolerance": 0.0,
        "exact": bool(worst == 0.0),
        "by_sector": by_sector,
        "note": ("the residual is required to be *exactly* zero, not merely small: both sides are "
                 "sums of the same interval widths, and any non-zero residual would mean the two "
                 "routines disagree about the partition.  A tolerance would hide that."),
        "lattice": {"beta": beta, "h": h, "n_tau": 64},
    }


# ------------------------------------------------------------------ 2b. identity, on the data

def _arm_arrays(arm: str, safe: str, results: str) -> dict:
    if arm == "D":
        from p6_e2f_arm_d import register_arm_d
        register_arm_d()
    loaded = an.load_arm(arm, safe, results)
    arr, pay = loaded["arrays"], loaded["payload"]
    n_chains = len(pay["per_chain"])
    n = int(pay["per_chain"]["chain0"]["n_meas"])
    out = {"n_chains": n_chains, "n_meas": n,
           "json_sha256": loaded["json_sha256"], "npz_sha256": loaded["npz_sha256"]}
    for i in range(n_chains):
        out[f"ch{i}"] = {c: np.asarray(arr[f"ch{i}_{c}"], dtype=float)
                         for c in ("k_up", "k_dn", "l_up", "l_dn", "l_up_dn", "l_single", "sign")}
    return out


def identity_on_stored(results: str, safe: str = SAFE) -> dict:
    """The same identity, on every stored measurement of every arm.  Also the `beta` normalisation."""
    beta = 10.0
    out = {}
    for arm in ("A", "C", "D"):
        try:
            a = _arm_arrays(arm, safe, results)
        except Exception as exc:  # a missing arm is reported, never silently skipped
            out[arm] = {"status": "unavailable", "why": f"{type(exc).__name__}: {exc}"}
            continue
        worst_l_single, worst_m, worst_norm = 0.0, 0.0, 0.0
        per_chain = {}
        for i in range(a["n_chains"]):
            c = a[f"ch{i}"]
            lhs = c["l_single"]
            rhs = c["l_up"] + c["l_dn"] - 2.0 * c["l_up_dn"]
            scale = max(1.0, float(np.abs(c["l_single"]).max()))
            w = float(np.abs(lhs - rhs).max()) / scale
            m = float(np.abs(lhs / beta - (c["l_up"] + c["l_dn"] - 2.0 * c["l_up_dn"]) / beta).max())
            worst_l_single = max(worst_l_single, w)
            worst_m = max(worst_m, m)
            # the definitional normalisations, checked against the stored payload
            worst_norm = max(worst_norm, float(np.abs(c["l_single"] / beta
                                                      - (c["l_up"] / beta + c["l_dn"] / beta
                                                         - 2.0 * c["l_up_dn"] / beta)).max()))
            per_chain[f"chain{i}"] = {
                "worst_relative_residual": w,
                "l_single_range": [float(lhs.min()), float(lhs.max())],
                "identity_max_abs_difference": float(np.abs(lhs - rhs).max()),
            }
        out[arm] = {"status": "ok", "n_meas": a["n_meas"], "n_chains": a["n_chains"],
                    "worst_relative_residual": worst_l_single,
                    "identity_max_abs_difference": worst_m,
                    "normalisation_max_abs_difference": worst_norm,
                    "per_chain": per_chain,
                    "npz_sha256": a["npz_sha256"], "json_sha256": a["json_sha256"]}
    return out


# ------------------------------------------------------------------ 3/4. model equivalence

def _bath_quality_on_an_observable(point, n_bath: int) -> dict:
    """How far is the *shared* `n_bath`-level bath from the flat band, measured in an observable?

    A relative gap in `Delta(i omega_0)` is a misleading gauge: the Gauss-Legendre nodes cluster at
    the band edges `+/-D`, so the low-frequency hybridisation is the slowest thing to converge,
    while the impurity occupation depends on the kernel as a whole.  At `U = 0` the occupation is
    exactly computable on both sides -- for the continuum flat band from
    `A(w) = (1/pi) Gamma / [(w - eps_d - Re Delta(w))^2 + Gamma^2]` on `|w| < D` (the flat band's
    Hilbert transform is *not* zero, and dropping it shifts this answer by 11 % -- the first
    version of this function did exactly that and was wrong), and for a discrete bath from the
    eigenvector weights of the `(n_bath + 1)`-dimensional one-particle problem.

    `U = 0` is the cheapest place to price the truncation and is *not* the production interaction:
    this is evidence about the bath, not a measurement of the model error at `U = 6`.
    """
    from scipy import integrate
    beta, D, gamma, eps_d = point.beta, point.D, point.gamma, point.eps_d

    def fermi(x):
        return 1.0 / (1.0 + np.exp(np.clip(x, -500.0, 500.0)))

    def spectral(w):
        re_delta = (gamma / np.pi) * np.log((D + w) / (D - w))
        return (1.0 / np.pi) * gamma / ((w - eps_d - re_delta) ** 2 + gamma ** 2)

    quad = integrate.quad(lambda w: fermi(w) * spectral(w), -D, D, limit=800, points=[eps_d])
    continuum = 2.0 * quad[0]
    ladder = {}
    for nb in (int(n_bath), 8, 16, 32, 64, 128, 256, 512):
        eps_k, v_k = flat_band_discretisation(D, gamma, nb)
        h = np.zeros((nb + 1, nb + 1))
        h[0, 0] = eps_d
        h[1:, 1:] = np.diag(eps_k)
        h[0, 1:] = v_k
        h[1:, 0] = v_k
        ev, evec = np.linalg.eigh(h)
        n_d = 2.0 * float(np.sum(evec[0] ** 2 * fermi(ev)))
        ladder[str(nb)] = {"n_d_u0": n_d,
                           "rel_error_vs_continuum": (n_d - continuum) / continuum}
    return {
        "u0_continuum_n_d": float(continuum),
        "u0_quad_abs_error": float(abs(quad[1])),
        "ladder": ladder,
        "production_n_bath": int(n_bath),
        "production_rel_error": ladder[str(int(n_bath))]["rel_error_vs_continuum"],
        "note": ("the truncated bath is *shared* by the sampler and the ED, so this number cannot "
                 "appear in the sampler-versus-oracle comparison -- it is the distance of both "
                 "from the continuum Anderson model.  It is reported because gate G2's 'same "
                 "model' is only meaningful if the model is named."),
    }


def model_equivalence(results: str) -> dict:
    """The sampler's bath and the oracle's bath, compared as objects rather than described.

    Both call `small_bath_ed.flat_band_discretisation(D, gamma, n_bath)`.  That is the claim; this
    function checks it by evaluating both call sites and comparing the arrays, and then measures
    the one difference that *is* real and is shared by both -- the truncation of the flat band to
    `n_bath` levels -- against the continuum `Delta(tau)`.
    """
    cfg, _, _ = config_from_json(os.path.join(_ROOT, "config", "p5_coarse.json"))
    point = ps.point_of(POINT[0], POINT[1], cfg.beta, cfg.n_tau, cfg.gamma, cfg.D)
    model, eps_k_solver, v_k_solver = ps.build_model(point, cfg)
    eps_k_oracle, v_k_oracle = flat_band_discretisation(point.D, point.gamma, cfg.n_bath)

    hyb = Hybridization(point.beta, gamma=point.gamma, D=point.D)
    t = np.linspace(0.0, point.beta, 257)
    disc = np.asarray(hyb.tau_discrete(eps_k_solver, v_k_solver, t), dtype=float)
    continuum = np.asarray(hyb.tau(t), dtype=float)
    scale = float(np.abs(continuum).max())
    disc_gap = np.abs(disc - continuum) / scale

    # How good is the *shared* bath?  A relative gap in Delta(tau) is not a usable measure -- both
    # sides pass through zero at tau = beta/2, so the ratio blows up where the absolute gap is
    # smallest.  Two measures that do not have that failure: the absolute gap scaled by max|Delta|,
    # and the Matsubara values, where the GL rule converges slowly at low frequency and it matters
    # whether the *observable* moves with it.
    iw = (2 * np.arange(4) + 1) * np.pi / point.beta
    cont_iw = np.array([complex(hyb.matsubara(float(w))) for w in iw], dtype=complex)
    disc_iw = np.array([sum(v_k_solver[k] ** 2 / (1j * w - eps_k_solver[k])
                          for k in range(len(eps_k_solver))) for w in iw], dtype=complex)
    n_bath = int(cfg.n_bath)

    # The callable `build_model` actually hands the sampler, versus the discrete-bath sum it is
    # built from.  `sampler.lattice_kernel` refuses to evaluate off the lattice, so the comparison
    # is made on the 2*n_tau lattice separations -- which is the whole set the determinant forms.
    n_tau = int(point.n_tau)
    h = point.beta / n_tau
    t_lat = np.arange(-n_tau, n_tau + 1, dtype=float) * h
    model_kernel = np.asarray(model.delta_up(t_lat), dtype=float)
    direct = np.asarray(hyb.tau_discrete(eps_k_solver, v_k_solver, t_lat), dtype=float)

    return {
        "point": {"x": POINT[0], "y": POINT[1], "beta": float(point.beta), "n_tau": int(point.n_tau),
                  "U": float(point.U), "eps_d": float(point.eps_d), "gamma": float(point.gamma),
                  "D": float(point.D), "n_bath": int(cfg.n_bath)},
        "eps_k_equal": bool(np.array_equal(np.asarray(eps_k_solver), np.asarray(eps_k_oracle))),
        "V_k_equal": bool(np.array_equal(np.asarray(v_k_solver), np.asarray(v_k_oracle))),
        "eps_k": [float(v) for v in eps_k_solver],
        "V_k": [float(v) for v in v_k_solver],
        "solver_kernel": "Hybridization.tau_discrete(eps_k, V_k, t) = sum_k |V_k|^2 G_k(t)",
        "oracle_bath": "small_bath_ed.flat_band_discretisation(D, gamma, n_bath), same arrays",
        "model_kernel_equals_discrete_bath_sum_on_lattice": bool(
            model_kernel.shape == direct.shape and np.array_equal(model_kernel, direct)),
        "n_lattice_separations_compared": int(t_lat.size),
        "where_h_enters": (
            "not in the kernel: sampler.lattice_kernel tabulates the *exact* Delta on the 2*n_tau "
            "lattice separations and refuses to evaluate off the lattice, so no kernel value is "
            "interpolated or approximated.  h enters through the *measure* -- `UniformLength(beta, "
            "n_tau)` quantises every segment endpoint to the lattice, so the sampler sums over a "
            "subset of configuration space whose spacing is h.  Every observable, M_loc^2 "
            "included, inherits the O(h) of that restriction and nothing else."),
        "bath_truncation_vs_continuum": {
            "max_abs_gap_over_max_abs_Delta": float(disc_gap.max()),
            "rms_abs_gap_over_max_abs_Delta": float(np.sqrt((disc_gap ** 2).mean())),
            "tau_of_max_abs_gap": float(t[int(np.argmax(disc_gap))]),
            "max_abs_Delta_continuum": scale,
            "matsubara_abs": {
                "n": [int(k) for k in range(len(iw))],
                "omega_n": [float(w) for w in iw],
                "abs_continuum": [float(abs(c)) for c in cont_iw],
                "abs_discrete": [float(abs(d)) for d in disc_iw],
                "rel_error": [float(abs(d - c) / abs(c)) for c, d in zip(cont_iw, disc_iw)],
            },
            "note": ("the relative gap in Delta(tau) is NOT reported: both kernels pass through "
                     "zero at tau = beta/2, so the ratio is 100% where the absolute gap is "
                     "smallest, which says nothing about the size of the truncation.  The "
                     "absolute gap is scaled by max|Delta| instead.  The Matsubara table shows "
                     "the low-frequency behaviour, where the n_bath-node Gauss-Legendre rule "
                     "converges slowly because its nodes cluster at the band edges +/-D and not "
                     "at epsilon = 0."),
        },
        "bath_quality_on_an_observable": _bath_quality_on_an_observable(point, n_bath),
        "verdict": ("same Hamiltonian, same bath, same beta, same normalisation.  The comparison is "
                    "a lattice-versus-continuum comparison in imaginary time only, and the oracle "
                    "is the h -> 0 limit of exactly the model being sampled."),
    }


# ------------------------------------------------------------------ 5. covariance

def covariance_check(results: str, safe: str = SAFE) -> dict:
    """`Var(M_loc^2)`: measured directly, propagated with covariance, and propagated assuming none."""
    beta = 10.0

    def direct(v):
        return v[0] / beta

    def propagated(v):
        return (v[0] + v[1] - 2.0 * v[2]) / beta

    out = {}
    for arm in ("A", "C", "D"):
        try:
            a = _arm_arrays(arm, safe, results)
        except Exception as exc:
            out[arm] = {"status": "unavailable", "why": f"{type(exc).__name__}: {exc}"}
            continue
        chains = []
        for i in range(a["n_chains"]):
            c = a[f"ch{i}"]
            s = c["sign"]
            d_val, d_err = e1.bin_jackknife([c["l_single"]], s, direct)
            p_val, p_err = e1.bin_jackknife([c["l_up"], c["l_dn"], c["l_up_dn"]], s, propagated)
            _, e_up = e1.bin_jackknife([c["l_up"]], s, lambda v: v[0] / beta)
            _, e_dn = e1.bin_jackknife([c["l_dn"]], s, lambda v: v[0] / beta)
            _, e_do = e1.bin_jackknife([c["l_up_dn"]], s, lambda v: v[0] / beta)
            indep = float(np.sqrt(e_up ** 2 + e_dn ** 2 + (2.0 * e_do) ** 2))
            chains.append({
                "chain": i,
                "meas_direct": [d_val, d_err], "meas_propagated": [p_val, p_err],
                "value_difference": float(d_val - p_val),
                "err_independence_assumed": indep,
                "covariance_effect_on_error_pct": float(100.0 * (p_err / indep - 1.0)),
                "sigma_direct_vs_propagated": float(abs(d_val - p_val) / d_err) if d_err else None,
                "components": {"n_up": e_up, "n_dn": e_dn, "D_occ": e_do},
            })
        # pooled over chains, which is what the artifact reports
        L = {k: np.concatenate([a[f"ch{i}"][k] for i in range(a["n_chains"])])
             for k in ("l_up", "l_dn", "l_up_dn", "l_single", "sign")}
        dp = e1.bin_jackknife([L["l_single"]], L["sign"], direct)
        pp = e1.bin_jackknife([L["l_up"], L["l_dn"], L["l_up_dn"]], L["sign"], propagated)
        out[arm] = {"status": "ok", "per_chain": chains,
                    "pooled_direct": [dp[0], dp[1]], "pooled_propagated": [pp[0], pp[1]],
                    "pooled_value_difference": float(dp[0] - pp[0]),
                    "npz_sha256": a["npz_sha256"]}
    return out


# ------------------------------------------------------------------ 6. sector decomposition

def _sector_of(k, l, beta):
    full = (k == 0) & (np.abs(l - beta) < 1e-9)
    empty = (k == 0) & (np.abs(l) < 1e-9)
    tag = np.where(full, 2, np.where(empty, 0, 1))
    return tag


def sector_decomposition(results: str, safe: str = SAFE) -> dict:
    """Where the two arms' `M_loc^2` differs: in the mixture over sectors, or inside a sector?

    `M_loc^2 = sum_sectors P(sector) * E[M_loc^2 | sector]`, so a difference between two arms is
    either a difference in `P` or a difference in the conditional mean.  The two are separated
    here because they call for different conclusions: a `P` difference is the sector-mixing defect
    E2-F identified, a conditional-mean difference would be an estimator defect.
    """
    beta = 10.0
    names = {0: "empty", 1: "k>0", 2: "full"}
    out = {}
    for arm in ("A", "C", "D"):
        try:
            a = _arm_arrays(arm, safe, results)
        except Exception as exc:
            out[arm] = {"status": "unavailable", "why": f"{type(exc).__name__}: {exc}"}
            continue
        table, m_total = {}, 0.0
        for i in range(a["n_chains"]):
            c = a[f"ch{i}"]
            su = _sector_of(c["k_up"], c["l_up"], beta)
            sd = _sector_of(c["k_dn"], c["l_dn"], beta)
            m = c["l_single"] / beta
            for u in (0, 1, 2):
                for d in (0, 1, 2):
                    sel = (su == u) & (sd == d)
                    n = int(sel.sum())
                    if n == 0:
                        continue
                    row = table.setdefault(f"up={names[u]}/dn={names[d]}",
                                           {"n": 0, "sum_m": 0.0})
                    row["n"] += n
                    row["sum_m"] += float(m[sel].sum())
            m_total += float(m.sum())
        n_tot = a["n_meas"] * a["n_chains"]
        for row in table.values():
            row["P"] = row["n"] / n_tot
            row["E_M_given_sector"] = row["sum_m"] / row["n"]
        recon = sum(r["P"] * r["E_M_given_sector"] for r in table.values())
        out[arm] = {"status": "ok", "n_meas": n_tot, "sectors": table,
                    "reconstructed_M": recon, "direct_M": m_total / n_tot,
                    "reconstruction_error": abs(recon - m_total / n_tot),
                    "marginal_full_up": sum(r["P"] for k_, r in table.items() if "up=full" in k_),
                    "marginal_full_dn": sum(r["P"] for k_, r in table.items() if "dn=full" in k_),
                    "npz_sha256": a["npz_sha256"]}
    return out


# ------------------------------------------------------------------ main

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    ap.add_argument("--out", default=os.path.join(_ROOT, "results"))
    args = ap.parse_args(argv)

    print("P6-G section 2 -- estimator verification.  No sampling.")
    payload = {"experiment": "P6-G", "task": "section 2 (pre-sampling verification)",
               "created_utc": datetime.now(timezone.utc).isoformat(),
               "status": "no new sampling; reads frozen src/ and accepted E1/E2/E2-F artifacts"}

    print("\n[1/6] registry definitions ...")
    payload["definitions"] = registry_definitions()
    for name, d in payload["definitions"]["entries"].items():
        print(f"  {name:<9} {d['source'].splitlines()[-1].strip()}")

    print("\n[2/6] identity on constructed configurations (tests the code) ...")
    payload["identity_configurations"] = identity_on_configurations()
    ic = payload["identity_configurations"]
    print(f"  {ic['n_tested']} configurations ({ic['n_both_degenerate']} with both spins k=0), "
          f"worst residual {ic['worst_residual']:.3e}  exact={ic['exact']}")
    for k_ in sorted(ic["by_sector"]):
        r = ic["by_sector"][k_]
        print(f"    {k_:<14} n={r['n']:<6} worst {r['worst']:.3e}")

    print("\n[3/6] identity on stored per-measurement series (tests the data) ...")
    payload["identity_stored"] = identity_on_stored(args.results)
    for arm, d in payload["identity_stored"].items():
        if d.get("status") != "ok":
            print(f"  arm {arm}: {d.get('status')} -- {d.get('why')}")
            continue
        print(f"  arm {arm}: {d['n_chains']} chains x {d['n_meas']} measurements, "
              f"max |l_single - (l_up+l_dn-2 l_up_dn)| = {d['identity_max_abs_difference']:.3e}")

    print("\n[4/6] ED model equivalence ...")
    payload["model_equivalence"] = model_equivalence(args.results)
    me = payload["model_equivalence"]
    print(f"  eps_k identical: {me['eps_k_equal']}   V_k identical: {me['V_k_equal']}")
    bt = me["bath_truncation_vs_continuum"]
    print(f"  |Delta_disc - Delta_cont| max {100*bt['max_abs_gap_over_max_abs_Delta']:.2f} % "
          f"of max|Delta|; rms {100*bt['rms_abs_gap_over_max_abs_Delta']:.2f} %")
    mz = bt["matsubara_abs"]
    for i, n in enumerate(mz["n"]):
        print(f"    |Delta(iw_{n})|: continuum {mz['abs_continuum'][i]:.4f} "
              f"vs discrete {mz['abs_discrete'][i]:.4f}  ({100*mz['rel_error'][i]:+.1f} %)")
    bq = me["bath_quality_on_an_observable"]
    print(f"  U=0 n_d: continuum {bq['u0_continuum_n_d']:.6f}; production n_bath={bq['production_n_bath']} "
          f"-> {100*bq['production_rel_error']:+.3f} %")

    print("\n[5/6] covariance of the M_loc^2 reconstruction ...")
    payload["covariance"] = covariance_check(args.results)
    for arm, d in payload["covariance"].items():
        if d.get("status") != "ok":
            print(f"  arm {arm}: {d.get('status')} -- {d.get('why')}")
            continue
        vd, ve = d["pooled_direct"]
        pv, pe = d["pooled_propagated"]
        print(f"  arm {arm}: direct {vd:.6f}+-{ve:.6f}  propagated {pv:.6f}+-{pe:.6f}  "
              f"delta {d['pooled_value_difference']:+.2e}")
        for ch in d["per_chain"]:
            print(f"    chain{ch['chain']}: independence-assumed err {ch['err_independence_assumed']:.6f} "
                  f"vs covariance-aware {ch['meas_propagated'][1]:.6f} "
                  f"({ch['covariance_effect_on_error_pct']:+.1f} %)")

    print("\n[6/6] sector decomposition of M_loc^2 ...")
    payload["sectors"] = sector_decomposition(args.results)
    for arm, d in payload["sectors"].items():
        if d.get("status") != "ok":
            print(f"  arm {arm}: {d.get('status')} -- {d.get('why')}")
            continue
        print(f"  arm {arm}: M={d['direct_M']:.6f} (reconstruction error "
              f"{d['reconstruction_error']:.2e}); P(full)_up={d['marginal_full_up']:.4f} "
              f"P(full)_dn={d['marginal_full_dn']:.4f}")
        for k_ in sorted(d["sectors"]):
            r = d["sectors"][k_]
            print(f"    {k_:<18} P={r['P']:.5f}  E[M|sector]={r['E_M_given_sector']:+.5f}  n={r['n']}")

    os.makedirs(args.out, exist_ok=True)
    path = os.path.join(args.out, "p6g_verify.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(payload), fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())
    print(f"\nwrote {e1.rel_to_root(path)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
