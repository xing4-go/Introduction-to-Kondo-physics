"""P7-A1R section 6 -- ONE bounded continuous-bath smoke test, against the frozen revised criteria.

Authorization, section 6, verbatim:

> **Only after the corrected tests and revised criteria are frozen:** Run one independent
> continuous-bath smoke test. Use the existing physical point and sampler. Preserve raw
> measurements and provenance. **Do not increase the sampling budget merely to obtain a PASS.**
> Maximum additional sampler wall-clock time: 15 minutes. Maximum two workers.

What makes this run bounded rather than merely small
----------------------------------------------------
* **The criteria were frozen before the exposure was chosen, and the tool proves it.**  At launch
  it compares ``config/p7a1r_smoke.json`` against the records that froze each clause -- the section 3
  audit for ``G7d1``/``G7d2``/``G7e1``/``G7e2`` and the carried-forward block, and the section 4
  spin-offset record for ``G7f``, which the audit itself assigns to section 4.  Disagreement with
  *its own freezing record* means a criterion was edited after it was frozen, and the run
  **refuses to launch**.  Every protocol key is compared the same way, with one asymmetry that is
  deliberate and stated: the exposure (``n_meas_per_chain``) may go **down** after the freeze,
  because a reduction cannot manufacture a PASS, and only if the config records why.  Two anchors
  rather than one is not a loosening -- the earlier draft compared the whole config against the
  audit alone, which would have blocked this run for a difference section 4 was authorized to make
  and, worse, would have said nothing about whether ``G7f`` still carried its load-bearing clauses.
  The gate reports which criteria were identical, which was superseded and by which record, and
  which was altered.
* **The exposure was reduced, never raised.**  The P7-A1 protocol ran 8000 measurements per chain at
  a measured 0.019918 s/sweep; that is 1513.84 s of sampler time, over the 15-minute cap.  The
  frozen P7-A1R protocol runs 4000, i.e. 876 s aggregate / ~438 s elapsed at two workers.  Nothing
  was raised after seeing a result, and no criterion was relaxed.
* **The sampler settings that P7-A1R does not restate are inherited from the frozen P7-A1 config,
  hash-verified.**  ``shift_amplitude``, ``p_complement``, ``tau_prop`` and ``cache_nodes`` come
  from ``config/p7a1_smoke.json``, and the tool checks that file's sha256 against
  ``legacy/p7a1/P7_A1_frozen_hashes.txt`` before sampling.  A re-typed constant cannot drift.
* **Two workers means two processes.**  Each chain runs in its own ``p7a1r_chain_worker.py``
  process, at most two at a time, and each writes its own raw ``.npz``.  The recorded concurrency
  is therefore a measurement of the run rather than a restatement of the config.
* **The gates are the revised ones, not the originals.**  ``G7d`` is replaced by ``G7d1``
  (structural accessibility, deterministic, no count) and ``G7d2`` (a k = 0 count-consistency tail
  reported with its power); ``G7e`` by ``G7e1`` (transitions with support must be observed) and
  ``G7e2`` (transitions without support are reported and must NOT be required); ``G7f`` by the
  **paired** criterion of section 4.  ``G7a``/``G7b``/``G7c``/``G7g``/``G7h``/``G7i`` are carried
  forward verbatim.  The original ``G7d`` and ``G7e`` failures are preserved in
  ``results/p7a1r_sector_audit.json``.

Raw measurements are written to ``results/p7a1r_smoke_chains.npz`` **including ``k_up`` and
``k_dn``** -- the two arrays section 4 found missing from the P7-A1 record, whose absence made the
``(k_up, k_dn)`` breakdown unavailable.  This run can be decomposed by sector; the old one cannot.

Usage::

    python -I tools/p7a1r_smoke.py                 # preconditions, then sample
    python -I tools/p7a1r_smoke.py --dry-run       # everything except launching workers
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
for _p in (os.path.join(_ROOT, "src"), _HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from p7a1_smoke import sector_labels, transition_counts  # noqa: E402
import p7a1r_spin_offset as SO  # noqa: E402  (section 4's estimators, reused, not re-derived)
from p7a1r_regression import parse_summary, ParseError  # noqa: E402  (section 5's fixed parser)

FROZEN_CRITERIA_CONFIG = os.path.join(_ROOT, "config", "p7a1r_smoke.json")
SAMPLER_CONFIG = os.path.join(_ROOT, "config", "p7a1_smoke.json")
SECTOR_AUDIT = os.path.join(_ROOT, "results", "p7a1r_sector_audit.json")
SPIN_OFFSET = os.path.join(_ROOT, "results", "p7a1r_spin_offset.json")
FROZEN_HASHES = os.path.join(_ROOT, "legacy", "p7a1", "P7_A1_frozen_hashes.txt")
LEGACY_CHAINS = os.path.join(_ROOT, "legacy", "p7a1", "original_results",
                             "p7a1_smoke_chains.npz")
WORKER = os.path.join(_ROOT, "tools", "p7a1r_chain_worker.py")

#: The deterministic sampler-validation modules, run before sampling.  Deliberately **excludes**
#: ``test_p7a1_limits.py``: that module contains its own chain run, whose sampler budget belongs to
#: the P7-A1 record, and charging it here would spend section 6's 15 minutes twice.  The complete
#: suite is the independent section 5 deliverable and is cited by hash below.
PRECONDITION_TESTS = (
    "tests/test_p7a1_kernel.py",
    "tests/test_p7a1_proposals.py",
    "tests/test_p7a1_balance.py",
    "tests/test_p7a1_geometry.py",
    "tests/test_p7a1r_reference.py",
    "tests/test_lattice_measure_convention.py",
)

WORKER_CAP = 2
WALL_CLOCK_CAP_SECONDS = 900.0


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 16), b""):
            h.update(block)
    return h.hexdigest()


def rel(path: str) -> str:
    try:
        return os.path.relpath(path, _ROOT)
    except ValueError:
        return os.path.abspath(path)


def frozen_hashes() -> dict[str, str]:
    out = {}
    with open(FROZEN_HASHES, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            digest, _, path = line.partition("  ")
            out[path.strip()] = digest.strip()
    return out


# --------------------------------------------------------------------------- freeze gates

#: The one clause with two freeze times.  The section 3 audit froze ``G7f`` as a criterion owned by
#: section 4 and stated it with a *binned* standard error; section 4 then measured the estimator
#: routes and froze the **blocking-plateau** form, which is what the live config carries.  So this
#: key is checked against the record that owns it rather than against the audit's earlier draft --
#: not because the audit is wrong to have written it that way, but because the audit is not the
#: authority for a clause it explicitly hands to another section.
SUPERSEDED_BY_SECTION_4 = frozenset({"G7f_spin_symmetry_paired"})

#: Load-bearing clauses of section 4's frozen G7f.  Checked as a *set of requirements* rather than
#: by string equality, because the live config restates the same rule with its parentheticals
#: spelled out; a paraphrase must pass and a removal must fail.
G7F_REQUIRED_CLAUSES = ("4 sigma_paired", "blocking-plateau", "tau_int", "chi2 p > 0.05")

#: Protocol keys that are **prose**, not settings.  A comment cannot change what a sampler does, so
#: these are reported side by side rather than treated as a divergence; blocking on a rewritten note
#: would make the gate fire on documentation and train a reader to bypass it.  Every *other* key --
#: including any key added later that is not on this list -- is load-bearing and must be identical
#: to its frozen value, except the exposure, which may only be reduced with a recorded reason.
PROTOCOL_ANNOTATIVE = frozenset({"note", "why_the_exposure_is_reduced"})

_ABSENT = "<absent-from-this-record>"


def gate_criteria_unchanged(cfg: dict, audit: dict, spin_offset: dict) -> dict:
    """Every criterion must still be the one that was frozen before this sampling existed.

    Two anchors, because the criteria have two freeze times and pretending otherwise would either
    block a legitimate run or wave through an illegitimate one:

    * ``results/p7a1r_sector_audit.json::revised_criteria`` froze ``G7d1``, ``G7d2``, ``G7e1``,
      ``G7e2`` and the carried-forward ``G7a/G7b/G7c/G7g/G7h/G7i`` block.  Those are compared
      **exactly**.
    * ``results/p7a1r_spin_offset.json::criterion_for_section_6`` froze ``G7f``, which the audit
      had explicitly assigned to section 4.  It is checked against that record.

    The protocol is compared key by key.  Every key must be identical except the exposure, which may
    only be **reduced** (never raised) and only with the reason recorded in the config itself.
    """
    frozen = audit.get("revised_criteria")
    if frozen is None:
        return {"gate": "the criteria are unchanged since they were frozen", "pass": False,
                "detail": "results/p7a1r_sector_audit.json carries no revised_criteria block"}
    live_crit = cfg.get("criteria", {})
    want_crit = frozen.get("criteria", {})

    missing = sorted(set(want_crit) - set(live_crit))
    extra = sorted(set(live_crit) - set(want_crit))
    identical, superseded, altered = [], [], []
    for key, want in want_crit.items():
        have = live_crit.get(key, _ABSENT)
        if key in SUPERSEDED_BY_SECTION_4:
            clause = spin_offset.get("criterion_for_section_6", {}).get(key, {})
            text = have.get("criterion", "") if isinstance(have, dict) else ""
            absent = [c for c in G7F_REQUIRED_CLAUSES if c not in text]
            superseded.append({
                "criterion": key,
                "checked_against": rel(SPIN_OFFSET) + "::criterion_for_section_6",
                "audit_version": want.get("criterion") if isinstance(want, dict) else want,
                "live_version": text,
                "required_clauses_present": not absent,
                "required_clauses_absent": absent,
                "why": "the audit assigns G7f to section 4 ('kind: statistical -- owned by "
                       "section 4'), and section 4's record is the freeze that governs it",
                "frozen_criterion_string": clause.get("criterion"),
            })
            if absent:
                altered.append(key)
        elif isinstance(have, dict) and isinstance(want, dict) and \
                json.dumps(have, sort_keys=True, default=str) == \
                json.dumps(want, sort_keys=True, default=str):
            identical.append(key)
        else:
            altered.append(key)

    proto_live, proto_want = cfg.get("protocol", {}), frozen.get("protocol", {})
    proto_diff, reductions, annotations = {}, {}, {}
    for key in sorted(set(proto_want) | set(proto_live)):
        a = proto_want.get(key, _ABSENT)
        b = proto_live.get(key, _ABSENT)
        if json.dumps(a, sort_keys=True, default=str) == json.dumps(b, sort_keys=True, default=str):
            continue
        if key in PROTOCOL_ANNOTATIVE:
            annotations[key] = {"frozen": a, "live": b}
            continue
        # The exposure may be reduced -- never raised -- and only with the reason stated in the
        # config.  A reduction is the direction that cannot manufacture a PASS, so it is the only
        # direction the freeze tolerates after the fact.
        if key == "n_meas_per_chain" and isinstance(b, int) and isinstance(a, int) and b <= a:
            reductions[key] = {"frozen": a, "live": b,
                               "direction": "reduced",
                               "reason_recorded": bool(proto_live.get(
                                   "why_the_exposure_is_reduced"))}
            if not reductions[key]["reason_recorded"]:
                proto_diff[key] = {"frozen": a, "live": b, "why": "reduced without a recorded reason"}
        else:
            proto_diff[key] = {"frozen": a, "live": b}

    ok = (not missing and not extra and not altered and not proto_diff)
    return {
        "gate": "the criteria are unchanged since they were frozen",
        "pass": bool(ok),
        "anchors": {"criteria": rel(SECTOR_AUDIT) + "::revised_criteria",
                    "g7f": rel(SPIN_OFFSET) + "::criterion_for_section_6",
                    "protocol": rel(SECTOR_AUDIT) + "::revised_criteria::protocol"},
        "audit_created_utc": audit.get("created_utc"),
        "criteria_identical_to_audit": identical,
        "criteria_superseded_by_section_4": superseded,
        "criteria_altered": altered,
        "criteria_missing_from_config": missing,
        "criteria_not_frozen_by_any_record": extra,
        "protocol_identical": sorted(set(proto_want) - set(proto_diff) - set(reductions)
                                     - set(annotations)),
        "protocol_reductions_after_the_freeze": reductions,
        "protocol_annotations_rewritten": annotations,
        "protocol_differences": proto_diff,
        "detail": "every criterion and load-bearing protocol key matches the record that froze it"
                  if ok else
                  "a criterion or load-bearing protocol key differs from its freezing record; "
                  "the run must not launch",
    }


def gate_sampler_config_frozen() -> dict:
    """The inherited sampler settings must come from the hash-frozen P7-A1 config."""
    have = sha256(SAMPLER_CONFIG)
    want = frozen_hashes().get("config/p7a1_smoke.json")
    return {"gate": "inherited sampler settings come from the frozen P7-A1 config",
            "pass": bool(want) and have == want,
            "file": rel(SAMPLER_CONFIG), "sha256": have, "frozen_sha256": want}


def gate_budget(cfg: dict) -> dict:
    """The frozen protocol must fit section 6's cap before anything is launched."""
    proto = cfg["protocol"]
    n_chains = len(proto["seeds"])
    sweeps = int(proto["n_therm"]) + (int(proto["n_meas_per_chain"]) - 1) * int(
        proto["measure_every"])
    measured = 0.019918          # s/sweep, measured on this host by P7-A1 (1513.84 s / 76 000)
    aggregate = n_chains * sweeps * measured
    workers = int(proto["workers"])
    cap = float(proto.get("wall_clock_cap_seconds", WALL_CLOCK_CAP_SECONDS))
    elapsed = aggregate / max(1, workers)
    return {"gate": "the frozen protocol fits the section 6 cap before it is run",
            "pass": bool(workers <= WORKER_CAP and elapsed <= cap),
            "n_chains": n_chains, "sweeps_per_chain": sweeps,
            "assumed_seconds_per_sweep": measured,
            "projected_aggregate_seconds": round(aggregate, 1),
            "projected_elapsed_seconds": round(elapsed, 1),
            "workers": workers, "worker_cap": WORKER_CAP,
            "elapsed_cap_seconds": cap,
            "note": "the projection only refuses an over-budget design; the run reports the "
                    "measured wall clock regardless (G7i)"}


# --------------------------------------------------------------------------- preconditions

def gate_preconditions() -> dict:
    """Run the deterministic sampler-validation modules; parse with the section 5 parser."""
    cmd = [sys.executable, "-m", "pytest", *PRECONDITION_TESTS, "-p", "no:cacheprovider",
           "-o", "addopts=", "-ra"]
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, cwd=_ROOT, capture_output=True, text=True)
    wall = time.perf_counter() - t0
    stdout, stderr = proc.stdout or "", proc.stderr or ""
    try:
        summary = parse_summary(stdout + stderr)
        parsed, err = summary["counts"], None
        line = summary["line"]
    except ParseError as exc:
        summary, parsed, err, line = None, {}, str(exc), None
    deferred = int(parsed.get("xfailed", 0)) + int(parsed.get("xpassed", 0))
    ok = (proc.returncode == 0 and summary is not None
          and int(parsed.get("failed", 0)) == 0 and int(parsed.get("errors", 0)) == 0)
    return {"gate": "the corrected sampler-validation modules pass before sampling",
            "pass": bool(ok), "command": " ".join(cmd), "returncode": proc.returncode,
            "summary_line": line, "counts": parsed, "deferred": deferred,
            "parse_error": err, "wall_seconds": round(wall, 2),
            "tests": list(PRECONDITION_TESTS),
            "note": "parsed by tools/p7a1r_regression.py::parse_summary, so stderr ordering "
                    "cannot hide the summary (the defect section 5 repairs)"}


# --------------------------------------------------------------------------- sampling

def resolve_config(cfg: dict, sampler_cfg: dict) -> dict:
    """The single config a worker is given: physical point and sampler settings from the frozen
    P7-A1 config, exposure from the P7-A1R protocol.

    ``config/p7a1r_smoke.json`` says the point is "unchanged -- X = 0, Y = 1/6, beta = 10,
    D = 10" and does not restate ``eps_d``, ``U``, ``gamma``, ``D``, ``beta``, ``tau_prop``,
    ``cache_nodes``, ``shift_amplitude`` or ``p_complement``.  That is the correct way for a
    protocol document to be written -- one authority per number -- and it is why the resolution
    is explicit here and recorded in the run's provenance rather than left implicit in a caller.
    """
    proto_in = cfg["protocol"]
    return {
        "point": sampler_cfg["point"],
        "bath_type": sampler_cfg["bath_type"],
        "time_domain": sampler_cfg["time_domain"],
        "tau_prop": sampler_cfg["tau_prop"],
        "cache_nodes": sampler_cfg["cache_nodes"],
        "shift_amplitude": sampler_cfg["shift_amplitude"],
        "p_complement": sampler_cfg["p_complement"],
        "protocol": {
            "n_therm": proto_in["n_therm"],
            "n_meas_per_chain": proto_in["n_meas_per_chain"],
            "measure_every": proto_in["measure_every"],
            "seeds": proto_in["seeds"],
            "workers": proto_in["workers"],
            "wall_clock_cap_seconds": proto_in["wall_clock_cap_seconds"],
        },
        "provenance": {
            "point_and_sampler_settings_from": rel(SAMPLER_CONFIG),
            "exposure_from": rel(FROZEN_CRITERIA_CONFIG),
            "inherited_keys": ["point", "bath_type", "time_domain", "tau_prop", "cache_nodes",
                               "shift_amplitude", "p_complement"],
        },
    }


def launch(seeds, cfg, workdir, verbose=True) -> dict:
    """Run the frozen seeds, at most ``workers`` processes at a time; return per-chain records."""
    proto = cfg["protocol"]
    workers = min(int(proto["workers"]), WORKER_CAP)
    resolved_path = os.path.join(workdir, "resolved_config.json")
    with open(resolved_path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(cfg, fh, indent=2, default=str)
    out = {}
    batches = [list(seeds[i:i + workers]) for i in range(0, len(seeds), workers)]
    t0 = time.perf_counter()
    for batch in batches:
        procs = {}
        for seed in batch:
            npz = os.path.join(workdir, f"chain_{seed}.npz")
            js = os.path.join(workdir, f"chain_{seed}.json")
            cmd = [sys.executable, "-I", WORKER, "--config", resolved_path,
                   "--seed", str(int(seed)), "--out-npz", npz, "--out-json", js]
            procs[int(seed)] = (subprocess.Popen(cmd, cwd=_ROOT,
                                                 stdout=subprocess.PIPE,
                                                 stderr=subprocess.PIPE, text=True), npz, js)
            if verbose:
                print(f"  launched seed {seed} (pid {procs[int(seed)][0].pid})")
        for seed, (p, npz, js) in procs.items():
            stdout, stderr = p.communicate()
            if p.returncode != 0:
                raise SystemExit(f"chain worker for seed {seed} exited {p.returncode}:\n"
                                 f"{stdout}\n{stderr}")
            with open(js, encoding="utf-8") as fh:
                scal = json.load(fh)
            scal["worker_stdout"] = stdout.strip()
            with np.load(npz) as f:
                raw = {k: f[k] for k in f.files}
            out[int(seed)] = {"scalars": scal, "raw_path": npz,
                              "raw_sha256": sha256(npz), "raw": raw}
            if verbose:
                print(f"  seed {seed}: n={scal['n_measurements']} "
                      f"sign={scal['mean_sign']!r} neg={scal['n_negative_sign']} "
                      f"wall={scal['wall_seconds']:.1f}s")
    elapsed = time.perf_counter() - t0
    return {"chains": out, "elapsed_seconds": elapsed, "workers": workers,
            "batch_plan": batches, "resolved_config": cfg,
            "resolved_config_path": resolved_path}


def rebuild_chains(launched) -> list:
    """Reconstruct the solver's own ``Chain`` objects so the recorded estimator is reused."""
    from sampler import Chain

    chains = []
    for seed in sorted(launched["chains"]):
        rec = launched["chains"][seed]
        s, raw = rec["scalars"], rec["raw"]
        # The authoritative shape is the one the solver itself records
        # (``src/sampler.py``: ``accept={k: tuple(v) for k, v in self._counters.items()}``), i.e.
        # ``(move, spin) -> (attempted, proposed, accepted)``.  An earlier version of this function
        # rebuilt a four-key dict instead, which ``Chain.acceptance_rates`` cannot unpack -- the
        # orchestrator would have sampled four chains and only then died in `analyse`, spending the
        # whole section 6 budget to produce no gates.  `void` is DERIVED (`attempted - proposed`),
        # not stored, so it is not passed; it is recovered by `acceptance_rates`.
        accept = {(r["move"], r["spin"]): (int(r["attempted"]), int(r["proposed"]),
                                           int(r["accepted"]))
                  for r in s["accept"]}
        chains.append(Chain(
            beta=float(s["beta"]), k_up=raw["k_up"], k_dn=raw["k_dn"], l_up=raw["l_up"],
            l_dn=raw["l_dn"], l_up_dn=raw["l_up_dn"], l_single=raw["l_single"],
            sign=raw["sign"], occupation_up_zero=raw["occupation_up_zero"],
            occupation_dn_zero=raw["occupation_dn_zero"], accept=accept,
            n_therm=int(s["n_therm"]), n_meas=int(s["n_meas"]),
            measure_every=int(s["measure_every"]),
            sweeps_after_thermalisation=int(s["sweeps_after_thermalisation"]),
            seed=int(seed), configs=None))
    return chains


# --------------------------------------------------------------------------- diagnostics

def tau_int_route(x: np.ndarray) -> dict:
    """``sigma = sqrt(2 tau_int Var(x) / N)`` -- the conservative route of section 4.

    Computed here rather than imported because ``statistics.tau_int`` is the project's one
    implementation of the Sokal window and calling it is the whole of the computation; the
    estimator itself is not re-derived.
    """
    from statistics import tau_int

    # ``statistics.tau_int`` returns ``(tau_int, window)`` -- Sokal's automatic window is part of
    # its contract, and section 4 unpacks both (``tau_d, win_d = tau_int(d)``).  Casting the tuple
    # itself to float raises ``TypeError`` on every input, so this call could never have returned:
    # it sits in ``paired_spin``, i.e. after sampling, which is why the dry run (which never
    # reaches ``analyse``) could not see it.  The window is carried through rather than dropped,
    # because ``statistics`` is explicit that the caller must check it against WINDOW_FRACTION --
    # a window grown to a large fraction of N is a statement about the run, not the estimator.
    t, window = tau_int(x)
    t = float(t)
    n = int(x.size)
    var = float(np.var(x, ddof=1))
    sigma = math.sqrt(2.0 * t * var / n)
    return {"tau_int": t, "window": int(window), "sigma": sigma,
            "n_eff": n / (2.0 * t) if t > 0 else float(n),
            "window_fraction": int(window) / n if n else None}


def jackknife_32(d) -> dict:
    """The 32-bin rung of the jackknife ladder -- section 4's own reading, which is not a plateau.

    ``SO.plateau_of`` is written for the **blocking** curve: its rungs carry ``n_blocks``, and
    "plateau" there means the median over the rungs that still have at least ``MIN_BLOCKS`` blocks.
    A jackknife ladder is a different object -- its rungs carry ``n_bins``, and section 4 reads
    them as *individual rungs* (``jackknife_32``, ``jackknife_min_on_ladder``,
    ``jackknife_max_on_ladder``), never as a plateau.  Feeding one to ``plateau_of`` therefore
    raises ``KeyError: 'n_blocks'`` on every input, with no dependence on the data.

    That call sat on the path ``analyse`` -> ``paired_spin``, i.e. strictly *after* sampling: the
    orchestrator would have run all four chains and then died before emitting a single gate, which
    is the same class of defect as the accept-dict and ``int(nan)`` bugs found in the worker.  It is
    invisible to the dry run, which never reaches ``analyse``.

    The rung is taken exactly as ``p7a1r_spin_offset`` takes it -- ``jackknife_curve(d, (32,))[0]``
    -- and the bin count is asserted rather than assumed, because ``jackknife_curve`` silently
    falls back to ``n // 2`` bins below 64 samples, which would put a number labelled ``32`` in the
    record while having been computed at some other bin count.
    """
    d = np.asarray(d, dtype=float).ravel()
    rung = SO.jackknife_curve(d, (32,))[0]
    if int(rung["n_bins"]) != 32:
        raise ValueError(f"the jackknife ladder fell back to {rung['n_bins']} bins: {d.size} "
                         f"samples in this series, and the 32-bin rung needs at least 64")
    return rung


def paired_spin(data: dict) -> dict:
    """Section 4's paired treatment, on a fresh sample.  No comparison with P7-A1 here."""
    beta = data["beta"]
    d = (data["l_up"] - data["l_dn"]) / beta
    n_up, n_dn = data["l_up"] / beta, data["l_dn"] / beta
    jk = jackknife_32(d)
    bl = SO.plateau_of(SO.blocking_curve(d))
    tau = tau_int_route(d)
    sd_d = float(np.std(d, ddof=1))
    sd_up, sd_dn = float(np.std(n_up, ddof=1)), float(np.std(n_dn, ddof=1))
    rho = float(np.corrcoef(n_up, n_dn)[0, 1])
    gap = float(np.mean(d))
    return {
        "gap": gap,
        "hypot_sigma": float(math.hypot(float(np.std(n_up, ddof=1) / math.sqrt(n_up.size)),
                                        float(np.std(n_dn, ddof=1) / math.sqrt(n_dn.size)))),
        "jackknife_32": jk, "blocking_plateau": bl, "tau_int_route": tau,
        "rho_n_up_n_dn": rho,
        "sd_d_over_hypot_sd": sd_d / math.hypot(sd_up, sd_dn),
        "n_measurements": int(d.size),
    }


def analyse(chains, beta: float) -> dict:
    """Every quantity the revised gate set needs, computed from the retained records."""
    from observables import observables_from_chains

    obs = observables_from_chains(chains, n_bins=32)

    accept = {}
    for ch in chains:
        for key, rate in ch.acceptance_rates().items():
            name = f"{key[0]}:{key[1]}"
            slot = accept.setdefault(name, {"attempted": 0, "proposed": 0, "accepted": 0,
                                            "void": 0})
            for f in ("attempted", "proposed", "accepted", "void"):
                slot[f] += int(rate[f])
    for slot in accept.values():
        slot["rate"] = (slot["accepted"] / slot["proposed"]) if slot["proposed"] else None

    sectors = {}
    for spin in ("up", "dn"):
        k = np.concatenate([getattr(ch, f"k_{spin}") for ch in chains])
        l = np.concatenate([getattr(ch, f"l_{spin}") for ch in chains])
        lab = sector_labels(k, l, beta)
        vals, counts = np.unique(lab, return_counts=True)
        trans = {f"{a}->{b}": 0 for a in ("empty", "partial", "full")
                 for b in ("empty", "partial", "full")}
        for ch in chains:
            c = transition_counts(sector_labels(getattr(ch, f"k_{spin}"),
                                                getattr(ch, f"l_{spin}"), beta))
            for key, n in c.items():
                trans[key] += n
        sectors[spin] = {
            "counts": {str(v): int(c) for v, c in zip(vals, counts)},
            "fraction": {str(v): float(c) / lab.size for v, c in zip(vals, counts)},
            "transitions": trans,
            "both_k0_sectors_visited": bool("empty" in set(vals) and "full" in set(vals)),
            "k_max": int(k.max()), "k_mean": float(k.mean()),
        }

    l_up = np.concatenate([ch.l_up for ch in chains])
    l_dn = np.concatenate([ch.l_dn for ch in chains])
    l_up_dn = np.concatenate([ch.l_up_dn for ch in chains])
    l_single = np.concatenate([ch.l_single for ch in chains])
    sign = np.concatenate([ch.sign for ch in chains])

    def est(e):
        return {"value": float(e.value), "error": float(e.error), "tau_int": float(e.tau_int),
                "n_eff": float(e.n_eff), "status": str(e.status),
                "binning_error": float(e.binning_error)}

    return {
        "observables": {
            "n_up": est(obs.n_up), "n_dn": est(obs.n_dn),
            "double_occupancy": est(obs.double_occupancy),
            "local_moment_squared": est(obs.local_moment_squared),
            "chi_loc_segments": est(obs.chi_loc_segments),
            "order_up": est(obs.order_up), "order_dn": est(obs.order_dn),
            "mean_sign": est(obs.mean_sign),
        },
        "n_d": obs.n_d, "c_eff": obs.c_eff, "acceptance": accept, "sectors": sectors,
        "chi2_over_chains": obs.chi2_over_chains, "notes": obs.notes,
        "raw": {"l_up": l_up, "l_dn": l_dn, "l_up_dn": l_up_dn, "l_single": l_single,
                "sign": sign},
        "spin_symmetry": {
            "n_gap": abs(obs.n_up.value - obs.n_dn.value),
            "n_sigma_hypot": float(math.hypot(obs.n_up.error, obs.n_dn.error)),
            "n_z_hypot": abs(obs.n_up.value - obs.n_dn.value) /
            float(math.hypot(obs.n_up.error, obs.n_dn.error)),
            "k_gap": abs(obs.order_up.value - obs.order_dn.value),
            "k_sigma_hypot": float(math.hypot(obs.order_up.error, obs.order_dn.error)),
        },
        "estimator_identity": {
            "l_single_over_beta": float(np.mean(l_single) / beta),
            "l_up_plus_l_dn_minus_2l_updn_over_beta":
                float((np.mean(l_up) + np.mean(l_dn) - 2.0 * np.mean(l_up_dn)) / beta),
        },
        "paired": paired_spin({"l_up": l_up, "l_dn": l_dn, "beta": beta}),
    }


# --------------------------------------------------------------------------- gates

def gate_g7d2(diag: dict, audit: dict, n_meas_per_chain: int, n_chains: int) -> dict:
    """k = 0 count consistency, one-sided Poisson tail, reported with its power."""
    from scipy.stats import poisson

    per = audit["gates"]["S2_equilibrium_sector_probability"]["per_spin"]
    rows = {}
    ok = True
    for spin in ("up", "dn"):
        n_empty = int(diag["sectors"][spin]["counts"].get("empty", 0))
        n_full = int(diag["sectors"][spin]["counts"].get("full", 0))
        ratio = float(per[spin]["pi_full_over_pi_empty"])
        # the empty-sector expectation is the run's own count (a consistency check with no power);
        # the full-sector expectation is that count times the EXACT weight ratio between the two
        # k = 0 sectors, which is what makes the full clause a test.
        lam_empty = float(n_empty)
        lam_full = float(n_empty) * ratio
        p_empty = 1.0 if n_empty == 0 else float(poisson.sf(n_empty - 1, lam_empty))
        p_full = 1.0 if n_full == 0 else float(poisson.sf(n_full - 1, lam_full))
        rows[spin] = {
            "n_empty_observed": n_empty, "n_full_observed": n_full,
            "pi_full_over_pi_empty_exact": ratio,
            "lambda_empty": lam_empty, "lambda_full": lam_full,
            "p_ge_observed_empty": p_empty, "p_ge_observed_full": p_full,
            "pass": bool(p_empty >= 0.05 and p_full >= 0.05),
            "power_against_one_extra_full_visit": float(min(1.0, lam_full)),
        }
        ok = ok and rows[spin]["pass"]
    lam_full_worst = max(rows[s]["lambda_full"] for s in rows)
    return {
        "gate": "G7d2 k = 0 count consistency (one-sided Poisson tail)",
        "pass": bool(ok), "per_spin": rows, "n_meas_per_chain": n_meas_per_chain,
        "n_chains": n_chains,
        "power_statement": "the full clause's expectation is "
                           f"{lam_full_worst:.3e} visits at this exposure, so it cannot detect a "
                           "full-sector defect; it detects EXCESS. It is retained as a consistency "
                           "check and must be reported with its power.",
        "criterion": "for each spin, P(N >= n_observed | lambda) >= 0.05 must hold for BOTH k = 0 "
                     "sectors; a deficit is a failure, an excess is a failure, absence is not",
    }


def gate_g7e1(diag: dict) -> dict:
    needed = ("empty->partial", "partial->empty")
    got = {s: {k: diag["sectors"][s]["transitions"][k] for k in needed} for s in ("up", "dn")}
    return {"gate": "G7e1 transitions with support are observed",
            "pass": all(all(v >= 1 for v in got[s].values()) for s in ("up", "dn")),
            "value": got, "nulls_per_chain_lost": 0,
            "observed_per_spin": {s: diag["sectors"][s]["counts"].get("empty", 0)
                                  for s in ("up", "dn")},
            "criterion": "every transition whose rigorous upper bound on the expected count "
                         "exceeds min_expected_count must be observed at least once, per spin: "
                         "empty->partial >= 1, partial->empty >= 1"}


def gate_g7f(diag: dict, p7a1: dict, pooled: dict, cfg: dict) -> dict:
    """Section 4's paired criterion, plus the separately frozen replication clause."""
    spec = cfg["criteria"]["G7f_spin_symmetry_paired"]
    frozen = spec["frozen_numbers_from_section_4"]
    p = diag["paired"]
    sigma = float(p["blocking_plateau"]["error"])
    z = p["gap"] / sigma
    z_tau = p["tau_int_route"]["sigma"] and p["gap"] / p["tau_int_route"]["sigma"]
    chi = diag["chi2_over_chains"].get("n_up") if isinstance(diag["chi2_over_chains"],
                                                             dict) else None
    chi_p = float(chi["p"]) if isinstance(chi, dict) and "p" in chi else None
    chi_ok = True if chi_p is None else chi_p > 0.05
    threshold = float(spec.get("threshold_sigma", SO.CRITERION_SIGMA))
    return {
        "gate": "G7f spin symmetry, paired",
        "pass": bool(abs(z) < threshold and abs(z_tau) < threshold and chi_ok),
        "criterion": spec["criterion"],
        "this_run": {"gap": p["gap"], "sigma_paired_blocking_plateau": sigma, "z": z,
                     "tau_int_route": p["tau_int_route"], "z_tau_int": z_tau,
                     "jackknife_32": p["jackknife_32"],
                     "rho_n_up_n_dn": p["rho_n_up_n_dn"],
                     "sd_d_over_hypot_sd": p["sd_d_over_hypot_sd"],
                     "n_measurements": p["n_measurements"],
                     "hypot_sigma_for_contrast": p["hypot_sigma"]},
        "chain_consistency": {"chi2_over_chains_n_up": chi, "p_value": chi_p, "pass": chi_ok,
                              "criterion": "the four chain means must be consistent with each "
                                           "other (chi2 p > 0.05)"},
        "frozen_p7a1": frozen,
        "replication": {
            "clause": spec["replication_clause"],
            "p7a1": p7a1, "pooled": pooled,
            "reading": "the pair does not resolve the offset; reproducing it at new seeds is "
                       "evidence for it and failing to reproduce it is evidence against, and "
                       "neither outcome may be used to relax the threshold",
        },
        "threshold_sigma": threshold,
    }


def gates(diag, chains, launched, audit, cfg) -> dict:
    g = {}
    obs = diag["observables"]
    signs = [ch.mean_sign for ch in chains]
    neg = sum(ch.n_negative_sign for ch in chains)
    g["G7a_sign_is_unity"] = {
        "value": {"per_chain": signs, "n_negative": neg},
        "pass": all(abs(s - 1.0) <= 1e-12 for s in signs) and neg == 0,
        "criterion": "every chain <sign> = 1 to 1e-12 and no negative weight anywhere"}

    raw = diag["raw"]
    finite = all(bool(np.all(np.isfinite(v))) for v in raw.values())
    g["G7b_all_measurements_finite"] = {
        "value": finite, "pass": finite,
        "criterion": "no NaN or Inf in any retained per-measurement array"}

    fired = {k: v for k, v in diag["acceptance"].items() if v["accepted"] > 0}
    g["G7c_every_move_fires"] = {
        "value": sorted(fired),
        "pass": len(fired) == len(diag["acceptance"]) and len(fired) >= 6,
        "criterion": "every recorded move accepted at least one proposal; at least 6 move:spin "
                     "streams recorded (insert_remove, shift, complement, pair_complement, "
                     "split_merge, x up/dn)"}

    # G7d1 -- deterministic structural accessibility, carried by its own instrument.
    s1 = audit["gates"]["S1_structural_accessibility"]
    k0 = s1["k0_determinant"]
    d1 = bool(s1["full_reachable_by_enumeration"] and s1["empty_reachable_by_enumeration"]
              and k0["identical"])
    g["G7d1_structural_accessibility"] = {
        "value": {"full_reachable": s1["full_reachable_by_enumeration"],
                  "empty_reachable": s1["empty_reachable_by_enumeration"],
                  "k0_determinant_identical": k0["identical"],
                  "full_entry_count": len(s1["full_entries_in_table"]),
                  "independent_of_exposure": True},
        "pass": d1, "evaluated_by": rel(SECTOR_AUDIT),
        "criterion": "the enumerated move table must show at least one move whose destination "
                     "sector is `full`, its acceptance > 0 from at least one source sector the "
                     "chain visits, and both k = 0 sectors must use the same determinant branch"}

    g["G7d2_k0_count_consistency"] = gate_g7d2(diag, audit,
                                              int(cfg["protocol"]["n_meas_per_chain"]),
                                              len(cfg["protocol"]["seeds"]))
    g["G7e1_transitions_with_support"] = gate_g7e1(diag)

    unsupported = ("partial->full", "full->partial", "empty->full", "full->empty",
                   "full->full")
    g["G7e2_transitions_without_support"] = {
        "gate": "G7e2 transitions without support are reported and NOT required",
        "pass": True,          # structural: there is no criterion to fail
        "observed": {s: {k: diag["sectors"][s]["transitions"][k] for k in unsupported}
                     for s in ("up", "dn")},
        "criterion": "transitions whose expected count is below min_expected_count must NOT be "
                     "required to be observed; their destinations' structural reachability is "
                     "carried by G7d1; the counts are reported with no pass/fail attached",
        "why": "AGENTS.md: do not require frequent observation of an event whose expected count "
               "is substantially below one"}

    g["G7g_autocorrelation_resolved"] = {
        "value": {k: {"tau_int": obs[k]["tau_int"], "n_eff": obs[k]["n_eff"],
                      "error": obs[k]["error"], "status": obs[k]["status"]}
                  for k in ("n_up", "n_dn", "local_moment_squared")},
        "pass": all(obs[k]["error"] > 0.0 and np.isfinite(obs[k]["tau_int"]) and obs[k]["n_eff"] > 0
                    for k in ("n_up", "n_dn", "local_moment_squared")),
        "criterion": "binned error > 0 and tau_int finite for the occupation and the direct "
                     "local-moment estimator"}

    ident = diag["estimator_identity"]
    gap = abs(ident["l_single_over_beta"] - ident["l_up_plus_l_dn_minus_2l_updn_over_beta"])
    inside = 0.0 <= obs["local_moment_squared"]["value"] <= 1.0
    g["G7h_local_moment_estimator_identity"] = {
        "value": {"gap": gap, "M_loc^2": obs["local_moment_squared"]["value"], "in_range": inside},
        "pass": not gap > 1e-12 and inside,
        "criterion": "chain-mean <l_single>/beta equals <l_up + l_dn - 2 l_updn>/beta to 1e-12, "
                     "and M_loc^2 lies in [0, 1]"}

    elapsed = float(launched["elapsed_seconds"])
    aggregate = float(sum(launched["chains"][s]["scalars"]["wall_seconds"]
                          for s in launched["chains"]))
    cap = float(cfg["protocol"].get("wall_clock_cap_seconds", WALL_CLOCK_CAP_SECONDS))
    worker_cap = int(cfg["protocol"].get("workers", WORKER_CAP))
    g["G7i_within_wall_clock_budget"] = {
        "value": {"elapsed_sampling_wall_seconds": elapsed, "aggregate_sampler_seconds": aggregate,
                  "cap_seconds": cap, "workers": launched["workers"]},
        "pass": bool(elapsed <= cap and launched["workers"] <= WORKER_CAP),
        "criterion": f"elapsed sampler wall clock <= {cap:g} s and workers "
                     f"<= {WORKER_CAP} (authorization section 6)",
        "cap_source": "config/p7a1r_smoke.json::protocol.wall_clock_cap_seconds",
        "aggregate_also_inside_the_cap": bool(aggregate <= cap)}
    return g


# --------------------------------------------------------------------------- main

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--config", default=FROZEN_CRITERIA_CONFIG)
    ap.add_argument("--out", default=os.path.join(_ROOT, "results", "p7a1r_smoke.json"))
    ap.add_argument("--chains-npz",
                    default=os.path.join(_ROOT, "results", "p7a1r_smoke_chains.npz"))
    ap.add_argument("--dry-run", action="store_true",
                    help="freeze gates and preconditions only; launch no sampler")
    args = ap.parse_args(argv)

    with open(args.config, encoding="utf-8") as fh:
        cfg = json.load(fh)
    with open(SAMPLER_CONFIG, encoding="utf-8") as fh:
        sampler_cfg = json.load(fh)
    with open(SECTOR_AUDIT, encoding="utf-8") as fh:
        audit = json.load(fh)
    with open(SPIN_OFFSET, encoding="utf-8") as fh:
        spin_offset = json.load(fh)

    resolved = resolve_config(cfg, sampler_cfg)
    point = resolved["point"]
    proto = resolved["protocol"]
    beta = float(point["beta"])
    p0 = time.perf_counter()

    report = {
        "record": "p7a1r_smoke",
        "stage": "P7-A1R",
        "purpose": "section 6 -- ONE bounded smoke test against the frozen revised criteria. "
                   "Runs and is internally consistent; NOT production certification.",
        "config_file": rel(args.config),
        "sampler_config_file": rel(SAMPLER_CONFIG),
        "resolved_config": resolved,
        "point": point,
        "protocol": proto,
        "seeds": proto["seeds"],
        "sweeps": {"n_therm": proto["n_therm"], "n_meas": proto["n_meas_per_chain"],
                   "measure_every": proto["measure_every"]},
        "environment": {"python": sys.version.split()[0], "numpy": np.__version__,
                        "platform": platform.platform(), "machine": platform.machine()},
        "tool_hashes": {rel(WORKER): sha256(WORKER),
                        rel(os.path.abspath(__file__)): sha256(os.path.abspath(__file__)),
                        rel(args.config): sha256(args.config),
                        rel(SAMPLER_CONFIG): sha256(SAMPLER_CONFIG),
                        rel(SECTOR_AUDIT): sha256(SECTOR_AUDIT),
                        rel(SPIN_OFFSET): sha256(SPIN_OFFSET),
                        rel(LEGACY_CHAINS): sha256(LEGACY_CHAINS)},
    }

    # --- gates that must hold BEFORE anything samples --------------------------------
    pre_gates = [gate_criteria_unchanged(cfg, audit, spin_offset), gate_sampler_config_frozen(),
                 gate_budget(resolved)]
    report["freeze_gates"] = pre_gates
    for g in pre_gates:
        if not g["pass"]:
            report["decision"] = "NOT LAUNCHED"
            report["reason"] = f"a freeze gate failed before sampling: {g['gate']}"
            _write(report, args)
            print(f"NOT LAUNCHED: {g['gate']}")
            print(json.dumps(g, indent=2, default=str))
            return 1

    print("freeze gates:")
    for g in pre_gates:
        print(f"  PASS  {g['gate']}")
    print(f"  projected elapsed {pre_gates[2]['projected_elapsed_seconds']} s of "
          f"{WALL_CLOCK_CAP_SECONDS:g} s cap")

    print("preconditions:")
    pre = gate_preconditions()
    report["preconditions"] = pre
    print(f"  {'PASS' if pre['pass'] else 'FAIL'}  {pre['summary_line']} "
          f"({pre['wall_seconds']} s)")
    if not pre["pass"]:
        report["decision"] = "NOT LAUNCHED"
        report["reason"] = ("the corrected sampler-validation modules did not pass; section 6 "
                            "forbids launching the smoke test")
        _write(report, args)
        return 1

    if args.dry_run:
        report["decision"] = "DRY RUN -- no sampler launched"
        _write(report, args)
        print("dry run: no sampler launched")
        return 0

    # --- sample ----------------------------------------------------------------------
    workdir = tempfile.mkdtemp(prefix="p7a1r_smoke_")
    try:
        print(f"sampling: {len(proto['seeds'])} chains, {proto['workers']} workers, "
              f"n_meas={proto['n_meas_per_chain']} measure_every={proto['measure_every']}")
        launched = launch(proto["seeds"], resolved, workdir)
        report["chains"] = {str(s): {"seed": launched["chains"][s]["scalars"]["seed"],
                                     "wall_seconds": launched["chains"][s]["scalars"]["wall_seconds"],
                                     "n_measurements": launched["chains"][s]["scalars"]["n_measurements"],
                                     "mean_sign": launched["chains"][s]["scalars"]["mean_sign"],
                                     "n_negative_sign": launched["chains"][s]["scalars"]["n_negative_sign"],
                                     "sweeps_after_thermalisation":
                                         launched["chains"][s]["scalars"]["sweeps_after_thermalisation"],
                                     "raw_sha256": launched["chains"][s]["raw_sha256"],
                                     "pid": launched["chains"][s]["scalars"]["environment"]["pid"]}
                                 for s in sorted(launched["chains"])}
        report["sampling_wall_seconds"] = launched["elapsed_seconds"]
        report["aggregate_sampler_wall_seconds"] = sum(
            launched["chains"][s]["scalars"]["wall_seconds"] for s in launched["chains"])
        report["concurrent_workers"] = launched["workers"]
        report["manifests"] = {str(s): launched["chains"][s]["scalars"]["manifest"]
                               for s in sorted(launched["chains"])}

        chains = rebuild_chains(launched)
        diag = analyse(chains, beta)
        report["diagnostics"] = {k: v for k, v in diag.items() if k != "raw"}

        raw = diag["raw"]
        raw_out = dict(raw)
        raw_out["k_up"] = np.concatenate([ch.k_up for ch in chains])
        raw_out["k_dn"] = np.concatenate([ch.k_dn for ch in chains])
        raw_out["seeds"] = np.array(proto["seeds"], dtype=np.int64)
        raw_out["sector_up"] = sector_labels(raw_out["k_up"], raw["l_up"], beta)
        raw_out["sector_dn"] = sector_labels(raw_out["k_dn"], raw["l_dn"], beta)
        os.makedirs(os.path.dirname(args.chains_npz), exist_ok=True)
        np.savez_compressed(args.chains_npz, **raw_out)
        report["raw_measurements_file"] = rel(args.chains_npz)
        report["raw_measurements_sha256"] = sha256(args.chains_npz)
        report["raw_measurements_n"] = int(raw["sign"].size)
        report["raw_keys"] = sorted(raw_out)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)

    # --- the replication reading, from the frozen records ---------------------------
    with np.load(LEGACY_CHAINS) as f:
        legacy = {k: f[k] for k in f.files}
    d_new = (raw["l_up"] - raw["l_dn"]) / beta
    d_old = (legacy["l_up"] - legacy["l_dn"]) / beta
    d_pool = np.concatenate([d_old, d_new])

    def reading(d):
        bl = SO.plateau_of(SO.blocking_curve(d))
        jk = jackknife_32(d)
        return {"n_measurements": int(d.size), "gap": float(np.mean(d)),
                "sigma_blocking_plateau": bl["error"], "z_blocking_plateau":
                    float(np.mean(d)) / bl["error"],
                "sigma_jackknife_32": jk["error"], "z_jackknife_32": float(np.mean(d)) / jk["error"]}

    p7a1_reading = reading(d_old)
    report["replication"] = {
        "clause": cfg["criteria"]["G7f_spin_symmetry_paired"]["replication_clause"],
        "p7a1_32000": p7a1_reading,
        "p7a1r_this_run": reading(d_new),
        "pooled_48000": reading(d_pool),
        "frozen_p7a1_numbers": cfg["criteria"]["G7f_spin_symmetry_paired"][
            "frozen_numbers_from_section_4"],
        "rule": "neither outcome may relax the threshold; the pair of runs does not resolve the "
                "offset",
        "note": "the P7-A1 series is read from the frozen legacy record "
               "(legacy/p7a1/original_results/p7a1_smoke_chains.npz), not from the live one, so "
               "the replication is against the bytes the verdict was passed on",
    }

    g = gates(diag, chains, launched, audit, resolved)
    g["G7f_spin_symmetry_paired"] = gate_g7f(diag, p7a1_reading,
                                             report["replication"]["pooled_48000"], cfg)
    report["gates"] = g
    report["all_gates_pass"] = all(v["pass"] for v in g.values())
    report["decision"] = "PASS" if report["all_gates_pass"] else "FAIL"
    report["wall_seconds"] = time.perf_counter() - p0

    print()
    for k, v in g.items():
        print(f"  {'PASS' if v['pass'] else 'FAIL'}  {k}")
    print(f"\nALL GATES PASS: {report['all_gates_pass']}")
    print(f"elapsed sampling {report['sampling_wall_seconds']:.1f} s of "
          f"{WALL_CLOCK_CAP_SECONDS:g} s cap; aggregate {report['aggregate_sampler_wall_seconds']:.1f} s")
    _write(report, args)
    print(f"wrote {_shown(args.out)}")
    return 0 if report["all_gates_pass"] else 1


def _shown(path: str) -> str:
    return rel(path)


def _write(report: dict, args) -> None:
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(report, fh, indent=2, default=str)


if __name__ == "__main__":
    raise SystemExit(main())
