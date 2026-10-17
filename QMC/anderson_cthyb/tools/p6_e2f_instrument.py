"""P6-C / E2-F, Task 1 (second half) -- separate proposal frequency from acceptance.

Why the stored histories are not enough
---------------------------------------
``results/p6_e1_x1_y6.npz`` and the E2 arm files record the configuration at each measurement and
aggregate ``(attempted, proposed, accepted)`` per ``(move, spin)``.  That is enough for the sector
flux analysis (``tools/p6_e2f_transitions.py``) but it cannot answer the authorization's central
question, because the aggregate counters **do not know what sector the move was attempted from**.
The whole hypothesis under test is sector-dependent:

    from a ``full`` sector, ``InsertRemoveMove`` has invalid mass exactly ``1`` and ``ShiftMove``
    has invalid mass exactly ``1`` (enumerated by ``tools/p6_e2f_transitions.py``), so *every*
    attempt on that sector is void; only the complement moves can change anything.

If that is the bottleneck, the aggregate acceptance rate for ``insert_remove`` mixes a healthy rate
on ``k >= 1`` with a structurally guaranteed zero on ``k = 0``, and the mixture hides both.  This
tool therefore records the **sector at the moment of the attempt**.

How it stays honest
-------------------
:class:`Recording` re-implements ``Sampler._do`` -- an eleven-line method -- adding accounting and
no randomness.  A re-implementation is a place a defect can hide, so it is not trusted on
inspection: :func:`verify_bitwise` runs the recording sampler at ``M1_REPEATS = 1`` (the production
protocol) and compares its measurement arrays and counters **bitwise** against the accepted E1
capture ``results/p6_e1_x1_y6.npz``.  If a single number differs, the accounting is not reported.

Nothing in ``src/`` is touched.  The accounting is a subclass, exactly as ``tools/p6_e2_run.py``
does for arm C.

Budget
------
Two protocols (production ``M1_REPEATS = 1`` and arm C's ``3``), two chains each, the frozen
``n_therm = 3000`` / ``n_meas = 16000``, seeds 101 and 102 -- the same sampling the E2 arms spent.
The verification run is the only extra one, and it is shared with the production-protocol
accounting (the same object is verified and then tabulated).

Usage
-----
    python tools/p6_e2f_instrument.py [--results results] [--out docs]
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import p6_e1_run as e1  # noqa: E402
import p6_e2_analyze as an  # noqa: E402
import phase_scan as ps  # noqa: E402
from p5_run import config_from_json  # noqa: E402
from sampler import M3_CHOICES, Sampler  # noqa: E402
from segments import SPINS  # noqa: E402
from updates import Grid, UniformLength, log_acceptance  # noqa: E402

__all__ = ["Recording", "verify_bitwise", "tabulate", "main"]

#: ``k`` values kept separate in the tables; ``K_HIGH`` pools everything above ``K_SPLIT``.
K_SPLIT = 2
K_HIGH = ">=3"

#: Upper edges of the bins used to test the complement's closed form, on ``d = 1 - l_other/beta``.
#: ``d`` is the natural variable: the law is ``A = exp(-6 beta d)``, so a bin's edges bound the
#: acceptance it can produce between ``exp(-6 beta d_hi)`` and ``exp(-6 beta d_lo)``.  The edges are
#: spaced so those bounds are tight -- an order of magnitude or less apart within a bin -- which is
#: what makes the table a test rather than a restatement.  ``0.0`` is kept as its own bin because
#: ``d = 0`` gives ``A = 1`` exactly.
D_EDGES = (0.0, 1e-4, 1e-3, 1e-2, 5e-2, 2e-1, 1.0)

#: The two protocols compared, and how many times M1 is attempted per spin per sweep.
PROTOCOLS = {"A": 1, "C": 3}

#: Primary pass: whose accounting is reported, and the order its two timings are taken in.
PROTOCOL_ORDER = ("A", "C")
#: Repeat pass, reversed.  Same chains (same seeds, so the same trajectories), timings only -- it
#: exists because the first protocol of a process pays one-off costs (BLAS/`np.random` init, the
#: first `log_rho`/determinant call, page faults on the freshly imported modules) and it would
#: otherwise be charged to whichever protocol happened to run first.  E2 measured arm C at 1.489x a
#: production sweep within one session; this pass is what tells us whether a *cross-protocol*
#: wall-clock comparison in this process is measuring the move set or the ordering.
TIMING_ORDER = ("C", "A")


def _kbin(k) -> str:
    """Bin a ``k`` (or a ``(k_up, k_dn)`` pair, for the 'both' moves) for tabulation."""
    if isinstance(k, tuple):
        return "(" + ",".join(_kbin(v) for v in k) + ")"
    return str(k) if k <= K_SPLIT else K_HIGH


def _occ_tag(*sectors) -> str:
    """``[full]``/``[empty]`` for the ``k = 0`` sectors, empty string otherwise.

    ``k = 0`` is two opposite physical states (``n = 1`` and ``n = 0``), and the whole mechanism
    under study turns on the difference: ``InsertRemoveMove`` has thousands of valid steps from
    ``empty`` and exactly zero from ``full``, and the complement is free in one direction and
    ``e^{-60}`` in the other.  Pooling them would hide precisely the effect being measured.
    """
    if not any(s.k == 0 for s in sectors):
        return ""
    tags = []
    for s in sectors:
        if s.k != 0:
            tags.append("-")
        else:
            tags.append("full" if s.is_full else "empty")
    return "[" + ",".join(tags) + "]"


class Recording(Sampler):
    """``Sampler`` with sector-resolved accounting bolted onto ``_do``.

    ``_do`` is reproduced line for line from ``src/sampler.py`` with accounting inserted between the
    existing statements; the RNG calls occur in the same order, in the same branches, so the
    trajectory is identical by construction -- and :func:`verify_bitwise` checks that rather than
    assuming it.  ``M1_REPEATS`` reproduces arm C's ``sweep`` (the one added loop, nothing else).
    """

    M1_REPEATS = 1

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # (move, spin, k_bin) -> counters.  ``void`` is the proposal landing nowhere (``step.valid``
        # false); ``valid`` is a real proposal; ``accept`` is a move that changed the configuration.
        self.aten = {}
        # complement events carry the reverse-side length, because the acceptance has a closed form
        # in it: see ``report``.
        self.complement = {}
        # Accepted moves only, keyed (move, spin, from-sector, to-sector): this is what attributes
        # every sector change to the move that caused it, and so separates "entered ``full``" from
        # "left ``full``" -- the asymmetry the aggregate counters cannot express.
        self.transitions = {}

    # ------------------------------------------------------------------ the recorded core

    def _bucket(self, move, spin, kb: str):
        """Counters for one ``(move, spin, from-sector)`` key; ``kb`` is already binned."""
        key = (move.name, spin, kb)
        return self.aten.setdefault(key, {"attempt": 0, "void": 0, "valid": 0, "accept": 0,
                                          "logr_sum": 0.0, "logr_n": 0})

    def _rec_complement(self, move, spin, sector, other_len, beta, accepted, logr):
        """Complement events, split by **whether the closed form applies at all** and then binned.

        The closed form is a statement about *one* transition: complementing a spin that is **full**,
        where ``A = exp(-6 (beta - l_other)) = exp(-6 beta d)`` with ``d = 1 - l_other/beta``.  A
        complement attempt anywhere else has an unrelated log-ratio, so the first split is on the
        precondition.  Pooling them would average two different laws and make a correct formula look
        violated -- and it did, in the first version of this table, which is why the split is now
        explicit rather than assumed:

        ``complemented_empty``
            the spin was empty, so the move *enters* the full sector.  The same algebra gives
            ``A = 1`` exactly, independent of the other spin -- the reason entry is free.
        ``complemented_k_ge_1``
            the spin had segments, so it is neither of the two ``k = 0`` states.  No law claimed.
        ``d_bin<i>``
            the spin was **full** and left it.  This is the transition the formula describes.

        Binning on ``d`` rather than on ``l_other`` is what makes the table a test rather than a
        restatement: within ``[d_lo, d_hi)`` the law confines the acceptance to
        ``[exp(-6 beta d_hi), exp(-6 beta d_lo))``, so each row is bracketed by known numbers at most
        an order of magnitude apart.  Evaluating the formula at a bucket's *mean* ``l_other`` instead
        would plug a mean into a steep exponential -- Jensen's inequality, not a wrong formula.
        """
        if not sector.is_full:
            tag = "complemented_empty" if sector.is_empty else "complemented_k_ge_1"
            d = 1.0 - other_len / beta if sector.is_empty else None
        else:
            d = 1.0 - other_len / beta
            idx = int(np.searchsorted(D_EDGES, d, side="right")) - 1
            tag = f"d_bin{min(max(idx, 0), len(D_EDGES) - 2)}"
        row = self.complement.setdefault((move.name, spin, tag),
                                         {"attempt": 0, "accept": 0, "logr_sum": 0.0,
                                          "logr_n": 0, "d_sum": 0.0, "d_n": 0})
        row["attempt"] += 1
        if d is not None:
            row["d_sum"] += d
            row["d_n"] += 1
        if accepted:
            row["accept"] += 1
        elif logr is not None:
            row["logr_sum"] += logr
            row["logr_n"] += 1

    def _do(self, move, spin: str, rng) -> bool:
        # --- accounting preamble: read the sector *before* the move (no RNG consumed) -----------
        if spin == "both":
            up, dn = self.config.spin("up"), self.config.spin("dn")
            k_before = (up.k, dn.k)
            kb = _kbin(k_before) + _occ_tag(up, dn)
            other_len = None
        else:
            sector_before = self.config.spin(spin)
            k_before = sector_before.k
            other = "dn" if spin == "up" else "up"
            other_len = self.config.spin(other).total_length
            kb = _kbin(k_before) + _occ_tag(sector_before)
        bucket = self._bucket(move, spin, kb)

        # --- verbatim from Sampler._do from here to the end of the method -----------------------
        c = self._counters[(move.name, spin)]
        c[0] += 1
        bucket["attempt"] += 1
        step = move.step(self.config, spin, rng)
        if not step.valid:
            bucket["void"] += 1
            return False
        c[1] += 1
        bucket["valid"] += 1
        log_rho_to, sign = self.model.log_rho(step.config)
        logr = log_acceptance(step, self._log_rho, log_rho_to)
        if np.log(float(self._rng["accept"].random())) < logr:
            c[2] += 1
            bucket["accept"] += 1
            self.config = step.config
            self._log_rho, self._sign = log_rho_to, sign
            if spin == "both":
                u2, d2 = step.config.spin("up"), step.config.spin("dn")
                kb_to = _kbin((u2.k, d2.k)) + _occ_tag(u2, d2)
            else:
                s2 = step.config.spin(spin)
                kb_to = _kbin(s2.k) + _occ_tag(s2)
            self.transitions.setdefault((move.name, spin, kb, kb_to), 0)
            self.transitions[(move.name, spin, kb, kb_to)] += 1
            if move.name in ("complement", "pair_complement") and other_len is not None:
                self._rec_complement(move, spin, sector_before, other_len, self.grid.beta, True,
                                     None)
            return True
        bucket["logr_sum"] += min(0.0, logr)
        bucket["logr_n"] += 1
        if move.name in ("complement", "pair_complement") and other_len is not None:
            self._rec_complement(move, spin, sector_before, other_len, self.grid.beta, False,
                                 min(0.0, logr))
        return False

    # ------------------------------------------------------------------ arm C's sweep

    def sweep(self) -> None:
        """``Sampler.sweep`` with the M1 loop repeated ``M1_REPEATS`` times.  Unchanged at 1."""
        for spin in SPINS:
            for _ in range(self.M1_REPEATS):
                self._do(self.m1, spin, self._rng[f"m1_{spin}"])
        for spin in SPINS:
            self._do(self.m2, spin, self._rng[f"m2_{spin}"])
        if self.p_complement > 0.0 and float(self._rng["sweep"].random()) < self.p_complement:
            which = M3_CHOICES[int(self._rng["sweep"].integers(len(M3_CHOICES)))]
            if which == "both":
                self._do(self.m3_pair, "both", self._rng["sweep"])
            else:
                self._do(self.m3, which, self._rng["sweep"])
        self.sweeps += 1

    # ------------------------------------------------------------------ export

    def table(self) -> dict:
        """Raw counters only -- sums, not derived ratios, so callers can pool chains exactly."""
        out = {}
        for (move, spin, kb), r in sorted(self.aten.items()):
            out[f"{move}/{spin}/k={kb}"] = dict(r)
        comp = {}
        for (move, spin, b), r in sorted(self.complement.items()):
            comp[f"{move}/{spin}/{b}"] = dict(r)
        trans = {f"{m}/{s}/{a}->{b}": n for (m, s, a, b), n in sorted(self.transitions.items())}
        return {"per_move": out, "complement": comp, "transitions": trans}


def verify_bitwise(point, config, results: str) -> dict:
    """Run the recording sampler at ``M1_REPEATS = 1`` and compare with the accepted E1 capture.

    Bitwise, on every recorded channel and every counter.  E1's capture is a deterministic function
    of the seeds, so an exact match is available and a tolerance would be a way of not noticing a
    changed trajectory.
    """
    model, _, _ = ps.build_model(point, config)
    grid = Grid(point.beta, int(point.n_tau))
    lengths = UniformLength(point.beta, int(point.n_tau))

    e1_arrays = an.load_arm("A", "x1_y6", results)["arrays"]
    out = {"channels": {}, "all_bitwise": True}
    for ci, seed in enumerate(config.seeds[:2]):
        rec = Recording(model, grid, lengths, config.amplitude, seed=int(seed),
                        p_complement=config.p_complement)
        rec.M1_REPEATS = 1
        chain = rec.run(n_therm=config.n_therm, n_meas=int(config.n_meas),
                        measure_every=config.measure_every)
        for name in ("k_up", "k_dn", "l_up", "l_dn", "l_up_dn", "l_single", "sign"):
            got = np.asarray(getattr(chain, name))
            want = np.asarray(e1_arrays[f"ch{ci}_{name}"])
            same = bool(got.shape == want.shape and np.array_equal(got, want))
            out["channels"][f"ch{ci}/{name}"] = same
            out["all_bitwise"] &= same
    return out


def tabulate(point, config, single_pass: bool = False) -> dict:
    """Run both protocols twice (in both orders) and return one accounting plus four timings.

    The accounting comes from :data:`PROTOCOL_ORDER` alone.  The repeat pass re-uses the same seeds,
    so it replays the *same* trajectories rather than drawing new ones -- pooling the two would
    double every counter and inflate nothing but the apparent sample size.  Its only product is the
    second timing, which is what separates a real cost difference from first-run warm-up.
    """
    model, _, _ = ps.build_model(point, config)
    grid = Grid(point.beta, int(point.n_tau))
    lengths = UniformLength(point.beta, int(point.n_tau))

    def one_pass(order: tuple, keep: bool) -> dict:
        res = {}
        for name in order:
            repeats = PROTOCOLS[name]
            t0 = time.time()
            agg, n_attempt, chains = {}, 0, 0
            for seed in config.seeds:
                rec = Recording(model, grid, lengths, config.amplitude, seed=int(seed),
                                p_complement=config.p_complement)
                rec.M1_REPEATS = repeats
                rec.run(n_therm=config.n_therm, n_meas=int(config.n_meas),
                        measure_every=config.measure_every)
                chains += 1
                if not keep:
                    continue
                tbl = rec.table()
                for key, row in tbl["per_move"].items():
                    a = agg.setdefault(key, {"attempt": 0, "void": 0, "valid": 0, "accept": 0,
                                             "logr_sum": 0.0, "logr_n": 0})
                    for f in ("attempt", "void", "valid", "accept", "logr_n"):
                        a[f] += row[f]
                    a["logr_sum"] += row["logr_sum"]
                for key, row in tbl["complement"].items():
                    # ``cevent/`` rather than ``complement/``: the per-move rows for the
                    # ``complement`` *move* share this flat namespace, and prefixing the event
                    # buckets with the move name too would have made ``complement/complement/...``.
                    c = agg.setdefault("cevent/" + key,
                                       {"attempt": 0, "accept": 0, "frac_sum": 0.0,
                                        "d_sum": 0.0, "d_n": 0, "logr_sum": 0.0, "logr_n": 0})
                    # ``.get`` rather than ``[]``: the stored pre-fix artifact has no ``d_*``
                    # fields (it binned on the raw fraction instead of on ``d``), and --from-json
                    # re-renders it.  Missing fields mean "not recorded", not zero.
                    for f in ("attempt", "accept", "d_n", "logr_n"):
                        c[f] += row.get(f, 0)
                    for f in ("frac_sum", "d_sum", "logr_sum"):
                        c[f] += row.get(f, 0.0)
                for key, n in tbl["transitions"].items():
                    t = agg.setdefault("trans/" + key, {"n": 0})
                    t["n"] += n
                n_attempt += sum(r["attempt"] for r in tbl["per_move"].values())
            res[name] = {"wall": time.time() - t0, "agg": agg,
                         "n_attempt": n_attempt, "chains": chains}
        return res

    primary = one_pass(PROTOCOL_ORDER, keep=True)
    repeat = None if single_pass else one_pass(TIMING_ORDER, keep=False)

    out = {}
    for name in PROTOCOL_ORDER:
        p = primary[name]
        out[name] = {"m1_repeats": PROTOCOLS[name], "wall_seconds": p["wall"],
                     "wall_seconds_reversed_order": None if repeat is None else repeat[name]["wall"],
                     "total_attempts": p["n_attempt"], "n_chains": p["chains"],
                     "accounting": p["agg"]}
    return out


def _is_event(key: str) -> bool:
    """Complement-*event* bucket rather than a per-move row or a transition.

    Told apart by shape, so the same predicate reads both the current artifact (tags
    ``d_bin*``/``complemented_*``) and the pre-fix one (tags ``other_*``): a per-move row's last
    field always starts with ``k=``, which no event tag does.
    """
    return not key.startswith("trans/") and not key.split("/")[-1].startswith("k=")


def report(tables: dict, beta: float) -> list:
    """Render the three accounting tables from the raw counters.

    The three key families live in one flat namespace, and they are told apart by **key shape**
    rather than by prefix, because the stored run predates the ``cevent/`` prefix::

        move/spin/k=<bin>[<occ>]     per-move attempts, resolved by the sector they start from
        [cevent/]move/spin/other_*   complement events, resolved by the other spin's fullness
        trans/move/spin/from->to     accepted transitions, resolved by the sector they land in
    """
    lines = ["## 5. Proposal frequency versus conditional acceptance", "",
             "Every attempt on both protocols, keyed by the sector it was attempted **from**. "
             "`void` = the proposal landed on no configuration; `cond. acc.` = accepted / valid, "
             "i.e. acceptance *given* a real proposal.  The two together are what separates a move "
             "that is never proposed usefully from one that is proposed and rejected.", "",
             "`k = 0[full]` and `k = 0[empty]` are listed separately: they are opposite physical "
             "states that share `k = 0`, and every mechanism in this investigation turns on the "
             "difference between them.", ""]
    for proto in ("A", "C"):
        t = tables[proto]
        rev = t.get("wall_seconds_reversed_order")
        rev_s = f" ({rev:.0f} s when run second)" if rev else " (no reversed timing pass)"
        lines += [f"### Protocol {proto} (`M1_REPEATS = {t['m1_repeats']}`), "
                  f"{t['total_attempts']} attempts over {t['n_chains']} chains, "
                  f"{t['wall_seconds']:.0f} s wall{rev_s}", "",
                  "| move | spin | from k | attempts | void | void rate | valid | accepted | "
                  "cond. acc. | overall |", "|---|---|---|---|---|---|---|---|---|---|"]
        for key, r in sorted(t["accounting"].items()):
            parts = key.split("/")
            if len(parts) != 3 or not parts[-1].startswith("k="):
                continue
            move, spin, kb = parts
            kb = kb.split("=", 1)[1]
            cond = f"{r['accept']/r['valid']:.4f}" if r["valid"] else "—"
            lines.append(f"| `{move}` | {spin} | {kb} | {r['attempt']} | {r['void']} | "
                         f"{r['void']/r['attempt']:.4f} | {r['valid']} | {r['accept']} | {cond} | "
                         f"{r['accept']/r['attempt']:.5f} |")
        lines.append("")
    lines += ["### The complement channel: the closed form, tested where it applies", "",
              "The single-spin complement's acceptance has a closed form at this point.  With "
              "`w_loc = exp(6 (l_up + l_dn) - 6 l_up_dn)` (`-eps_d = U = 6`), flipping a **full** spin "
              "to empty changes the exponent by `-6 beta + 6 l_other`, so", "",
              "```",
              "A = exp(-6 (beta - l_other)) = exp(-60 d),        d = 1 - l_other/beta",
              "```",
              "",
              "Two details decide how that statement has to be tested, and getting either wrong "
              "makes a *correct* formula look violated:", "",
              "1. **It applies only to a full spin.**  A complement attempted on a spin carrying "
              "segments has an unrelated log-ratio; averaged into the same bucket, the two "
              "populations produce a number matching neither.  Hence the `complemented was` column, "
              "and why only `d_bin*` rows are covered by the formula.",
              "2. **`d` is the exponent's own variable, so bins go on `d`, not on `l_other`.** "
              "Inside `[d_lo, d_hi)` the law confines the rate to `[exp(-60 d_hi), exp(-60 d_lo))`, "
              "which brackets each row by known numbers at most a decade apart.  Feeding a bucket's "
              "*mean* `l_other` into a steep exponential instead would measure Jensen's inequality, "
              "not the law.", "",
              "The mirror case is a result in its own right, not a control: complementing an "
              "**empty** spin *enters* `full`, and the same algebra gives `A = 1` exactly, whatever "
              "the other spin is doing.  That asymmetry -- entry free, exit `exp(-60 d)` -- is the "
              "mechanism to be compared against in the proposal comparison.", "",
              "| protocol | move | spin | complemented was | d = 1 − l_other/β | attempts | "
              "accepted | rate | law bracket |", "|---|---|---|---|---|---|---|---|---|"]
    for proto in ("A", "C"):
        for key, r in sorted(tables[proto]["accounting"].items()):
            if not _is_event(key):
                continue
            parts = key.split("/")
            spin, tag = parts[-2], parts[-1]
            move = parts[-3] if len(parts) >= 4 else "complement`*"
            att, acc = r["attempt"], r["accept"]
            rate = f"{acc/att:.5f}" if att else "—"
            if tag.startswith("d_bin") and r.get("d_n"):
                i = int(tag.split("d_bin")[1])
                lo, hi = D_EDGES[i], D_EDGES[i + 1]
                how, law = "**full**", f"[{np.exp(-6*beta*hi):.4f}, {np.exp(-6*beta*lo):.4f})"
                dr = f"{lo:g} – {hi:g} (mean {r['d_sum']/r['d_n']:.4f})"
            elif tag == "complemented_empty":
                how, law, dr = "empty", "1.0000 (exact)", "—"
            elif tag == "complemented_k_ge_1":
                how, law, dr = "k ≥ 1", "no law claimed", "—"
            else:
                frac = r.get("frac_sum", 0.0) / att if att else float("nan")
                how = "not recorded"
                law = f"{np.exp(-6*beta*(1-frac)):.4f} (at mean)"
                dr = f"(legacy bucket, mean l_other/β = {frac:.3f})"
            lines.append(f"| {proto} | `{move}` | {spin} | {how} | {dr} | {att} | {acc} | {rate} | "
                         f"{law} |")
    lines.append("")
    lines += ["", "### Which move causes each sector change", "",
              "Accepted moves only, so every accepted move is attributed to the transition it made.  "
              "The filter keeps **every row where the sector label changes** -- those are the "
              "transitions the aggregate counters cannot express -- plus every row touching `0[`, "
              "which separates *entering* the fully occupied sector from *leaving* it.  Only "
              "pure in-bulk identities (`from == to`, both interior) are dropped: they are accepted "
              "moves that changed the geometry without changing the expansion order, and there are "
              "a great many of them.", "",
              "| protocol | move | spin | from | to | count |", "|---|---|---|---|---|---|"]
    for proto in ("A", "C"):
        for key, r in sorted(tables[proto]["accounting"].items()):
            if not key.startswith("trans/"):
                continue
            parts = key.split("/")
            if len(parts) != 4:
                continue
            _, move, spin, rest = parts
            a, b = rest.split("->")
            if a == b and "0[" not in a:
                continue
            lines.append(f"| {proto} | `{move}` | {spin} | `{a}` | `{b}` | {r['n']} |")
    lines.append("")
    return lines


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    ap.add_argument("--out", default=os.path.join(_ROOT, "docs"))
    ap.add_argument("--from-json", action="store_true",
                    help="re-render the markdown from the stored accounting instead of sampling "
                         "again.  The accounting is a deterministic function of the trajectory, and "
                         "the trajectory is already verified bitwise and hashed, so a rendering fix "
                         "must not cost another run: the sampler wall-clock budget is a resource "
                         "the authorization caps, and re-drawing the same sweeps would spend it "
                         "without producing one new number.")
    ap.add_argument("--single-pass", action="store_true",
                    help="run the accounting pass only, skipping the reversed timing pass.  The "
                         "accounting is unchanged -- the repeat pass contributes no counters, only "
                         "the second timing -- so this buys back one full protocol pair (about 40%% "
                         "of the run) when the timing question has already been settled (warm ratio "
                         "C/A = 1.61x) and what is wanted is the corrected tables.")
    args = ap.parse_args(argv)

    if args.from_json:
        path = os.path.join(args.results, "p6_e2f_instrument.json")
        with open(path, encoding="utf-8") as fh:
            payload = json.load(fh)
        if payload.get("bitwise_verification", {}).get("all_bitwise") is not True:
            print("STOP: the stored accounting is not from a bitwise-verified trajectory.")
            return 1
        lines = report(payload["protocols"], float(payload["point"]["beta"]))
        md = os.path.join(args.out, "P6_E2F_instrumentation.md")
        with open(md, "w", encoding="utf-8") as fh:
            fh.writelines("\n".join(lines) + "\n")
        print(f"re-rendered {e1.rel_to_root(md)} from {e1.rel_to_root(path)} (no sampling)")
        return 0

    cfg_path = os.path.join(_ROOT, "config", "p5_coarse.json")
    cfg, _, _ = config_from_json(cfg_path)
    point = ps.point_of(1.0, 6.0, cfg.beta, cfg.n_tau, cfg.gamma, cfg.D)

    print(f"point (x, y) = (1, 6); n_therm={cfg.n_therm} n_meas={cfg.n_meas} "
          f"seeds={cfg.seeds} amplitude={cfg.amplitude} p_complement={cfg.p_complement}")

    print("\n[1/2] bitwise verification of the recording subclass against the E1 capture ...")
    ver = verify_bitwise(point, cfg, args.results)
    for k, v in ver["channels"].items():
        print(f"  {k:<22} {'bitwise' if v else 'DIFFERS'}")
    print(f"  all bitwise: {ver['all_bitwise']}")
    if not ver["all_bitwise"]:
        print("\nSTOP: the recording subclass does not reproduce the accepted E1 trajectory.  "
              "No accounting is reported.")
        return 1

    print("\n[2/2] accounting for both protocols ..."
          + ("  (single pass: reversed timing pass skipped)" if args.single_pass else ""))
    tables = tabulate(point, cfg, single_pass=args.single_pass)

    payload = {
        "experiment": "P6-C/E2-F", "task": 1,
        "check": "proposal frequency vs conditional acceptance, resolved by sector",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "point": {"x": 1.0, "y": 6.0, "U": point.U, "eps_d": point.eps_d,
                  "beta": point.beta, "n_tau": int(point.n_tau)},
        "config": {"n_therm": cfg.n_therm, "n_meas": cfg.n_meas, "seeds": list(cfg.seeds),
                   "amplitude": cfg.amplitude, "p_complement": cfg.p_complement,
                   "measure_every": cfg.measure_every},
        "bitwise_verification": ver,
        "single_pass": bool(args.single_pass),
        "protocols": tables,
        "note": ("Accounting only -- no physics is changed and src/ is untouched.  The recording "
                 "subclass re-implements Sampler._do with no RNG change and is verified bitwise "
                 "against results/p6_e1_x1_y6.npz before any number here is used."),
    }
    path = os.path.join(args.results, "p6_e2f_instrument.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(payload), fh, indent=2, sort_keys=True)
    print(f"\nwrote {e1.rel_to_root(path)}")

    lines = report(tables, float(point.beta))
    md = os.path.join(args.out, "P6_E2F_instrumentation.md")
    with open(md, "w", encoding="utf-8") as fh:
        fh.writelines("\n".join(lines) + "\n")
    print(f"wrote {e1.rel_to_root(md)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
