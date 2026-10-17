# P7-A0 §6 — Provenance, schema and the minimum migration path

**Document 4 of 5.** Scope: how the finite-bath solver is preserved, what the *minimum* source change
is, and how finite-bath and continuous-bath results are kept from ever being pooled. Documents 1 and
2 established what does **not** need to change; this one is the itemised list of what does.

Nothing in this document has been implemented. No file under `src/` was modified during P7-A0.

---

## 1. The principle

> **Do not silently replace the existing physical model.**

The finite-bath discretisation and the continuous flat band are **different Hamiltonians**. They differ
in `Delta(tau)` by 12 % max / 7.4 % rms at `n_bath = 4`, `n_tau = 128` (P7-A §8.C), and that difference
is invisible to every internal gate because the sampler and the ED oracle share it. A migration that
quietly swapped the kernel would produce results that look like a continuation of the P5/P6 record and
are not.

So the migration is designed around three rules:

1. **Nothing is deleted.** The finite-bath solver stays reachable and versioned.
2. **Nothing is defaulted.** `build_model` must *raise* on an unrecognised model rather than fall back.
3. **Nothing is unlabelled.** Every result record carries a machine-readable model key, and the
   analysis tools refuse to pool records whose keys differ.

---

## 2. What is preserved, and how

| Artifact | Status after P7-A0 | Mechanism |
|---|---|---|
| `src/updates.py`, `src/segments.py`, `src/determinant.py`, `src/local_weight.py`, `src/sampler.py` | **unchanged**, shared by both models | the update layer is time-domain agnostic (document 2 §2); it must stay so |
| `src/hybridization.py` | **unchanged**, extended not replaced | `tau_discrete` (finite bath) and `tau` (continuous) already coexist; `TauCache` already exists |
| `src/phase_scan.py::build_model`, `run_point`, `ScanConfig` | **modified** (§3) | the only two construction sites plus the record schema |
| `tools/p6_e2f_updates.py` (M4) | **unchanged** | `SplitMergeMove.step` is already continuous |
| `results/` P5 and P6 artifacts | **frozen, not touched** | standing rule; the baseline checker cannot see them changed |
| `docs/P7_A_design.md`, `tools/p7a_*.py`, `checkpoints/P7_A_manifest/` | **preserved as the suspended finite-bath pilot** | superseded by P7-A0's authorization change, *not* deleted; they remain the accepted finite-bath design record |
| `AUTONOMOUS_PROGRESS.md` | **frozen, do not edit** | standing rule |

**The finite-bath production path remains executable after migration.** It becomes one branch of a
dispatch that is selected by an explicit field, not the default of an implicit one. A reader who wants
to reproduce a P5/P6 number constructs `bath_type="finite_discrete"` and gets the old behaviour
bit-for-bit, because §3's change is a *selection* between two already-existing constructions, not a
rewrite of either.

---

## 3. Minimum source changes

Document 2 §8 lists eight things that need no change. Here is everything that does. It is three
functions and one dataclass — the whole migration surface.

### 3.1 `src/phase_scan.py::build_model` (currently line 282)

This function is documented in its own docstring as *"the only place the Hamiltonian is assembled"*,
which is what makes the change small. Today:

```python
eps_k, v_k = flat_band_discretisation(point.D, point.gamma, config.n_bath)
hyb = Hybridization(point.beta, gamma=point.gamma, D=point.D)
kernel = lattice_kernel(lambda t: hyb.tau_discrete(eps_k, v_k, t), point.beta, int(point.n_tau))
params = Parameters(eps_d=point.eps_d, U=point.U, beta=point.beta, gamma=point.gamma, D=point.D)
return WeightModel(params, kernel, kernel), eps_k, v_k
```

The change is a dispatch on `config.bath_type`:

| `bath_type` | kernel passed to `WeightModel` | bath orbitals |
|---|---|---|
| `"finite_discrete"` | `lattice_kernel(lambda t: hyb.tau_discrete(eps_k, v_k, t), beta, n_tau)` — **exactly today's line** | `eps_k, v_k` from `flat_band_discretisation` |
| `"continuous_flat"` | `TauCache(hyb, n_tau=cache_nodes)` (or `hyb.tau`) | **none** — returns `None` |

**No `else` branch and no default.** An unknown `bath_type` raises. That is the "no silent
replacement" guarantee, enforced at the single assembly point rather than by convention.

`WeightModel` needs no change: it already accepts `delta_up`/`delta_dn` as callables and cannot tell
which kind it was given.

### 3.2 `src/phase_scan.py::run_point` (currently line 302)

Today:

```python
grid = Grid(point.beta, int(point.n_tau))
lengths = UniformLength(point.beta, int(point.n_tau))
```

| `time_domain` | grid | length proposal |
|---|---|---|
| `"lattice"` | `Grid(beta, n_tau)` | `UniformLength(beta, n_tau)` |
| `"continuous"` | `Grid(beta)` | `TruncatedExponential(beta, tau_prop)` |

`InsertRemoveMove`, `ShiftMove`, `ComplementMove`, `PairComplementMove` and `SplitMergeMove` all take
these two objects and are otherwise untouched. `tau_prop` is a tuning parameter (§4.1 of document 2:
it cancels from the stationary distribution) and is recorded for reproducibility, not for physics.

### 3.3 `ScanConfig` — the schema (§4)

Add the discriminator fields, derive the descriptive strings instead of hardcoding them, and guard
`h`. Today `as_dict` writes

```python
"n_tau": self.n_tau, "h": self.beta / self.n_tau,
...
"kernel": "lattice_kernel(Hybridization.tau_discrete(eps_k, V_k), beta, n_tau)",   # literal
"bath":   f"flat_band_discretisation(D=..., Gamma=..., N_b=...)",                  # literal
```

Both descriptive fields are **string literals that are true only of the finite-bath path**, and
`h = beta / n_tau` divides by a field that is meaningless in the continuum. A continuous run reusing
this `as_dict` would emit a record *claiming* a lattice kernel and a discretised bath. That is the
accidental-mixing hazard, and it is concrete: the record is wrong before anyone misreads it.

### 3.4 What is **not** changed

`src/determinant.py`, `src/local_weight.py`, `src/segments.py`, `src/sampler.py`,
`tools/p6_e2f_updates.py`, and the five `step()` methods are untouched. The kernel-specific
`_STREAMS`, `M3_CHOICES`, memoisation limits and measurement dataclass are untouched.

---

## 4. Configuration schema

### 4.1 The two axes, and why they are independent

`bath_type` and `time_domain` are **orthogonal**, and conflating them is the error the schema exists to
prevent. The four combinations are all coherent:

| `bath_type` | `time_domain` | meaning | status |
|---|---|---|---|
| `finite_discrete` | `lattice` | the accepted P5/P6 model | **the frozen baseline** |
| `finite_discrete` | `continuous` | finite bath, exact segment lengths | coherent; not proposed (the finite bath has only `N_b` poles, so `Delta(tau)` is a finite sum of exponentials and `determinant.py` already warns that rank deficiency is possible for a *finite* bath) |
| `continuous_flat` | `lattice` | continuous bath sampled on a grid | coherent; this is what a "small but nonzero `h`" control run is |
| `continuous_flat` | `continuous` | **the P7 target** | not implemented |

The third row is worth keeping deliberately: it is the **control** that separates "the bath changed"
from "the time domain changed". A `continuous_flat`/`lattice` run at `n_tau = 128` is the *same bath*
as the target on a grid, so it isolates the `h`-artefact — which is exactly the ≈4.5 % `M_loc^2` bias
P6-G measured at `n_tau = 64` and found removed at `n_tau = 128`. Without that control, a difference
between the baseline and the target could be attributed to either axis.

### 4.2 Proposed fields

```python
#: Bath models.  Adding a member is a new physical model and requires its own design + validation.
BATH_TYPES = ("finite_discrete", "continuous_flat")

#: Imaginary-time domains.  "continuous" means the update coordinates range over R, not h*Z.
TIME_DOMAINS = ("lattice", "continuous")

@dataclass(frozen=True)
class ModelSpec:
    bath_type: str          # in BATH_TYPES
    time_domain: str        # in TIME_DOMAINS
    beta: float
    gamma: float
    D: float
    U: float
    # --- finite_discrete only
    n_bath: int | None      # None for continuous_flat  (NOT silently 4)
    # --- lattice only
    n_tau: int | None       # None for continuous
    # --- continuous only
    tau_prop: float | None  # length-proposal scale; cancels from the stationary measure
    cache_nodes: int | None # TauCache n_tau; None => exact kernel

    def __post_init__(self):
        if self.bath_type not in BATH_TYPES:
            raise ValueError(...)          # no default, no fallback
        if self.time_domain not in TIME_DOMAINS:
            raise ValueError(...)
        # cross-field consistency: each axis owns its fields and may not borrow the other's
        if (self.bath_type == "finite_discrete") != (self.n_bath is not None):
            raise ValueError("n_bath is meaningful exactly for bath_type='finite_discrete'")
        if (self.time_domain == "lattice") != (self.n_tau is not None):
            raise ValueError("n_tau is meaningful exactly for time_domain='lattice'")
        if self.time_domain == "lattice" and self.tau_prop is not None:
            raise ValueError("tau_prop is meaningful exactly for time_domain='continuous'")

    def model_key(self) -> tuple:
        """The tuple embedded in every result record.  Two records with different keys are different
        physical models and must never be pooled."""
        return (self.bath_type, self.time_domain, self.beta, self.gamma, self.D, self.U,
                self.n_bath, self.n_tau)
```

The `__post_init__` cross-field rules are the load-bearing part: they make it **impossible** to
construct a spec that claims `continuous_flat` while carrying `n_bath = 4`, or `continuous` while
carrying an `h`. `n_bath = None` for a continuous bath is not cosmetic — it is the field that makes a
downstream `flat_band_discretisation(D, gamma, config.n_bath)` call fail loudly instead of quietly
discretising the very thing that was supposed to be continuous.

### 4.3 `as_dict` becomes derived, not literal

```
"n_tau": self.n_tau,              # None in the continuum, not a fake number
"h": (self.beta / self.n_tau) if self.n_tau else None,
"kernel": <derived from bath_type + cache_nodes>,
"bath":   <derived from bath_type + n_bath>,
"model_key": list(spec.model_key()),
"tau_prop": self.tau_prop,        # recorded for reproducibility; NOT a physics parameter
```

The descriptive strings must be **computed from the same fields the construction used**, so that a
record cannot describe a model it was not run with. This is the direct fix for the hazard in §3.3.

### 4.4 Results separation

1. **New directory.** Continuous-bath runs write to `results/p7a1_*` (or a successor name). They never
   write into a P5/P6 path.
2. **Key in every record.** `model_key` is written per-chain and per-cell, not once per file.
3. **Analysis refuses to pool.** Any aggregation (`p7a_registry`, `p6l1_analyze`, `p6m_validate`, and
   whatever supersedes them) must group by `model_key` first and raise on a mixed group. A pooled
   statistic across two `model_key`s is meaningless and must be an error, not a warning.
4. **The old artifacts are read-only.** The P5/P6 baselines and the P7-A pilot documents are hashed by
   their existing checkpoints and must not be rewritten. (Standing rule: the P5 baseline checker cannot
   see files added *after* the baseline, so any new stage document needs its own checkpoint — see §6.)

---

## 5. Dependency graph of the migration

```
   ModelSpec  (new; the only new type)
       |
       +--> build_model --------+--> WeightModel  (unchanged)
       |                        +--> Parameters   (unchanged)
       |                        +--> Hybridization (unchanged; .tau or .tau_discrete)
       |                        +--> TauCache      (exists, never yet called)
       |
       +--> run_point ----------+--> Grid               (exists, dual-mode)
       |                        +--> LengthProposal     (UniformLength | TruncatedExponential)
       |                        +--> InsertRemoveMove  (unchanged)
       |                        +--> ShiftMove         (unchanged)
       |                        +--> ComplementMove    (unchanged)
       |                        +--> PairComplementMove(unchanged)
       |                        +--> SplitMergeMove    (unchanged, in tools/)
       |
       +--> as_dict -----------> model_key ----------> analysis (must group by key)
```

Every leaf except `ModelSpec`, the two construction functions and `as_dict` **already exists**. The
migration adds no new update, no new determinant, no new weight and no new move.

---

## 6. Provenance and the checkpoint obligation

1. **This stage's own artifacts must be hashed.** Standing rule: the P5 baseline checker cannot see
   files added after the baseline, and the P6-era documents (including that checker) are themselves
   unprotected. The five `docs/P7_A0_*.md` files, `tools/p7a0_audit.py` and
   `results/p7a0_audit.json` must therefore be covered by a **new** checkpoint, in the same style as
   `tools/p7a_checkpoint.py` — a single cut, with all prior manifests re-verified as intact.
2. **The suspended P7-A pilot is preserved, not deleted.** Its design document, tools and manifest
   remain valid evidence about the *finite-bath* path, which is still a supported model.
3. **`AUTONOMOUS_PROGRESS.md` is frozen** and must not be edited to describe P7-A0.
4. **No result may be written before its model key.** The schema of §4.3 is a precondition of any
   P7-A1 run, not a follow-up: a run whose records cannot state their own model cannot be pooled or
   audited afterwards.

---

## 7. Risks specific to the migration

| # | Risk | Mitigation |
|---|---|---|
| M1 | **Accidental mixing** — a continuous run's record claims a lattice kernel | §3.3/§4.3: `as_dict` derives the description from the same fields used to construct; §4.4.3: analysis raises on mixed keys |
| M2 | `n_bath` silently defaulting to 4 in a continuous run | §4.2: `n_bath` is `None` for `continuous_flat` and `__post_init__` rejects the combination; a stray `flat_band_discretisation(D, gamma, None)` fails loudly |
| M3 | `lattice_kernel`/`memoize_kernel` retained in the continuous path | Both raise or snap rather than silently approximate; §3.2 removes them from the continuous branch entirely rather than relying on a runtime raise |
| M4 | `tau_prop` treated as a physics parameter | §4.2/§4.3: it is recorded but is documented as cancelling from the stationary measure (document 2 §4.1) |
| M5 | New `docs/` files unprotected by any checkpoint | §6.1; a P7-A0 checkpoint is a required deliverable of this stage |
| M6 | Divergence between the two branches in shared code (`segments`, `determinant`, `local_weight`) | §2: those files are shared and unchanged; the finite-bath regression reference is the detector |
| M7 | Fixing a *test* to accommodate the continuum | AGENTS.md: *"Do not modify a benchmark to match the implementation."* Where an instrument cannot exist in the continuum (D2, `transitions()`, `conjugation_identity`), document 3 replaces it with a **new** instrument and states the replacement; no accepted threshold is re-tuned |
| M8 | Cost underestimated because the exact kernel is assumed | Document 1 §3.4: use `TauCache` (0.10-0.25 us/eval, measured `1.0e-10` error), not `Hybridization.tau` (~20-50 us/eval); the RATIO is ~190x and is reproducible where the absolute figure is not |

**Migration verdict: the minimum safe path is one new dataclass, two construction sites and one record
schema — and it is small precisely because the architecture was built continuous-first.**
