# F8-E baseline checkpoint — manifest

**Date:** 2026-10-11
**Purpose:** recoverable baseline of the production files, taken immediately BEFORE any F8-B
modification, as required by §12 of the full autonomous research authorization (Git is
unavailable for this project: `Is a git repository: false`).

These files are byte-identical copies of the frozen F8 baseline. Nothing in `src/` has been
modified by F7, F8-A, F8-D or F8-E.

| file | SHA-256 | copied to |
|---|---|---|
| `src/local_weight.py` | `c4bbfc436e1e3a63ad3e3f5b6392fc2535a299f113947892162f780d7a1fdf99` | `checkpoints/F8E_baseline/local_weight.py` |
| `src/updates.py` | `3fb62fbf3f5dd7531bef4bc39a210483c5d857cb9a370e65a69462c51ecfb5e9` | `checkpoints/F8E_baseline/updates.py` |
| `src/determinant.py` | `89be4b0f3842495f60bb587e7aa8a4a21a676b419726cdebb9f5285d07dd3da5` | `checkpoints/F8E_baseline/determinant.py` |

Verification command (run from the project root):
```bash
certutil -hashfile src/local_weight.py SHA256 | sed -n 2p
certutil -hashfile src/updates.py     SHA256 | sed -n 2p
certutil -hashfile src/determinant.py SHA256 | sed -n 2p
```

## Restoring this baseline

```bash
cp checkpoints/F8E_baseline/local_weight.py src/local_weight.py
cp checkpoints/F8E_baseline/updates.py     src/updates.py
cp checkpoints/F8E_baseline/determinant.py src/determinant.py
```

## Planned F8-B modifications (recorded here before editing)

`src/local_weight.py` — the `WeightModel.log_rho` method only:
* **remove** the `lgamma(k_σ + 1)` terms (`src/local_weight.py:138–147`), which are the spurious
  `1/k_σ!` contribution identified in F8-D;
* **correct** the false comment at `src/local_weight.py:24–25` which claims one of the `(k+1)`
  factors inside `(k+1)²` "is the measure factor";
* **do not** introduce any `2k·ln h` term — the F8-A refinement was retracted in F8-D and
  `h^{2k}` is a lattice cell volume, not a weight.

`src/updates.py` — the M1 acceptance ratio only:
* **preserve** the legitimate `1/(k+1)` from the uniform removal proposal;
* **correct** the matching false comment at `src/updates.py:16–18`;
* every affected ratio re-derived from the *implemented* proposal densities, not from the
  comments.

`src/determinant.py` — no planned change; the F8-D finding that the labelling must be
**canonicalised (sorted) before forming `det[Δ(β_j − α_i)]`** is a convention already honoured in
the existing implementation and will be verified, not rewritten.

No file in `src/` may be deleted, and no failing regression test may be deleted or weakened.
