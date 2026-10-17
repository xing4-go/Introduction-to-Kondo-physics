# F8-B checkpoint — post-edit state

**Date:** 2026-10-11
**Purpose:** recoverable copy of the production files *after* the F8-B correction, and the record
of the change. Git is unavailable for this project (`Is a git repository: false`), so per §12 of
the full autonomous research authorization a local checkpoint directory with a manifest is
maintained alongside `docs/AUTONOMOUS_PROGRESS.md`.

## The change

One substantive production edit: `WeightModel.log_rho` in `src/local_weight.py` no longer
subtracts `lgamma(k_sigma + 1)`. It is now a named alias for `log_weight`, so the target density
is `rho(C) = w(C)` exactly (candidate **B**). Everything else is documentation.

`log_acceptance` in `src/updates.py` was **not** changed: it was already a correct
Metropolis–Hastings ratio. The legitimate `log_q_reverse = log_branch - np.log(k + 1)` is
preserved and is now the only `(k+1)`. **No `2k ln h` term was introduced.**

`tools/p3_reference.py`'s `log_rho` convention was corrected (it encoded candidate C). Its
`ref_log_weight` and its bit-string geometry were not touched.

## Hashes

| file | SHA-256 (after F8-B) | pre-edit baseline |
|---|---|---|
| `src/local_weight.py` | `9c06bf1677f596ec7257dabc5c0de9d9b8bedc14baa81aef554a71a83fae9452` | `c4bbfc43…` |
| `src/updates.py` | `8551d2a1192d4320bbcae49c71e76d5dae157f301329543512af938f41e22e89` | `3fb62fbf…` |
| `src/sampler.py` | `ea517cb6588c0768a02aaba5cc8038ec30c6db5c60950e11c7053175e76f6e42` | — (not in F8-E baseline; docstrings only) |
| `tools/p3_reference.py` | `84ce17c8cd9d448311bccb29171169dc81f724344f03bdd2627daa77da6ed067` | — |
| `src/determinant.py` | `89be4b0f3842495f60bb587e7aa8a4a21a676b419726cdebb9f5285d07dd3da5` | unchanged |

Verification command (run from the project root):
```bash
certutil -hashfile src/local_weight.py SHA256 | sed -n 2p
certutil -hashfile src/updates.py     SHA256 | sed -n 2p
certutil -hashfile src/sampler.py     SHA256 | sed -n 2p
certutil -hashfile tools/p3_reference.py SHA256 | sed -n 2p
certutil -hashfile src/determinant.py SHA256 | sed -n 2p
```

## Restoring

**Post-F8-B state** (what `src/` holds now):
```bash
cp checkpoints/F8B_after/local_weight.py src/local_weight.py
cp checkpoints/F8B_after/updates.py     src/updates.py
cp checkpoints/F8B_after/sampler.py     src/sampler.py
cp checkpoints/F8B_after/determinant.py src/determinant.py
cp checkpoints/F8B_after/p3_reference.py tools/p3_reference.py
```

**Pre-F8-B state** (roll the stage back):
```bash
cp checkpoints/F8E_baseline/local_weight.py src/local_weight.py
cp checkpoints/F8E_baseline/updates.py     src/updates.py
cp checkpoints/F8E_baseline/determinant.py src/determinant.py
```
Note: rolling back `src/` alone leaves `tools/p3_reference.py` on the corrected (B) convention
and the two F8-B regressions failing — as they should, since the rollback would restore the
defect. Restore all three together.

## Evidence for the change

`docs/F8B_stage_report.md` (full report), `docs/F8B_run.log` (discriminator output),
`docs/F8B_pytest.log` (full suite: `326 passed, 1 skipped, 0 failed`, exit `0`),
`docs/F8B_pytest_p3.log` (post-final-edit re-run of the P3/expansion files).

No file in `src/` was deleted, and no failing regression test was deleted or weakened — the
previously failing `tests/test_expansion_measure.py::test_target_density_carries_no_residual_factorial`
now passes unmodified.
