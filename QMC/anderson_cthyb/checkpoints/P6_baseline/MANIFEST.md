# P6-A — frozen P5 baseline

Created 2026-10-12, before any P6 work. This is the P6 analogue of a branch point.

## Why a checkpoint and not a git branch

P6 constraint 2 asks for a separate P6 branch. **Git is unavailable in this repository**
(`git rev-parse --is-inside-work-tree` → *fatal: not a git repository*), so the standing
authorization's fallback applies: *"If Git is unavailable, maintain a local checkpoint directory
containing the original modified files and a manifest."* That is what this directory is.

The P6 "branch" therefore consists of:

* **Frozen in place, never rewritten:** every file listed in `p5_baseline_sha256.txt`.
* **New files only:** `tools/p6_*.py`, `docs/P6_*.md`, `docs/P6_*.csv`, `results/p6_*`,
  `checkpoints/P6_baseline/`. No new file is added to `src/` or `tests/`, and
  `tools/p6_baseline_check.py` treats such an addition as a constraint-1 failure.

## The "commit": hashes, not a revision

There is no revision to name, so the commit is the hash set.

* `p5_baseline_sha256.txt` — **133 files**: all of `src/` (15), `tools/` (6), `tests/` (20),
  `config/` (2), `results/` (4), `logs/` (2) and the `docs/` text, logs and scripts (84).
* `frozen/` — byte copies of the five data/config artifacts P6 must not disturb, kept so that a
  later P6 accident is recoverable rather than merely detectable:

  | file | copies the live | sha256 |
  |---|---|---|
  | `results/p5_coarse.jsonl` | 25-point merged scan | `01f747ae4f665c52…` |
  | `results/p5_coarse_shard0.jsonl` | shard 0, 13 points | `abbb9357eaac8585…` |
  | `results/p5_coarse_shard1.jsonl` | shard 1, 12 points | `12eb26ea11e7ba5b…` |
  | `results/p5_hf.json` | HF benchmark, 25 records | `9e61d20394b55722…` |
  | `config/p5_coarse.json` | the resolved scan config | `5f97423e46f49581…` |

## Accepted gate evidence

P5 was accepted on its **second** gate run, over the delivered tree:

```
$ python -m pytest tests/
369 passed, 3 skipped in 2102.53s (0:35:02)
PYTEST_EXIT=0
```

372 collected, 0 failed, 0 errors (`docs/P5_pytest_final.log`). The first gate run failed on
`tests/test_p4_hartree_fock.py::test_the_ct_hyb_solver_does_not_import_hartree_fock`; the defect,
the repair and the re-run are `docs/P5_stage_report.md` §8. Recorded here because P6 inherits the
tree that gate certified, not the tree that failed it.

## Verification

```
$ python tools/p6_baseline_check.py
133 files recorded, 133 verified unchanged
VERDICT: P5 baseline intact  (133/133 files bit-identical, 1 P6 files added)
exit 0
```

Re-run this at the end of P6. P6 acceptance criterion 6 is *"The P5 baseline remains unchanged"*;
this is the evidence for it, and it is a check rather than an assertion.
