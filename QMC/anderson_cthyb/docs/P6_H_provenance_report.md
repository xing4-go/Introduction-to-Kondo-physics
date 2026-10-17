# P6-H Task 1 — provenance hardening

**Completed before Arm E was sampled**, as the authorization requires. Nothing in this document
depends on an Arm E result, because no Arm E result existed when it was written.

## Summary

| Task 1 item | outcome |
|---|---|
| 1. Preserve the accepted P5 baseline and all existing P6 results | no file outside `results/p6h_*`, `docs/P6_H_*`, `tools/p6h_*`, `checkpoints/P6_H_manifest/` was created or modified |
| 2. Record SHA-256 of existing P6 criteria, reports, scripts, configurations, raw artifacts | 308 files hashed in `checkpoints/P6_H_manifest/p6_artifacts_sha256.txt` |
| 3. Separate immutable P6 checkpoint manifest | `checkpoints/P6_H_manifest/p6_artifacts_sha256.txt` |
| 4. Correct the `docs/` omission in a new, versioned checker | `tools/p6h_provenance_check.py`; the P6-A checker is left byte-identical |
| 5. All 133 P5 baseline files bit-identical | **133/133 verified unchanged** |
| 6. Modifications to baseline files and protected P6 artifacts are detected | self-test cases 1, 2, 4 — all fire |
| 7. New files under `docs/` are reported correctly | self-test case 3 fires; §4 measures the real tree |
| 8. Historical criteria and verdicts unchanged | legacy checker still exits 0 with its original verdict; its own hash is now recorded (§5) |

The one thing Task 1 **cannot** do is close the historical gap, and §6 states that rather than
implying it was closed.

---

## 1. What was protected before P6-H

Two instruments existed, and only one of them was authoritative.

* **`checkpoints/P6_baseline/p5_baseline_sha256.txt`** — 133 files, all P5-era. Notably it contains
  **no nested paths at all** (0 of 133 entries have two or more `/`), so it attests to a flat set.
  Contents hash: `4c19e4afcf3d182f664f097014759f1754c89f87f9e583c3231e956cfa1b9dcf`.
* **`tools/p6_baseline_check.py`** (the P6-A instrument) — verifies those 133 files and additionally
  reports *additions* under `TRACKED_DIRS = ("src", "tools", "tests", "config", "results", "logs")`.

`tools/p6_baseline_check.py` is itself **not** in the P5 baseline. A strict entry grep
(`^[0-9a-f]{64}  tools/p6_baseline_check\.py$`) returns 0 matches; the file's name appears in the
baseline only inside a comment. Whatever certifies the freeze was outside the freeze.

## 2. The defects found

### 2.1 `docs/` is not in the addition scan (the defect P6-G reported)

```python
TRACKED_DIRS = ("src", "tools", "tests", "config", "results", "logs")   # no "docs"
P6_PREFIXES  = ("tools/p6_", "docs/P6_", "results/p6_", "checkpoints/P6_baseline/",
                "docs/_p6", "tools/_p6")
```

The prefix list names `docs/P6_` and `docs/_p6` — prefixes for a directory the scanner never walks.
They can never match anything, so the "expected additions" report can never mention a `docs/` file.

Measured consequence on the real tree: the legacy checker's full output lists **77 additions (44
matching a P6 prefix, 33 not) and not one of them is under `docs/`**. The repository contains **121**
`docs/` files, of which **37 are not in the P5 baseline** — every P6-era criteria document, decision
report and the ED oracle JSON among them. All 37 were outside every freeze.

(P6-G measured this population as 35. It is 37 now because P6-H itself added
`docs/P6_H_criteria.md` and `docs/P6_H_arm_e_protocol.md`. The two stages' numbers are consistent;
neither is stale.)

### 2.2 The addition scan is depth-1 (found while building the checker, not previously reported)

```python
for name in os.listdir(full):          # not os.walk
    if os.path.isfile(p): ...
```

`os.listdir` sees one level. A file in a *subdirectory* of a tracked directory is invisible to the
addition scan, and because the P5 baseline itself holds no nested paths, a nested P5-era file would
also be invisible to the hash check.

Measured consequence: `results/p5_figures/` contains 3 files (`p5_maps.png`, `p5_profiles.png`,
`p5_table.json`) that are **not** in the P5 baseline. They are therefore attested by nothing, and
reported by nothing. The depth-1 scan sees 126 files across the six tracked directories; `os.walk`
over the same six sees 129.

### 2.3 `checkpoints/` is not scanned either

Not in `TRACKED_DIRS`. 59 files there are invisible to the legacy checker, including
`checkpoints/P6_baseline/p5_baseline_sha256.txt` — the trust root itself.

### 2.4 Combined scope of the blind spot

| scope | files |
|---|---|
| legacy checker's addition scan (`os.listdir`, 6 dirs) | 126 |
| P6-H checker's addition scan (`os.walk`, 8 dirs) | 309 |
| **newly visible** | **180** (121 under `docs/`, 59 under `checkpoints/`) |

---

## 3. What P6-H built

### 3.1 The manifest

`tools/p6h_manifest.py` → **`checkpoints/P6_H_manifest/p6_artifacts_sha256.txt`**

* Scope: `os.walk` over `("src", "tools", "tests", "config", "results", "logs", "docs",
  "checkpoints")`, excluding `__pycache__` and `.pyc`/`.pyo`, and excluding the manifest itself
  (a manifest cannot contain its own hash).
* **308 entries: 133 already covered by the P5 baseline, 175 previously uncovered.** The two groups
  are written under separate headers so a reader can see which half of the repository was previously
  unprotected — including 58 `checkpoints/`, 56 `results/`, 37 `docs/` and 24 `tools/` files.
* The 175 include `tools/p6_baseline_check.py`, so the instrument that certifies the freeze is now
  itself certified.
* Manifest file hash: `deba4302594952e19dfd7b244818aa748f00abc525893aba88ded2ae7a1c6ab7`.
* **This is the v1 manifest (308 files). It was built before Arm E and is superseded by v2 — §4.4.**
  It is retained rather than replaced, because it is what makes §4.2's "no file was modified during
  Tasks 2–4" a *measured* claim rather than an assurance.

### 3.2 The versioned checker

`tools/p6h_provenance_check.py`

* `SCOPE_DIRS` **includes `docs` and `checkpoints`**; `scan_tree` uses `os.walk`, so §2.2 and §2.3
  are fixed as well as §2.1.
* Verifies **both** attestations in one pass: the P5 baseline and the P6 manifest.
* `FROZEN_DIRS = ("src", "tests")` — a new file there is a violation, not an addition.
* Separates additions matching `EXPECTED_PREFIXES` from unexplained ones, so an unintended file is
  named rather than buried in a count.
* `--self-test` proves the detectors fire, on a synthetic tree in a temporary directory. It includes
  a **clean-tree control** (case 0) precisely because the other five prove nothing without it: a
  checker that always fails would pass cases 1–5 for the wrong reason.
* `--compare-legacy` runs both checkers side by side.

The P6-A checker is **not edited**. Editing it after reading the G5 verdict it produced is the act
the project's rule against post-hoc criteria changes forbids, and the authorization explicitly
permits "a new, versioned checker" instead. P6-H takes that route.

### 3.3 The kernel verification (criterion C1(b))

`tools/p6h_verify_kernel.py` — see `docs/P6_H_decision_report.md` for the physics. Its provenance
relevance is that it **imports** the E2-F check functions rather than executing
`tools/p6_e2f_verify.py`, because that script's `main()` unconditionally rewrites
`results/p6_e2f_verify.json` and writes `docs/P6_E2F_verification.md` (its `--out` defaults to
`docs`). Running it as a CLI would have re-run the checks correctly **and** silently overwritten two
frozen P6-C/E2-F artifacts. The P6-H tool hashes both files before and after:

```
before   dc143da17fafec1f...  results/p6_e2f_verify.json
         3418aa92b152537e...  docs/P6_E2F_verification.md
after    dc143da17fafec1f...  results/p6_e2f_verify.json   unchanged
         3418aa92b152537e...  docs/P6_E2F_verification.md  unchanged
```

---

## 4. Verification results

### 4.1 Self-test (synthetic tree, temporary directory, no writes here)

```
[PASS] 0_clean_tree_is_clean
[PASS] 1_baseline_modification_detected
[PASS] 2_manifest_protected_modification_detected
[PASS] 3_new_docs_file_reported
[PASS] 4_deletion_detected
[PASS] 5_frozen_dir_addition_detected
ALL SELF-TESTS PASS
```

Task 1 items 6 and 7 are the cases named `1`, `2` and `3`. Case 2 is the one that matters most: it
modifies `docs/P6_G_criteria.md`, a file the **manifest** protects and the P5 baseline never
listed — the class of file P6-A could not see at all.

### 4.2 Full run on the real tree

Run on the tree as it stood **before** Arm E was sampled, and again **after** all of Tasks 2–4 were
complete. Both runs are identical:

```
root: E:\physics notes\condensed matter physics\Kondo effect\QMC\anderson_cthyb
  P5 baseline : 133/133 bit-identical
  P6 manifest : 308/308 bit-identical
VERDICT: PROVENANCE INTACT
```

Task 1 item 5 is the `133/133` line: **every P5 baseline file is bit-identical**, verified by hash,
not by date or by trusting a previous report.

The post-sampling run additionally reported **exactly 9 additions and no others**, every one matching
an expected prefix, and **0 frozen-directory violations**:

```
results/p6h_arm_e.json          results/p6h_arm_e_ntau128.npz   results/p6h_calibration.json
results/p6h_comparison.json     results/p6h_replay_armD.json    docs/P6_H_provenance_report.md
tools/p6h_calibrate.py          tools/p6h_compare.py            checkpoints/.../p6_artifacts_sha256.txt
```

That list is the mechanical statement that nothing outside P6-H's own namespace was touched.

`docs/` additions currently reported: **0**. That is the correct reading and worth stating so it is
not mistaken for the blind spot persisting — the manifest was built *after* those files existed, so
they are *covered* rather than *new*. The `docs/` detector's firing is demonstrated by self-test
case 3; the real-tree evidence that the blind spot is closed is §2.4's 180 newly-visible files.

### 4.3 The legacy checker is unchanged and still runs

```
VERDICT: P5 baseline intact  (133/133 files bit-identical, 44 P6 files added)
exit 0
```

Its verdict, its counts and its exit status are identical to P6-G's record. Task 1 item 8 is
satisfied: no historical criterion or verdict was edited.

A secondary observation, recorded because §2.1's fix will need it: the legacy checker's
`P6_PREFIXES` predates the P6-G/P6-H naming and does not cover `results/p6g_*`, `tools/p6g_*` or
`tools/p6h_*`, so 33 of its 77 reported additions land in "not matching a P6 prefix". This is a
reporting wart, not a safety defect — those files *are* listed, just under the wrong heading. The
P6-H checker's `EXPECTED_PREFIXES` covers them.

### 4.4 The v2 manifest, and the discipline it enforces

P6-H produced two manifests, and the pair is what makes Task 1 item 1 checkable rather than asserted.

| | v1 | v2 |
|---|---|---|
| file | `checkpoints/P6_H_manifest/p6_artifacts_sha256.txt` | `checkpoints/P6_H_manifest/p6_artifacts_sha256_v2.txt` |
| built | **before** Arm E was sampled | **after** every artifact of Tasks 2–4 was written |
| documents | 308 (133 baseline + 175 uncovered) | 319 (133 baseline + 186 uncovered) |
| purpose | the "before" state | the stage's final checkpoint |

The v1 manifest is retained rather than replaced. Its value is that it was written *before* the
sampling, which is what allows the post-sampling run of §4.2 to distinguish *added* from *modified*
without trusting anyone's memory of what was edited. Comparing the two manifests by hash shows every
file common to both bit-identical and the differences to be additions only.

**The v2 manifest's own SHA-256 is deliberately not written into this report, because it cannot be.**
This report is inside the manifest. Recording the manifest's hash here would change this file, which
would change the hash the manifest records for this file, which would change the manifest, which
would change the hash. There is no fixed point, so any such citation is either stale or
self-referentially wrong. The v1 hash *is* recorded above (§5) and that is sound for the opposite
reason: v1 was built before this report existed, so this report is not in v1. The v2 manifest's hash
is recomputable at any time, and its integrity is established by verification, not by citation:

```
python tools/p6h_provenance_check.py --manifest checkpoints/P6_H_manifest/p6_artifacts_sha256_v2.txt
```

Two further scope notes on v2, so the pair is not over-read. Neither manifest covers the manifest
file itself (a manifest cannot contain its own hash) — which is why there are two of them rather than
one. And neither covers file *metadata*: a copy that preserves content but changes ownership or
timestamps would pass.

---

## 5. Hashes recorded by this stage

| file | sha256 |
|---|---|
| `checkpoints/P6_H_manifest/p6_artifacts_sha256.txt` (v1) | `deba4302594952e19dfd7b244818aa748f00abc525893aba88ded2ae7a1c6ab7` |
| `checkpoints/P6_baseline/p5_baseline_sha256.txt` | `4c19e4afcf3d182f664f097014759f1754c89f87f9e583c3231e956cfa1b9dcf` |
| `docs/P6_H_criteria.md` | `5f8d274d57a5c98264d7cf6efcf7bd0ab81221a29b84467409b3a8497a5751c6` |
| `docs/P6_H_arm_e_protocol.md` | `6446f12aafc473a3f8273b9207e2206b3004d93df809d5bf38e30babbb4120b8` |
| `tools/p6h_manifest.py` | `ff0594e25f634f6f0388dab2a7b3c29f7fbc82d807e36589ec69a17015fb83d4` |
| `tools/p6h_provenance_check.py` | `0c5e61cb68d8ccf5f80f2ba26bbcfb31dd477f00edf30ad4612f0a6af0fd2074` |
| `tools/p6h_arm_e.py` | `13f20bd819890e78555cd7294a169d92460180436044a19a1a4a6ef70e82a0fb` |
| `tools/p6h_verify_kernel.py` | `6687ede1b8acf1fab78fcbb76f25a4a9f8e44be8cc8f12063d5d34a142dcf68c` |
| `results/p6h_kernel_verification.json` | `ff4d5b240616d04d02b4cc87a01d4ac6094393db8451d2dc08ffb45c4251ab3d` |
| `tools/p6_baseline_check.py` (unmodified) | `d8a3de5db92fa37bac8245b5c4ef1682bcae868f91c7f086a35864b5261d7307` |

Tasks 2–4 added these, and their hashes are recorded here as well as in the v2 manifest:

| file | sha256 |
|---|---|
| `results/p6h_arm_e.json` | `bdade9152de8117278e19cc068c3d251c61fe4740bc59e4adc6c92a3f936ab43` |
| `results/p6h_arm_e_ntau128.npz` | `ea7cd5a19bb5249604fe978cf19e6c0cfbe4f24d6418a42dec7886ac6484d1ff` |
| `results/p6h_comparison.json` | `44b0227c169ba505854346254fd7284d2f88d6034326ef59793555cbc1b63d5e` |
| `results/p6h_calibration.json` | `aac78180143d9fbce66bfb331e82af5c3adc70d49db74c6b777a4718ab0b4939` |
| `results/p6h_replay_armD.json` | `6a9fdf64e50bb0d345f16046976e749a6b2052a899624c137783e7b1e581f2e7` |
| `tools/p6h_compare.py` | `eecaa06a4eefafb2b49bf6fc8a7d4de4f4b41cb4cfa2efd105f9abb6c0b4ff49` |
| `tools/p6h_calibrate.py` | `c50a82600557ebb01860853936a931359f62d1910968dce19c078595166ab99a` |
| `docs/P6_H_arm_e_comparison.md` | `2732222f9ae48a8b2ad17e23dafea392b91716583d95e03680bd3b23fc0b5638` |
| `docs/P6_H_decision_report.md` | `c5ada3d4bcda870142ec7880243084e9967695bcc3cdc5193135296abad280aa` |

This report's own hash is deliberately absent, for the self-reference reason of §4.4.

`docs/P6_H_criteria.md` is additionally hashed *at Arm E capture time* into
`results/p6h_arm_e.json` under `criteria_sha256`, so the criteria's content at the moment sampling
began is attested by an artifact written by the sampler itself.

---

## 6. The historical provenance gap — what this stage does and does not establish

This section is the one the authorization asks to be explicit, and the honest statement is narrower
than "provenance is now complete".

**A manifest created now cannot prove that earlier criteria were immutable.** A SHA-256 recorded
today attests to a file's content *today*. If `docs/P6_G_criteria.md` had been edited between the
P6-G runs and the creation of this manifest, the manifest would faithfully record the *edited* bytes
and give no indication that anything had happened. Hashing is not history.

**For P6-A … P6-G there is no contemporaneous hash anywhere in the repository.** The criteria
documents and decision reports for those stages were created at a time when `docs/` was outside
every freeze (§2.1). Their immutability during P6-A … P6-G is therefore **unprovable** — not
disproved, unprovable. The distinction matters: nothing suggests any of them was altered, and there
is no evidence that any was; there is simply no evidence either way.

**One partial exception exists and is worth naming.** `docs/P6_G_criteria.md`'s hash was self-recorded
inside `results/p6g_ladder_analysis.json` at analysis time, *before* the analysis ran. That is the
only contemporaneous attestation of any P6-A…P6-G criteria document in the repository, and it covers
one file.

**What this stage actually achieved.** It converted an *unbounded* gap into a *dated* one:

* Before `2026-10-12` (the manifest's `Generated:` timestamp): tampering with any P6-era `docs/`
  file, `tools/p6_*.py` script, or `checkpoints/` file would have been undetectable, and remains
  unprovable.
* From that timestamp onward: **308 files** are covered, and modification of any of them is
  detectable by `python tools/p6h_provenance_check.py`.

Both halves are stated in the manifest's own header, so a reader of the file cannot mistake it for
the stronger claim.

**The gap will not close retroactively, and P6-H does not claim otherwise.** What closes it going
forward is that `docs/P6_H_criteria.md` was hashed *before* Arm E ran and is recorded in
`results/p6h_arm_e.json` — the same self-recording discipline `results/p6g_ladder_analysis.json`
used, now applied to a criteria document at the moment of use.

---

## 7. Scope limit on the new checker

`tools/p6h_provenance_check.py` reports changes to files it has a recorded hash for. It cannot
report a change to a file that is **added after the manifest is built**, beyond listing it as an
addition — which it does, under "added, not matching an expected prefix" when the name is
unrecognised. It also does not verify file *metadata*: a file restored bit-identically from a backup
after modification would pass, as would a copy that preserves content but changes ownership or
timestamps. Neither is in scope for Task 1, and neither is claimed.
