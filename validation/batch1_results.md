# Astex Tether Benchmark — Batch 1 of ~3

> **UPDATE:** the full 10-seed survey (`validation/seed_survey_all5_results.md`)
> found that 1unl's "no failure to rescue" conclusion below was an artifact of
> checking only seeds 1, 6, 9 -- 1unl actually has a genuine failure regime at
> seeds 4, 7, 10 (3/10, ~7.2 A), all rescued to ~0.41 A. See
> `validation/1unl/seed_survey_results.md`. This page is kept as-is for the
> historical record of what the 3-seed check found; do not rely on its 1unl
> classification.

Three new structures run through the hardened pipeline
(`validation/pipeline/run_astex_structure.py`, using `compute_box.py` and
`pick_scaffold_tether.py`): 1oyt (thrombin), 1unl (CDK5), 1sj0 (beta-secretase).

## Summary table

| structure | ligand | health check (exh8) | stock exh1 (seeds 1,6,9) | tethered exh1 (seeds 1,6,9) | rescued? |
|-----------|--------|----------------------|----------------------------|-------------------------------|----------|
| 1oyt | FSN | 0.224, 0.226, 0.248 -- PASS | 0.230, 0.232, 0.224 (0/3 fail) | 0.212, 0.227, 0.223 (0/3 fail) | n/a -- no failure to rescue |
| 1unl | RRC | 0.592, 0.565, 0.557 -- PASS | 0.549, 0.548, 0.545 (0/3 fail) | 0.486, 0.477, 0.414 (0/3 fail) | n/a -- no failure to rescue |
| 1sj0 | E4D | 0.531, 0.531, 0.556 -- PASS | **5.263**, 0.524, **9.572** (2/3 fail) | 0.582, 0.569, 0.577 (0/3 fail) | **YES** |

All RMSDs in Angstrom (obrms -f, best pose vs crystal).

## Interpretation

**1. All 3/3 passed the health check** — every structure is usable. Screening
(single-chain selection, metal/covalent/size gates), obabel prep, and the
extent+8 cubic box rule all worked without any manual intervention. The
pipeline mechanics scale cleanly to new structures.

**2. Rescue is consistent where there's something to rescue.** 1sj0 reproduces
the 1iep/1t46 pattern exactly: seeds 1 and 9 flip catastrophically at
exhaustiveness 1 (5.26 A, 9.57 A) with the search landing in the wrong basin,
and the 3-atom rigid-triad tether pulls all three seeds back to ~0.58 A.

**3. Honest surprise: seeds 1, 6, 9 are NOT universally "hard."** For 1oyt and
1unl, stock Vina already reproduces the crystal at exhaustiveness 1 on all
three seeds -- there was no failure to rescue. This is not a pipeline defect;
it reflects that "seeds 1, 6, 9 are hard" was a property calibrated
specifically for 1iep/1t46's target+box combination, not a general property
of these seed *numbers*. Some targets (1oyt: thrombin+FSN; 1unl: CDK5+RRC,
the smallest ligand in the batch at extent 9.71 A) are simply easier to dock
correctly even with very limited search. The tether still nudges these
already-good poses slightly closer to crystal (harmless), but that is not a
meaningful rescue demonstration.

**Implication for scaling further:** to get a rescue data point from every
structure, the pipeline would need a per-structure seed survey (like the
original 10-seed scan that found 1iep's failure seeds) rather than reusing
seeds 1/6/9 blindly. This is a scope decision for the next batch, not a bug
to fix retroactively -- flagging it for the next round of planning.

## Files
Each structure's prepared receptor/ligand/box/tether under `validation/<pdbid>/`,
with a per-structure README documenting the screen, health check, and
rescue-test numbers.
