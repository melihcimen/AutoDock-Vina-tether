# Astex Tether Benchmark — Combined Seed Survey (5 structures)

Full 10-seed surveys (exhaustiveness 1, `validation/pipeline/seed_survey.py`)
across all 5 structures prepared so far: 1iep, 1t46, 1oyt, 1unl, 1sj0. Extends
the 3-seed spot checks from `validation/batch1_results.md`.

## Combined table

| structure | ligand | seeds failing (of 10) | rescue on failures? | non-degradation on successes? | category |
|-----------|--------|------------------------|----------------------|----------------------------------|----------|
| 1iep | STI (imatinib) | 7/10 (2,5,6,7,8,9,10) | 7/7 rescued (12.1-12.4 A -> 0.27-0.34 A) | 3/3 OK | hard |
| 1t46 | STI (imatinib) | 8/10 (1,2,3,4,5,6,8,10) | 8/8 rescued (7.1-15.6 A -> 0.41-0.44 A) | 2/2 OK | hard |
| 1unl | RRC | 3/10 (4,7,10) | 3/3 rescued (7.2-7.3 A -> 0.41 A) | 3/3 OK | hard |
| 1sj0 | E4D | 7/10 (1,3,4,5,8,9,10) | 7/7 rescued (5.3-11.6 A -> 0.57-0.58 A) | 3/3 OK | hard |
| 1oyt | FSN | 0/10 | n/a -- nothing to rescue | 3/3 OK | easy |

**Totals: 25/25 genuine failures rescued (100%). 14/14 non-degradation checks
passed (100%).**

## Key findings

**1. Rescue is total, not just consistent.** Across 4 structures and 25
independent failing seeds (spanning RMSDs from 5.3 A to 15.6 A -- both mild
and severe molecular flips), every single one was rescued to well under 1 A
(0.27-0.58 A). No partial rescues, no residual failures.

**2. Non-degradation is also total.** Across all 5 structures and 14
already-successful seeds tested with the tether applied, none degraded past
the 2.0 A threshold. The tether is safe to apply even when there is nothing
to fix.

**3. The seed survey caught a real misclassification.** Batch 1 checked only
seeds 1, 6, 9 for each structure and classified 1unl as "easy" (0/3 failures)
alongside 1oyt. The full 10-seed survey found 1unl actually has a genuine
failure regime at seeds 4, 7, 10 (3/10, ~7.2 A each) -- 1unl is **hard**, not
easy. This is exactly the failure mode the seed survey was designed to catch,
and it now has a concrete, documented example (see
`validation/1unl/seed_survey_results.md`). Practical implication: a 3-seed
spot check is not sufficient to classify a structure as "easy" -- absence of
failure in a small seed sample is not evidence of absence of a failure
regime; only a full per-structure survey (or a much larger sample) can
support that conclusion.

**4. Category count so far: 4/5 hard, 1/5 easy.** 1oyt (thrombin + FSN)
remains the only confirmed intrinsically-easy structure after the full
10-seed check (0/10 failures, all RMSD < 0.26 A) -- a genuinely tight,
consistent result, not a sampling gap.

**5. The finalized cubic box rule holds up under the full survey.** 1t46 was
re-surveyed with the new cubic box (`box_cubic.json`, size 25.2, the
extent+8 rule) instead of the pilot's original anisotropic box, and shows an
even stronger failure regime (8/10 vs. the original 2/3 on seeds 1,6,9) --
the standardized box does not weaken the benchmark's ability to surface
genuine failures.

## Files
Each structure's full survey lives at `validation/<pdbid>/seed_survey_results.md`.
1iep's box/tether are under `validation/1iep/` (its receptor/ligand PDBQT
remain at `example/basic_docking/solution/`). 1t46 has both the original
anisotropic `box.json` and the finalized cubic `box_cubic.json`.
