# 1unl Seed Survey (exhaustiveness 1, seeds 1-10)

Box: `box.json` (cubic, size 17.7). Tether: `scaffold.tether` (Vina indices
(1, 15, 22)), k=10, tol=0.5.

| seed | stock RMSD | classification |
|------|-----------|-----------------|
| 1 | 0.549 | success |
| 2 | 0.560 | success |
| 3 | 0.588 | success |
| 4 | 7.169 | **FAIL** |
| 5 | 0.586 | success |
| 6 | 0.548 | success |
| 7 | 7.289 | **FAIL** |
| 8 | 0.585 | success |
| 9 | 0.545 | success |
| 10 | 7.265 | **FAIL** |

**Failure regime: 3/10 seeds fail** (4, 7, 10). **This corrects the batch-1
finding.** Batch 1 checked only seeds 1, 6, 9 and found 0/3 failures,
concluding 1unl was "intrinsically easy" like 1oyt. The full 10-seed survey
shows that conclusion was wrong -- 1unl DOES have a genuine failure regime,
just not at seeds 1, 6, or 9. This is exactly the scenario the per-structure
seed survey was built to catch.

## Rescue test (failure seeds, tether k=10, tol=0.5)

| seed | stock RMSD | tethered RMSD | rescued? |
|------|-----------|----------------|----------|
| 4 | 7.169 | 0.413 | YES |
| 7 | 7.289 | 0.406 | YES |
| 10 | 7.265 | 0.414 | YES |

**3/3 rescued** to ~0.41 A.

## Non-degradation check (success seeds)

| seed | stock RMSD | tethered RMSD | still good? |
|------|-----------|----------------|--------------|
| 1 | 0.549 | 0.486 | YES |
| 2 | 0.560 | 0.516 | YES |
| 3 | 0.588 | 0.515 | YES |

**3/3 stayed good.** Category: **hard** (revised from batch 1's "easy").
