# 1sj0 Seed Survey (exhaustiveness 1, seeds 1-10)

Box: `box.json` (cubic, size 19.8). Tether: `scaffold.tether` (Vina indices
(17, 22, 34)), k=10, tol=0.5.

| seed | stock RMSD | classification |
|------|-----------|-----------------|
| 1 | 5.263 | **FAIL** |
| 2 | 0.529 | success |
| 3 | 9.582 | **FAIL** |
| 4 | 11.085 | **FAIL** |
| 5 | 11.580 | **FAIL** |
| 6 | 0.524 | success |
| 7 | 0.534 | success |
| 8 | 11.276 | **FAIL** |
| 9 | 9.572 | **FAIL** |
| 10 | 5.263 | **FAIL** |

**Failure regime: 7/10 seeds fail** (1, 3, 4, 5, 8, 9, 10) -- consistent with
and extending the batch-1 finding (seeds 1, 9 already known to fail).

## Rescue test (failure seeds, tether k=10, tol=0.5)

| seed | stock RMSD | tethered RMSD | rescued? |
|------|-----------|----------------|----------|
| 1 | 5.263 | 0.582 | YES |
| 3 | 9.582 | 0.567 | YES |
| 4 | 11.085 | 0.577 | YES |
| 5 | 11.580 | 0.580 | YES |
| 8 | 11.276 | 0.581 | YES |
| 9 | 9.572 | 0.577 | YES |
| 10 | 5.263 | 0.579 | YES |

**7/7 rescued** to ~0.57-0.58 A.

## Non-degradation check (success seeds)

| seed | stock RMSD | tethered RMSD | still good? |
|------|-----------|----------------|--------------|
| 2 | 0.529 | 0.570 | YES |
| 6 | 0.524 | 0.569 | YES |
| 7 | 0.534 | 0.602 | YES |

**3/3 stayed good.** Category: **hard** (confirms batch-1 classification).
