# 1iep Seed Survey (exhaustiveness 1, seeds 1-10)

Box: cubic, size 24.7 (`box.json`, finalized extent+8 rule). Tether: rigid
triad (4, 12, 29) (`scaffold.tether`), k=10, tol=0.5.

| seed | stock RMSD | classification |
|------|-----------|-----------------|
| 1 | 0.295 | success |
| 2 | 12.297 | **FAIL** |
| 3 | 0.371 | success |
| 4 | 0.293 | success |
| 5 | 12.246 | **FAIL** |
| 6 | 12.349 | **FAIL** |
| 7 | 12.067 | **FAIL** |
| 8 | 12.324 | **FAIL** |
| 9 | 12.387 | **FAIL** |
| 10 | 12.306 | **FAIL** |

**Failure regime: 7/10 seeds fail** (2, 5, 6, 7, 8, 9, 10).

## Rescue test (failure seeds, tether k=10, tol=0.5)

| seed | stock RMSD | tethered RMSD | rescued? |
|------|-----------|----------------|----------|
| 2 | 12.297 | 0.280 | YES |
| 5 | 12.246 | 0.300 | YES |
| 6 | 12.349 | 0.308 | YES |
| 7 | 12.067 | 0.336 | YES |
| 8 | 12.324 | 0.292 | YES |
| 9 | 12.387 | 0.274 | YES |
| 10 | 12.306 | 0.319 | YES |

**7/7 rescued** to 0.27-0.34 A.

## Non-degradation check (success seeds)

| seed | stock RMSD | tethered RMSD | still good? |
|------|-----------|----------------|--------------|
| 1 | 0.295 | 0.313 | YES |
| 3 | 0.371 | 0.314 | YES |
| 4 | 0.293 | 0.307 | YES |

**3/3 stayed good.** Category: **hard** (majority of seeds fail at exh-1, tether rescues all of them).
