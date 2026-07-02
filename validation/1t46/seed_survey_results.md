# 1t46 Seed Survey (exhaustiveness 1, seeds 1-10)

Box: **cubic** `box_cubic.json` (size 25.2, the finalized extent+8 rule),
not the original anisotropic `box.json` from the pilot. Tether:
`scaffold_fixed.tether` (Vina indices (8, 11, 22)), k=10, tol=0.5.

| seed | stock RMSD | classification |
|------|-----------|-----------------|
| 1 | 12.962 | **FAIL** |
| 2 | 12.654 | **FAIL** |
| 3 | 13.015 | **FAIL** |
| 4 | 15.580 | **FAIL** |
| 5 | 7.116 | **FAIL** |
| 6 | 7.057 | **FAIL** |
| 7 | 0.409 | success |
| 8 | 7.064 | **FAIL** |
| 9 | 0.430 | success |
| 10 | 13.072 | **FAIL** |

**Failure regime: 8/10 seeds fail** (1, 2, 3, 4, 5, 6, 8, 10) -- a stronger
failure regime than the original pilot's anisotropic box (which only failed
2/3 on seeds 1,6,9). The finalized cubic box does not weaken the benchmark's
ability to surface failures; if anything it surfaces more.

## Rescue test (failure seeds, tether k=10, tol=0.5)

| seed | stock RMSD | tethered RMSD | rescued? |
|------|-----------|----------------|----------|
| 1 | 12.962 | 0.418 | YES |
| 2 | 12.654 | 0.410 | YES |
| 3 | 13.015 | 0.440 | YES |
| 4 | 15.580 | 0.422 | YES |
| 5 | 7.116 | 0.407 | YES |
| 6 | 7.057 | 0.411 | YES |
| 8 | 7.064 | 0.425 | YES |
| 10 | 13.072 | 0.432 | YES |

**8/8 rescued** to 0.41-0.44 A.

## Non-degradation check (success seeds)

| seed | stock RMSD | tethered RMSD | still good? |
|------|-----------|----------------|--------------|
| 7 | 0.409 | 0.421 | YES |
| 9 | 0.430 | 0.443 | YES |

**2/2 stayed good** (only 2 success seeds existed to check). Category: **hard**.
