# 1s19 Seed Survey (exhaustiveness 1, seeds 1-10)

Full 10-seed scan via `validation/pipeline/seed_survey.py`.

| seed | stock RMSD | classification |
|------|-----------|-----------------|
| 1 | 0.534 | success |
| 2 | 0.544 | success |
| 3 | 0.621 | success |
| 4 | 0.544 | success |
| 5 | 0.625 | success |
| 6 | 0.550 | success |
| 7 | 9.395 | **FAIL** |
| 8 | 0.528 | success |
| 9 | 0.601 | success |
| 10 | 0.611 | success |

**Failure regime: 1/10 seeds fail** (seed 7).

## RMSD verification for seed 7 (important)

Seed 7's stock RMSD of 9.395 A was cross-checked before being trusted, since
a large naive-vs-symmetry-aware discrepancy showed up:

| method | RMSD |
|--------|------|
| naive `obrms -f` (what this survey uses) | 9.395 A |
| symmetry-aware `obrms -f -m` | 1.577 A |
| root-atom displacement (atom-order-independent) | 6.55 A |
| centroid displacement (atom-order-independent) | 2.43 A |

The root-atom and centroid checks -- which require no atom correspondence at
all -- both confirm a substantial, real displacement, corroborating the
naive 9.395 A value. The `-m` value is judged spurious: OpenBabel's
automorphism-based matching appears to have found a numerically low but
chemically unreal atom correspondence, likely exploiting graph-level
symmetry in calcipotriol's flexible side chain that does not correspond to
an actual 3D symmetry of the docked pose. **The naive (non-`-m`) RMSD is used
throughout this survey**, consistent with the rest of the benchmark, and is
corroborated here by independent geometric evidence.

## Rescue test (failure seed, tether k=10, tol=0.5)

| seed | stock RMSD | tethered RMSD | rescued? |
|------|-----------|----------------|----------|
| 7 | 9.395 | 0.471 | YES |

Root-atom displacement after rescue: 0.38 A (from 6.55 A) -- confirms a
genuine geometric correction, not just a coincidentally lower RMSD number.

**1/1 rescued.**

## Non-degradation check (success seeds)

| seed | stock RMSD | tethered RMSD | still good? |
|------|-----------|----------------|--------------|
| 1 | 0.534 | 0.462 | YES |
| 2 | 0.544 | 0.469 | YES |
| 3 | 0.621 | 0.465 | YES |

**3/3 stayed good.** Category: **hard** (1/10 failure regime, genuinely
rescued). First non-imatinib, non-kinase structure with a confirmed genuine
rescue case -- vitamin D receptor + secosteroid ligand, a completely
different protein and chemical class from the kinase/imatinib pairs.
