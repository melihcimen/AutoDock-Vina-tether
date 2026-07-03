# 1tt1 Seed Survey (exhaustiveness 1, seeds 1-10)

Full 10-seed scan via `validation/pipeline/seed_survey.py`.

| seed | stock RMSD | classification |
|------|-----------|-----------------|
| 1 | 0.673 | success |
| 2 | 0.566 | success |
| 3 | 0.589 | success |
| 4 | 0.626 | success |
| 5 | 0.579 | success |
| 6 | 0.610 | success |
| 7 | 0.633 | success |
| 8 | 0.647 | success |
| 9 | 0.666 | success |
| 10 | 0.550 | success |

**Failure regime: 0/10 seeds fail.** Every seed lands under 0.68 A -- a
tight, consistent easy case.

## Non-degradation check (tether applied to 3 already-successful seeds)

| seed | stock RMSD | tethered RMSD | still good? |
|------|-----------|----------------|--------------|
| 1 | 0.673 | 0.320 | YES |
| 2 | 0.566 | 0.320 | YES |
| 3 | 0.589 | 0.287 | YES |

**3/3 stayed good**, and tightened notably (0.57-0.67 A -> 0.29-0.32 A).

## Conclusion

1tt1 (GluR6 ligand-binding core + kainate) is intrinsically easy at
exhaustiveness 1 with this box. Category: **easy**. Smallest ligand in the
benchmark (15 heavy atoms, at the pipeline's minimum-size gate) and smallest
docking box (13.9 A cubic) -- useful as a "small, rigid ligand" complement to
the larger/flexible structures elsewhere in the set. Tether's demonstrable
value here is non-degradation plus incidental tightening, not rescue.
