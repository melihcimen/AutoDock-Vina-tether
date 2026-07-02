# 1oyt Seed Survey (exhaustiveness 1, seeds 1-10)

Full 10-seed scan via `validation/pipeline/seed_survey.py`, extending batch 1's
3-seed spot check (seeds 1,6,9) which had already shown no failures.

| seed | stock RMSD | classification |
|------|-----------|-----------------|
| 1 | 0.230 | success |
| 2 | 0.218 | success |
| 3 | 0.248 | success |
| 4 | 0.233 | success |
| 5 | 0.216 | success |
| 6 | 0.232 | success |
| 7 | 0.229 | success |
| 8 | 0.253 | success |
| 9 | 0.224 | success |
| 10 | 0.251 | success |

**Failure regime: 0/10 seeds fail.** Every seed lands under 0.26 A -- this is
not a borderline/marginal easy case, it's tightly and consistently easy across
the full seed range tested.

## Non-degradation check (tether applied to 3 already-successful seeds)

| seed | stock RMSD | tethered RMSD | still good? |
|------|-----------|----------------|--------------|
| 1 | 0.230 | 0.212 | YES |
| 2 | 0.218 | 0.215 | YES |
| 3 | 0.248 | 0.240 | YES |

## Conclusion

1oyt (thrombin + FSN) is genuinely, intrinsically easy to dock at
exhaustiveness 1 with this box -- not a sampling artifact of the original
3-seed check. This confirms difficulty is a per-structure property (target +
box + ligand flexibility), not a property of specific seed numbers. The
tether's demonstrable value on this structure is **non-degradation** (it
doesn't perturb an already-correct pose), not rescue -- both are valid,
reportable outcomes for the benchmark, and we do not force a failure regime
that doesn't exist.
