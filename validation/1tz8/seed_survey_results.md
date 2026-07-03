# 1tz8 Seed Survey (exhaustiveness 1, seeds 1-10)

Full 10-seed scan via `validation/pipeline/seed_survey.py`.

| seed | stock RMSD | classification |
|------|-----------|-----------------|
| 1 | 1.437 | success |
| 2 | 1.466 | success |
| 3 | 1.509 | success |
| 4 | 1.652 | success |
| 5 | 1.653 | success |
| 6 | 1.443 | success |
| 7 | 1.411 | success |
| 8 | 1.441 | success |
| 9 | 1.666 | success |
| 10 | 1.447 | success |

**Failure regime: 0/10 seeds fail.** Every seed lands under 1.7 A -- close to
the 2.0 A fail threshold compared to other structures, but consistently so
across all 10 seeds, not borderline/flaky.

## Non-degradation check (tether applied to 3 already-successful seeds)

| seed | stock RMSD | tethered RMSD | still good? |
|------|-----------|----------------|--------------|
| 1 | 1.437 | 0.580 | YES |
| 2 | 1.466 | 0.597 | YES |
| 3 | 1.509 | 0.579 | YES |

**3/3 stayed good**, and notably tightened substantially (1.4-1.5 A stock ->
~0.58 A tethered) even though none of these needed rescuing by the 2.0 A
threshold -- the tether narrows the residual search noise even on a
"successful" pose.

## Conclusion

1tz8 (transthyretin + diethylstilbestrol) is intrinsically easy at
exhaustiveness 1 with this box, though its margin under the fail threshold
is tighter than the other easy structures (1oyt, 1tt1, 1k3u). Category:
**easy**. The tether's demonstrable value here is non-degradation (plus
incidental tightening), not rescue -- we do not force a failure regime that
the full 10-seed survey did not find.
