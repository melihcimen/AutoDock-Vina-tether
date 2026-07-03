# 1k3u Seed Survey (exhaustiveness 1, seeds 1-10)

Full 10-seed scan via `validation/pipeline/seed_survey.py`.

| seed | stock RMSD | classification |
|------|-----------|-----------------|
| 1 | 0.718 | success |
| 2 | 0.715 | success |
| 3 | 0.724 | success |
| 4 | 0.707 | success |
| 5 | 0.727 | success |
| 6 | 0.727 | success |
| 7 | 0.713 | success |
| 8 | 0.714 | success |
| 9 | 0.713 | success |
| 10 | 0.708 | success |

**Failure regime: 0/10 seeds fail.** Every seed lands in a tight 0.71-0.73 A
band -- the most consistent (lowest-variance) easy case in the benchmark.

## Non-degradation check (tether applied to 3 already-successful seeds)

| seed | stock RMSD | tethered RMSD | still good? |
|------|-----------|----------------|--------------|
| 1 | 0.718 | 0.274 | YES |
| 2 | 0.715 | 0.267 | YES |
| 3 | 0.724 | 0.272 | YES |

**3/3 stayed good**, and tightened notably (0.72-0.72 A -> 0.27-0.27 A).

## Conclusion

1k3u (tryptophan synthase + indolylacetyl-aspartate) is intrinsically easy
at exhaustiveness 1 with this box. Category: **easy**. Peptide-like
indole-amino-acid conjugate ligand, a chemically distinct class from every
other structure in the benchmark. Tether's demonstrable value here is
non-degradation plus incidental tightening, not rescue.
