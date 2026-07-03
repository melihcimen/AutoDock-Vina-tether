# 1k3u tether-benchmark structure (tryptophan synthase, ligand IAD/indolylacetyl-aspartate)

Prepared via the hardened pipeline (`validation/pipeline/run_astex_structure.py`).
Added as part of the non-imatinib diversification pass (see
`validation/nonimatinib_extension_results.md`).

- Ligand: IAD (N-[1H-indol-3-yl-acetyl]aspartic acid, a peptide-like indole-amino-acid conjugate), chain A, 21 heavy atoms
- Screen: chain A (of A/B), nearest metal 26.40 A (pass), min ligand-protein distance 2.46 A (pass)
- Box: center (48.721, 27.145, 12.298), cubic size 15.4 (extent 7.45 + 8)
- Health check (exh8, seeds 1,2,3): RMSD 0.726, 0.727, 0.709 -- PASS
- Tether triad (Vina indices): (1, 3, 4), area 3.40 A^2 -- the smallest triad area in the benchmark; kept because it's the pipeline's own auto-picked rigid non-collinear choice (unmodified), not hand-tuned

## Full 10-seed survey (exhaustiveness 1) -- see `seed_survey_results.md`

**0/10 seeds fail** -- intrinsically easy. Non-degradation held 3/3, and the
tether tightened the poses considerably (0.71-0.73 A stock -> 0.27-0.30 A
tethered).
