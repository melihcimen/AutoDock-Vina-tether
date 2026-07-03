# 1tt1 tether-benchmark structure (GluR6 ligand-binding core, ligand KAI/kainate)

Prepared via the hardened pipeline (`validation/pipeline/run_astex_structure.py`).
Added as part of the non-imatinib diversification pass (see
`validation/nonimatinib_extension_results.md`).

- Ligand: KAI (kainate, a small rigid excitatory amino acid analog), chain A, 15 heavy atoms (at the pipeline's 15-45 heavy-atom floor)
- Screen: chain A (of A/B), no metal found, min ligand-protein distance 2.59 A (pass)
- Box: center (1.979, 1.710, 26.337), cubic size 13.9 (extent 5.91 + 8) -- the smallest box among all committed structures, reflecting the ligand's small size
- Health check (exh8, seeds 1,2,3): RMSD 0.673, 0.687, 0.652 -- PASS
- Tether triad (Vina indices): (8, 10, 17), area 9.68 A^2

## Full 10-seed survey (exhaustiveness 1) -- see `seed_survey_results.md`

**0/10 seeds fail** -- intrinsically easy. Non-degradation held 3/3, and the
tether tightened the poses considerably (0.55-0.67 A stock -> 0.27-0.32 A
tethered).
