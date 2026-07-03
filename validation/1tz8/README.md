# 1tz8 tether-benchmark structure (transthyretin, ligand DES/diethylstilbestrol)

Prepared via the hardened pipeline (`validation/pipeline/run_astex_structure.py`).
Added as part of the non-imatinib diversification pass (see
`validation/nonimatinib_extension_results.md`).

- Ligand: DES (diethylstilbestrol, a synthetic estrogen, rigid biphenyl-diol), chain B, 20 heavy atoms
- Screen: chain B (of A/B/C/D), no metal found, min ligand-protein distance 2.81 A (pass)
- Box: center (16.641, 61.629, 34.776), cubic size 19.6 (extent 11.58 + 8)
- Health check (exh8, seeds 1,2,3): RMSD 1.818, 1.778, 1.637 -- PASS (borderline vs the other structures, but well under the 2.0 A gate)
- Tether triad (Vina indices): (10, 16, 21), area 14.30 A^2

## Full 10-seed survey (exhaustiveness 1) -- see `seed_survey_results.md`

**0/10 seeds fail** -- intrinsically easy at this box/exhaustiveness, despite
the borderline health-check RMSDs. Non-degradation held 3/3, and the tether
incidentally tightened the poses (1.41-1.67 A stock -> 0.58-0.60 A
tethered) even though nothing needed rescuing.
