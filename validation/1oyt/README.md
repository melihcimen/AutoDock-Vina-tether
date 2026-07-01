# 1oyt tether-benchmark structure (thrombin, ligand FSN)

Prepared via the hardened pipeline (`validation/pipeline/run_astex_structure.py`).

- Ligand: FSN, chain H, 30 heavy atoms
- Screen: single-chain selection (H of H/I/L), nearest metal 8.02 A (pass), min ligand-protein distance 2.78 A (pass)
- Box: center (16.273, -11.822, 21.611), cubic size 19.9 (extent 11.95 + 8)
- Health check (exh8, seeds 1,2,3): RMSD 0.224, 0.226, 0.248 -- PASS
- Tether triad (Vina indices): (3, 10, 24), area 21.06 A^2

## Failure-regime / rescue test (seeds 1, 6, 9)

| condition | seed1 | seed6 | seed9 |
|-----------|-------|-------|-------|
| stock exh1 | 0.230 | 0.232 | 0.224 |
| tethered exh1 (k=10, tol=0.5) | 0.212 | 0.227 | 0.223 |

**No failure regime found with these seeds** — stock Vina already reproduces the crystal at exhaustiveness 1 on all three seeds (0/3 failures), so there was nothing for the tether to rescue here. This target/box combination is intrinsically easy even at exh1, unlike 1iep/1t46 where seeds 1,6,9 were specifically hard. Not a pipeline problem; seeds 1,6,9 are not universally hard across structures. A dedicated per-structure seed survey (like the original 10-seed scan used to find 1iep's failure seeds) would be needed to find a genuine failure regime here, if desired.
