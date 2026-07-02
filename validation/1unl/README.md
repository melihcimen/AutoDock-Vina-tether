# 1unl tether-benchmark structure (CDK5, ligand RRC)

Prepared via the hardened pipeline (`validation/pipeline/run_astex_structure.py`).

- Ligand: RRC, chain A, 26 heavy atoms
- Screen: single-chain selection (A of A/B/D/E), no metal found, min ligand-protein distance 2.81 A (pass)
- Box: center (59.889, 28.364, 27.404), cubic size 17.7 (extent 9.71 + 8)
- Health check (exh8, seeds 1,2,3): RMSD 0.592, 0.565, 0.557 -- PASS
- Tether triad (Vina indices): (1, 15, 22), area 19.11 A^2

## Failure-regime / rescue test (seeds 1, 6, 9)

| condition | seed1 | seed6 | seed9 |
|-----------|-------|-------|-------|
| stock exh1 | 0.549 | 0.548 | 0.545 |
| tethered exh1 (k=10, tol=0.5) | 0.486 | 0.477 | 0.414 |

**No failure regime found with these three seeds** — stock Vina already reproduces the crystal at exhaustiveness 1 on seeds 1, 6, 9 (0/3 failures). Originally (batch 1) this was read as "1unl is intrinsically easy like 1oyt."

**CORRECTED by the full 10-seed survey** (see `seed_survey_results.md`): 1unl actually has a genuine failure regime at seeds 4, 7, 10 (3/10 fail, ~7.2 A each), all rescued to ~0.41 A by the tether. The batch-1 conclusion above was an artifact of checking only 3 seeds that happened to all succeed — 1unl is correctly classified as **hard**, not easy. This is preserved here as a worked example of why the per-structure seed survey matters.
