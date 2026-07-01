# 1sj0 tether-benchmark structure (beta-secretase, ligand E4D)

Prepared via the hardened pipeline (`validation/pipeline/run_astex_structure.py`).

- Ligand: E4D, chain A, 33 heavy atoms
- Screen: single chain A, no metal found, min ligand-protein distance 2.58 A (pass)
- Box: center (30.429, -0.761, 23.464), cubic size 19.8 (extent 11.80 + 8)
- Health check (exh8, seeds 1,2,3): RMSD 0.531, 0.531, 0.556 -- PASS
- Tether triad (Vina indices): (17, 22, 34), area 26.55 A^2

## Failure-regime / rescue test (seeds 1, 6, 9)

| condition | seed1 | seed6 | seed9 |
|-----------|-------|-------|-------|
| stock exh1 | **5.263** | 0.524 | **9.572** |
| tethered exh1 (k=10, tol=0.5) | 0.582 | 0.569 | 0.577 |

**Genuine failure regime found (2/3 seeds fail), and the 3-atom scaffold tether rescues all of it** (5.26 -> 0.58, 9.57 -> 0.58), matching the 1iep/1t46 pattern exactly. This is the cleanest replication of the core rescue result in this batch.
