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

**No failure regime found with these seeds** — stock Vina already reproduces the crystal at exhaustiveness 1 on all three seeds (0/3 failures). Same situation as 1oyt: this target's small, low-torsion ligand (extent 9.71 A, the smallest of the batch) is intrinsically easy to dock even at exh1. The tether still nudges the pose slightly closer to crystal (0.55->0.41-0.49) even with nothing to "rescue," consistent with it gently biasing toward the reference without hurting an already-good pose.
