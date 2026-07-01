# Multi-Atom Scaffold Tethering — 1iep Flip-Fix Experiment

**Goal:** does tethering 3+ non-collinear atoms fix the molecular-flip failure that
single-atom tethering could not? (One point fixes position only; 3 non-collinear
points fix position + orientation = rDock-style scaffold constraint.)

**System / method:** 1iep, `example/basic_docking`; crystal reference
`solution/1iep_ligand.pdbqt` (40 movable atoms); RMSD via `obrms -f`; failure
condition `--exhaustiveness 1` (stock Vina flips ~70% of seeds to ~12 A).

## Flip-fix comparison (seeds 1, 6, 9; exhaustiveness 1; k=10)

| seed | condition | best-pose RMSD | affinity | anchors satisfied? |
|------|-----------|---------------|----------|--------------------|
| 1 | stock | 12.28 | −10.90 | — |
| 1 | 1-atom (atom 0) | 0.29 | −13.27 | a0=0.07 |
| 1 | 3-atom (0,20,30) | 3.33 | +12.49 | a0=1.95, **a20=6.75** (trapped), a30=1.13 |
| 1 | 3-atom rigid (2,8,27) | **0.71** | −11.02 | a2=0.47, a8=0.57, a27=0.63 |
| 6 | stock | 12.51 | −8.57 | — |
| 6 | 1-atom (atom 0) | 0.39 | −13.17 | a0=0.22 |
| 6 | 3-atom (0,20,30) | 3.34 | +12.51 | a0=1.93, **a20=6.74** (trapped), a30=1.14 |
| 6 | 3-atom rigid (2,8,27) | **0.70** | −11.05 | a2=0.46, a8=0.58, a27=0.64 |
| 9 | stock | 12.29 | −10.96 | — |
| 9 | 1-atom (atom 0) | **12.37** (flip) | −10.16 | a0=0.71, a20=17.6, a30=9.9 |
| 9 | 3-atom (0,20,30) | 3.33 | +12.56 | a0=1.93, **a20=6.74** (trapped), a30=1.15 |
| 9 | 3-atom rigid (2,8,27) | **0.71** | −11.09 | a2=0.43, a8=0.57, a27=0.63 |

## Key findings

1. **Multi-atom tethering eliminates the flip.** Both 3-atom triads made every seed
   deterministic (no 12 A failures). Three non-collinear anchors constrain orientation.

2. **Atom choice is critical — the rigid-non-collinear-triad rule.** The triad
   `(0,20,30)` maximized the triangle by spanning the whole molecule, but atom 20 is
   **4 rotatable bonds** from the root; it trapped in a wrong ring rotamer 6.7 A from
   its reference, giving a strained 3.3 A pose (positive affinity). NOT fixable by more
   search (exh 1->16 identical) or lower/higher k. The rigid-core triad `(2,8,27)`
   (amide + two adjacent phenyl rings, <=2 rotatable bonds apart) rescued all seeds to
   ~0.7 A with all anchors satisfied. Judge rigidity by bond-path distance between
   anchors, not local aromaticity.

3. **Reliability beats single-atom.** Single-atom: ~0.3 A when it works but full 12 A
   failures on some seeds (high variance). Rigid 3-atom: ~0.7 A on every seed, zero
   failures. Trades best-case precision for eliminating catastrophic flips.

## Parameter sweeps (rigid triad 2,8,27; seed 1; exhaustiveness 1)

Tolerance sweep (k=10):

| tol | RMSD | affinity | anchor_dist |
|-----|------|----------|-------------|
| 0.5 | 0.710 | −11.02 | 0.47 / 0.57 / 0.63 |
| 0.2 | 0.769 | −10.40 | 0.47 / 0.67 / 0.59 |
| 0.1 | 0.773 | −10.18 | 0.49 / 0.70 / 0.58 |

Force-constant sweep (tol=0.5):

| k | RMSD | affinity | anchor_dist |
|-----|------|----------|-------------|
| 10 | 0.710 | −11.02 | 0.47 / 0.57 / 0.63 |
| 25 | 0.836 | −9.97 | 0.49 / 0.68 / 0.70 |
| 50 | 0.910 | −9.29 | 0.51 / 0.74 / 0.72 |
| 100 | 0.946 | −8.39 | 0.55 / 0.78 / 0.74 |

Exhaustiveness sweep (tol=0.5, k=10): 0.71 A at exh 1, 4, 8 — unchanged.

**Interpretation:** the ~0.7 A result is a **stable equilibrium** between the anchors
and the pocket, insensitive to tol, k, and exhaustiveness. Tightening tol does not pull
closer (anchors already rest outside tol). Raising k only adds strain (RMSD slightly up,
affinity degraded) because it fights the pocket's own energy minimum. Reported affinity
stays clean and honestly reflects strain.

**Recommended defaults for scaffold tethering:** `tol ~= 0.5` (the global default 2.0 is
too loose for scaffolds), moderate `k ~= 10`. Do not over-tighten tol or over-crank k.

## Files
- Scaffold tether file used: `validation/scaffold_3atom.tether` (the initial spanning
  triad; kept as the cautionary example). The recommended rigid triad is `(2,8,27)`
  shown above.
