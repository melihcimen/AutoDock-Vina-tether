# 1s19 tether-benchmark structure (vitamin D receptor, ligand MC9/calcipotriol)

Prepared via the hardened pipeline (`validation/pipeline/run_astex_structure.py`).
Added as part of the non-imatinib diversification pass (see
`validation/nonimatinib_extension_results.md`).

- Ligand: MC9 (calcipotriol, a vitamin D3 secosteroid analog), chain A, 30 heavy atoms
- Screen: single chain (A), no metal found, min ligand-protein distance 2.74 A (pass)
- Box: center (11.050, 22.604, 34.280), cubic size 21.5 (extent 13.51 + 8)
- Health check (exh8, seeds 1,2,3): RMSD 0.547, 0.553, 0.590 -- PASS
- Tether triad (Vina indices): (4, 15, 25), area 24.88 A^2

## Full 10-seed survey (exhaustiveness 1) -- see `seed_survey_results.md`

**Genuine failure regime found: 1/10 seeds fail** (seed 7, RMSD 9.40 A --
independently confirmed as a real flip via a root-atom displacement check,
not a symmetry-labeling artifact; see the RMSD methodology note below).
**Rescued 1/1** to 0.47 A. Non-degradation held 3/3.

## RMSD methodology caveat (important, applies project-wide)

For seed 7's stock (failing) pose, symmetry-aware `obrms -m` reported 1.58 A
while naive (no `-m`) `obrms` reported 9.40 A for the SAME pose. The naive
number is the correct one here. An independent, atom-order-independent check
(the ROOT atom's Cartesian displacement, which needs no atom correspondence
at all) showed a 6.55 A displacement -- confirming a genuine molecular flip,
not a mislabeling. `-m`'s automorphism search appears to have been
over-permissive on calcipotriol's flexible, pseudo-symmetric side chain,
finding a numerically low but chemically spurious atom correspondence.
**Lesson: symmetry-aware RMSD is not universally "more correct" -- for
flexible/pseudo-symmetric ligands, cross-check it against an independent
geometric measure (root-atom or centroid displacement) before trusting it.**
Full details in `validation/nonimatinib_extension_results.md` and the
`rmsd-methodology-caveat` project memory.
