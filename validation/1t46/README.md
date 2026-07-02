# 1t46 tether-benchmark pilot (c-Kit + imatinib, ligand STI)

Pilot of the automated Astex tether-benchmark pipeline (obabel prep + health check).

## Files
- `receptor.pdbqt` — protein (chain A), obabel `-xr -p 7.4` (rigid, H at pH 7.4)
- `ligand.pdbqt` — crystal STI ligand, obabel `-h` (torsion tree, TORSDOF 6); docking input AND RMSD reference
- `box.json` — original anisotropic box (center + size) from the pilot; gave a valid exh-1 failure regime and passed the exh-8 health check (0.42 A)
- `box_cubic.json` — the FINALIZED box rule (cubic, extent+8 = size 25.2, see `validation/box_heuristic_results.md`); used for the full 10-seed survey and gives an even stronger failure regime (8/10 vs the anisotropic box's 2/3) — see `seed_survey_results.md`
- `vina_atoms.txt` — the "Tether added" lines from a k=0 all-atom dummy-tether pass = the map from **Vina's internal atom index -> current (crystal) coordinate**
- `scaffold_fixed.tether` — CORRECT rigid non-collinear triad `(8, 11, 22)` in **Vina index order**; rescued all failure seeds
- `scaffold_auto_FILEORDER_BUGGY.tether` — the WRONG triad built from PDBQT file line-order; kept as a cautionary example
- `seed_survey_results.md` — full 10-seed survey (8/10 fail, 8/8 rescued)

## CRITICAL lesson from this pilot
**PDBQT ATOM line order is a permutation of Vina's internal `--tether_atom` index** (27/39 atoms differed here). Building tether files from PDBQT line-order tethers the wrong atoms -> deterministic trap (stuck anchors, positive affinity, "inf" RMSD). CORRECTION: this was initially thought to be OpenBabel-specific, but a later check found 1iep's own PDBQT has the same permutation (24/40 atoms) — it is a general Vina behavior, not a prep-tool quirk. See project memory `benchmark-pipeline-findings`.

**Fix:** harvest the correct per-atom coordinates in Vina's index order by running a k=0 all-atom dummy tether and parsing the `Tether added: atom i at current coords (x,y,z)` lines. Always generate tether files from that map, never from PDBQT line order.

Full context in project memory: benchmark-pipeline-findings.
