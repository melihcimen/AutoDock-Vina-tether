# 1t46 tether-benchmark pilot (c-Kit + imatinib, ligand STI)

Pilot of the automated Astex tether-benchmark pipeline (obabel prep + health check).

## Files
- `receptor.pdbqt` — protein (chain A), obabel `-xr -p 7.4` (rigid, H at pH 7.4)
- `ligand.pdbqt` — crystal STI ligand, obabel `-h` (torsion tree, TORSDOF 6); docking input AND RMSD reference
- `box.json` — original anisotropic box (center + size); gave a valid exh-1 failure regime and passed the exh-8 health check (0.42 A)
- `vina_atoms.txt` — the "Tether added" lines from a k=0 all-atom dummy-tether pass = the map from **Vina's internal atom index -> current (crystal) coordinate**
- `scaffold_fixed.tether` — CORRECT rigid non-collinear triad `(8, 11, 22)` in **Vina index order**; rescued all failure seeds to ~0.42 A
- `scaffold_auto_FILEORDER_BUGGY.tether` — the WRONG triad built from PDBQT file line-order; kept as a cautionary example

## CRITICAL lesson from this pilot
**OpenBabel's PDBQT ATOM line order is a permutation of Vina's internal `--tether_atom` index** (27/39 atoms differed here). Building tether files from PDBQT line-order tethers the wrong atoms -> deterministic trap (stuck anchors, positive affinity, "inf" RMSD).

**Fix:** harvest the correct per-atom coordinates in Vina's index order by running a k=0 all-atom dummy tether and parsing the `Tether added: atom i at current coords (x,y,z)` lines. Always generate tether files from that map, never from PDBQT line order. (1iep escaped this because its ADFR/MGLTools prep happened to match Vina's order.)

Full context in project memory: benchmark-pipeline-findings.
