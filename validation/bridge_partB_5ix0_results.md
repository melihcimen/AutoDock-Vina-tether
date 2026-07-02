# FitDock-Vina Bridge — Part B, First Real Test (5ix0, easy case)

First end-to-end test of the bridge using REAL FitDock output (not a
stand-in), on FitDock's own bundled example: template 5iwg -> query 5ix0
(PDB entry 5ix0, ligand 6EZ).

## Ground-truth verification

- FitDock's bundled query protein file is in the exact same coordinate frame
  as the freshly-fetched RCSB `5ix0.pdb` (CA atoms matched to file precision
  -- no re-alignment needed).
- FitDock's query ligand MOL2 has identical element composition (20C, 1F,
  2N, 2O) to PDB 5ix0's deposited ligand `6EZ`, and matches its shape via
  symmetry-aware superposition (`obrms -m`) to 0.14 A across all 3
  crystallographic copies (A/B/C) -- confirms same compound.
- `6EZ` chain A (residue 404) is bound directly in the query protein's
  chain-A pocket (2.79 A min protein-ligand distance) -- the correct
  ground-truth reference, prepared as `crystal_ligand.pdbqt` (28 atoms,
  TORSDOF 4).
- Note: the query ligand's OWN raw coordinates are unrelated to the protein
  frame by design -- standard cross-docking benchmark setup where the query
  pose is meant to be unknown before docking; FitDock's job is to place it.

## Results

| method | RMSD to true crystal (6EZ/A) |
|--------|-------------------------------|
| FitDock alone (no Vina) | 0.849 A |
| Bridge (local_only + self-tether from FitDock pose) | 0.849 A |
| Fallback (global_search + self-tether, best of 4 poses) | 0.847 A |

## Interpretation

FitDock's own alignment was already excellent (0.85 A -- deep in the crystal
basin), consistent with this being a favorable, high-confidence example
(0.912 ligand similarity, 1.0 pocket similarity, 0.09 A pocket RMSD per
FitDock's own report). The bridge neither helped nor hurt in any meaningful
way (0.849 -> 0.849): with the self-referential tether, the anchor atoms
start at exactly zero distance from their own reference (FitDock's own
placement), so the flat-bottom penalty contributes nothing unless Vina's
local relaxation tries to move them >0.5 A -- which it didn't, because there
was essentially nothing to fix.

This is a clean NON-DEGRADATION confirmation on real FitDock output, not a
demonstration of added value -- expected for an easy case, and diagnostic
rather than conclusive. The interesting test of the bridge's value (does it
rescue an imperfect FitDock alignment) requires a query where FitDock's own
alignment lands meaningfully off-crystal. That is the next test.

## Implementation notes (adapter)

`fitdock_to_pdbqt()` is now implemented for real (obabel MOL2->PDBQT
conversion). Its coordinate-preservation check was initially wrong: a first
attempt compared atoms POSITIONALLY and produced a false failure, because
obabel -- like FitDock itself -- does NOT preserve atom order during
conversion (though it does preserve the full coordinate set exactly). Fixed
to an order-independent greedy nearest-match verification. This reinforces
the fitdock-recon finding: never trust file order anywhere in this pipeline,
including obabel's own format conversions.

`bridge_refine()` now takes decoupled `tether_reference_path` (self-
referential for real FitDock use -- pass the same path as the aligned pose)
and `eval_reference_path` (ground truth, used only for RMSD scoring, never
seen by the tether).

## Files
FitDock binary/archive and the 5ix0 working files are NOT committed
(FitDock's license restricts redistribution to academic use; RCSB files are
regeneratable via `curl https://files.rcsb.org/download/5ix0.pdb`). This
document is the durable record of this test.
