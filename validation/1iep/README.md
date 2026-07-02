# 1iep tether-benchmark structure (Abl kinase, ligand STI/imatinib)

Unlike the other structures under `validation/`, 1iep's receptor and ligand
PDBQT are NOT duplicated here -- they live at
`example/basic_docking/solution/1iep_receptor.pdbqt` and
`example/basic_docking/solution/1iep_ligand.pdbqt` (the repo's original
basic-docking example, used as the very first tether-feature validation
target). This directory holds only the pipeline-generated box and tether
files, produced against those existing PDBQTs so the whole benchmark uses a
consistent per-structure layout.

- `box.json` -- cubic box from `compute_box.py`: center (15.190, 53.903, 16.917),
  size 24.7 (longest ligand extent 16.739 + padding 8), the finalized rule
  from `validation/box_heuristic_results.md`.
- `scaffold.tether` -- rigid non-collinear triad from `pick_scaffold_tether.py`,
  Vina indices (4, 12, 29), area 14.32 A^2.
- `seed_survey_results.md` -- full 10-seed survey (this directory).

See `validation/seed_survey_all5_results.md` for the combined cross-structure
summary.
