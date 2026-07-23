# VS1 — engine-native, zero-Python scaffold-clustered tether screening pipeline

Every docking/prep/cluster step is a **Vina C++ subcommand** or an allowed C++ tool. **No Python, no
RDKit, no orchestration script anywhere in the pipeline.** The single Python exception is Meeko, used
ONLY by the user as a manual `mol2 → pdbqt` conversion *outside* the pipeline (STEP 4). obabel (C++)
is allowed for receptor prep.

## Flow

### STEP 1 — cluster the database by shared rigid scaffold (NEW C++ subcommand)
```
vina --cluster_ligands --database <db.mol2> --out_clusters clusters.txt \
     [--core_dir cores/] [--min_core 3 --max_core 64 --sim 1.0] [--cluster_strict]
```
- Input: a multi-molecule Tripos **mol2** (3D, with explicit bonds + aromaticity). SMILES is NOT
  parsed in-engine (see "Honest limitation"); 3D mol2/sdf is required.
- In C++ (reusing `mol2`, `subgraph_match`): read each molecule, perceive rings, reduce to a
  Bemis-Murcko core (ring systems + linkers) by iterative pruning of terminal atoms, signature-bucket
  the cores, and confirm each bucket with the VF2 matcher (`find_subgraph_matches`, a full-core
  isomorphism). `--sim < 1.0` enables an optional near-scaffold merge (shared atoms / larger core,
  via `max_partial_match`); `--min_core`/`--max_core` bound the core atom count; `--cluster_strict`
  also requires bond order/aromatic to agree.
- Output `clusters.txt`: one block per cluster — `# cluster <id> size <n> core_atoms <k> rings <r>
  rigid <0/1> sig <signature>`, then `member <id>` lines, then a `core_idx <repr> : <orig mol2 atom
  ids>` line. Un-clusterable ligands are listed as `singleton <id> : <reason>` (acyclic, or core out
  of [min,max]). The console prints the cluster-size distribution. With `--core_dir`, each
  multi-member cluster's representative core is also written as `cluster_<id>_core.mol2`, directly
  usable as STEP 3's `--scaffold_mol2`.
- Default `--sim 1.0` (exact isomorphism) is the reliable mode: it never merges distinct scaffolds.
  Lowering `--sim` trades purity for consolidation of near-scaffolds (see VS_PIPELINE_RESULTS.md).

### STEP 2 — pick a template per cluster (user)
Either (a) supply a known reference pose for a cluster member, or (b) blind-dock one representative
member with plain `vina` and use its best pose as the template. Both are documented; nothing here is a
script.

### STEP 3 — batch scaffold alignment (NEW `--prepare_tether --prepare_batch`, C++)
```
vina --prepare_tether --prepare_batch --ref <template.mol2> --analogs <members.mol2> \
     --scaffold_mol2 <cluster_<id>_core.mol2 | --scaffold_smarts <core>>  --out_dir <dir>
```
- Loops the same single-pair alignment math over every member of the cluster, emitting per member an
  aligned `<id>.mol2` and a `<id>_ref.txt` (the template scaffold coords for `--tether_reference`). A
  per-member match/align failure is recorded and skipped — the batch never aborts. One `vina`
  invocation for the whole cluster. (`--prepare_batch` is named to avoid colliding with the existing
  docking `--batch` option; the scaffold can be the `--core_dir` mol2 emitted by STEP 1.)

### STEP 4 — ligand prep (user, the ONE Meeko exception)
```
mk_prepare_ligand.py -i <dir>/<id>.mol2 -o <dir>/<id>.pdbqt      # Meeko, per member, OUTSIDE vina
```
The engine emits mol2; the user converts to pdbqt with Meeko (or any tool) and feeds pdbqt back to
vina. This is the only Python in the whole workflow and it is not part of the pipeline.

### STEP 5 — tethered screen of the whole cluster (NEW `--screen`, C++)
```
vina --screen --receptor rec.pdbqt --ligand_dir <dir> --ref_dir <dir> \
     --center_x .. --center_y .. --center_z .. --size_x .. --size_y .. --size_z .. \
     --tether_k 10 --tether_tol 0.5 [--dihedral_tether_dir <dir>] \
     --out_dir <docked/> --out_table results.csv [--exhaustiveness E --seed S]
```
- Builds the receptor grid **once** and docks every `*.pdbqt` in `--ligand_dir`, pairing each ligand
  by filename stem with `--ref_dir/<stem>_ref.txt` (missing ref → blind-dock that ligand, flagged) and
  optionally `--dihedral_tether_dir/<stem>.txt`. Writes `<stem>_docked.pdbqt` and appends a CSV row
  (`id,tethered,affinity,num_modes,status,seconds`).
- **Robust**: a per-ligand parse / tether-resolve / dock failure is recorded (`status`) and skipped —
  one bad ligand never aborts the screen. **Resumable**: a ligand whose `<stem>_docked.pdbqt` already
  exists is skipped, so an interrupted screen restarts cheaply.
- Single-ligand equivalent (same seed) for one member — identical to a `--screen` row:
```
vina --receptor rec.pdbqt --ligand <dir>/<id>.pdbqt --tether_reference <dir>/<id>_ref.txt \
     --tether_k 10 --tether_tol 0.5 [--dihedral_tether_file ...] --out <id>_docked.pdbqt
```
`--screen` replaces the earlier shell-`for`-loop as the engine-native batch dock method — no Python,
no shell orchestration. Grid-reuse is throughput-neutral on CPU (Monte-Carlo search dominates) but is
the real win on GPU, whose native `--ligand_directory` screening already amortizes grid + kernel setup.

## File formats
- `db.mol2`: concatenated `@<TRIPOS>MOLECULE` blocks; each molecule's `mol_name` line is its id.
- `clusters.txt`: `# cluster <id> size <n> core_atoms <k> rigid <0/1> sig <signature>` then
  `member <ligand_id>` lines, then a `core_idx <space-separated core atom indices of member 0>` line.
- `<id>_ref.txt`: the existing `--tether_reference` format (`x y z [tol]` per scaffold atom).

## Honest limitation (no Python workaround)
In-engine SMILES parsing (2D→3D embedding) is a large, error-prone job in C++ (ring perception +
stereo + a force-field embed) and is out of scope; the pipeline therefore requires **3D mol2/sdf**
input and does NOT smuggle in RDKit to convert SMILES. Stated openly per the advisor's rule.
