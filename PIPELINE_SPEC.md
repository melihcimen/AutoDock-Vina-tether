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
Either (a) supply a known reference pose for a cluster member, or (b) derive one by docking. At database
scale there is no crystal, so (b) is the real case, and **template quality gates the whole cluster** —
the tether transfers the template's pose to every analog, so success ≈ (one template within ~1.2 Å).

**Use (a) whenever you can.** VS5 and VS6 tested (b) on 9–11 discriminating clusters and the honest
finding is that **no engine-computable rule reliably selects a good template from blind docking**:

| rule | what it measures | success (9 clusters) |
|---|---|---|
| min median Kabsch scaffold residual (VS4/VS5) | shape agreement, **position-blind** | 1/9 |
| best affinity | score only | 3/9 |
| **cross-docking consensus** (VS6, position-aware) | how many independently-docked members put the rigid core in the **same absolute position** (in-place RMSD, no superposition) | **3/9** |
| consensus ∩ affinity combination | both | 3/9 |

Position-awareness is a genuine improvement (3× the position-blind residual, confirming that a Kabsch
residual discards the thing that matters), but ~50% at best even when a good candidate exists, and
consensus and affinity succeed on *disjoint* clusters. A concrete failure mode: several members can
independently dock to the **same wrong** pose and outvote the correct ones — consensus measures
reproducibility, and docking bias is reproducible. **So: template transfer requires a known or
externally supplied reference pose; treat any derived template as unvalidated.**
- If you must derive one: blind-dock K≈8 members, compute the consensus score (engine-native — a
  `--prepare_batch` with **ref == analog** emits `<id>_ref.txt` = that pose's rigid-core coordinates in
  the absolute receptor frame; compare those coordinate sets in place), and **check the result**. A
  template within ~1.2 Å transfers to 78–100% of the cluster; beyond ~2.4 Å the tether will not even
  resolve at the default 0.3 Å guard (an early, useful failure signal).
- Round-trip the chosen docked pose to a clean mol2 for STEP 3 (see STEP 4, `mk_export`).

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
- **Use the RIGID sub-core scaffold (`--rigid_core`).** A full Bemis-Murcko core can include flexible
  linkers (e.g. a cyclohexylmethyl-oxy). A docked template's linker conformation differs from the
  analogs', so aligning over the full core leaves a ~1 Å residual that trips `--tether_reference`
  resolution. `vina --cluster_ligands --rigid_core --core_dir cores/` emits
  `cluster_<id>_rigidcore.mol2` (largest connected aromatic/sp2 component, sp3 linkers dropped); pass it
  as `--scaffold_mol2`. On cdk2 the residual drops 0.97 → 0.15 Å, resolves at the default 0.3 Å, and the
  realistic arm goes 0/9 → 7/9. (`--tether_resolve_tol`, default 0.3 Å, also exposes the radius.) When a
  cluster's core has no flexible linker the rigid core equals the full core (a no-op, recorded).

### STEP 4 — ligand prep (user, the ONE Meeko exception)
```
mk_prepare_ligand.py -i <dir>/<id>.sdf -o <dir>/<id>.pdbqt       # Meeko, per member, OUTSIDE vina
```
The engine emits mol2; the user converts to pdbqt with Meeko and feeds pdbqt back to vina. This is the
only Python in the whole workflow and it is not part of the pipeline.
- **Prep from SDF, not the `ar`-bond mol2.** Meeko (RDKit) cannot kekulize the aromatic-bond mol2 that
  `--prepare_batch` emits; prep each ligand from its **SDF** (explicit Kekulé bonds). obabel is a valid
  fallback (it preserves heavy-atom geometry to 0.0005 Å — identical to Meeko).
- **Template pose → clean mol2 (STEP 2→3):** when the template comes from docking, round-trip its pose
  with `mk_export.py -s tmpl.sdf docked.pdbqt` then `obabel tmpl.sdf -O tmpl.mol2` — Meeko carries the
  bond template, so the mol2 has correct connectivity (a bondless-pdbqt→mol2 perception does not).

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

**Tethered GPU screen (CUDA):** the same tethered screen on GPU pairs by stem via `--ref_dir`, with a
CSV table and resumability at CPU `--screen` parity:
```
Vina-GPU-2-1-CUDA --receptor rec.pdbqt --ligand_directory <dir> --ref_dir <dir> \
     --output_directory <docked/> --out_table results.csv --thread 8000 \
     --center_x .. [box] --tether_k 10 --tether_tol 0.5 --rilc_bfgs 0
```
Each ligand's tether resolves against its own input pose and rides that model's device tether table.
Validated equal to the CPU `--screen` tethered result within float noise; tethered throughput ≈ 1.8
s/lig at ~1.6× grid/kernel reuse (the tether adds negligible cost).
- **`--out_table`** appends `id,tethered,affinity,num_modes,status` per docked ligand (append mode, so a
  resumed run extends the table).
- **Resumable:** a ligand whose `<stem>_out.pdbqt` already exists in the output directory is skipped
  (`Resuming: N ligand(s) already docked, skipped`) — a ~50 h/100k screen restarts cheaply. Skipped
  outputs are byte-identical; re-docked ones match within Monte-Carlo noise (the search is stochastic).
- **Per-ligand failure isolation:** the CUDA path batches all models into `ms[]` before docking, so a bad
  ligand is contained in the *build* loop — a parse failure **or** a tether-resolve failure (input pose
  with no atom within 0.3 Å of a reference coordinate) is caught, the half-added model dropped to keep
  `ms[]`/`out_names` in lock-step, and the ligand skipped. One bad ligand never aborts the batch.

*Build note (host upgraded to system gcc 15 / Boost 1.90):* nvcc's host compiler must stay conda gcc 13.4
(nvcc 12.6 caps at gcc 13); the `Vina-CUDA_v1.1/Makefile` isolates Boost headers from system glibc, drops
the now-header-only `-lboost_system`, and forces the conda runtime `libstdc++.so.6` (for
`__cxa_call_terminate@CXXABI_1.3.15`). Recipe unchanged: `source cuda_env.sh; make source
OPTION="-arch=sm_89 -Xcompiler -w -DBOOST_TIMER_ENABLE_DEPRECATED"`.

**Tethered OpenCL screen (native Linux).** Since the host moved from WSL to native Ubuntu — which ships
an NVIDIA OpenCL runtime, unlike WSL — the OpenCL engine builds and runs **natively**, and carries the
same `--ref_dir` / `--out_table` / resumability / per-ligand failure isolation:
```
AutoDock-Vina-GPU-2-1 --receptor rec.pdbqt --ligand_directory <dir> --ref_dir <dir> \
     --output_directory <docked/> --out_table results.csv --thread 8000 --center_x .. [box] \
     --tether_k 10 --tether_tol 0.5
```
Build (the upstream Makefile carries the original author's paths and a Boost source tree):
```
make source WORK_DIR=<repo>/AutoDock-Vina-GPU-2.1 BOOST_INC_PATH=-I/usr/include \
     OPENCL_INC_PATH=-I/usr/include LIB_PATH=-L/usr/lib/x86_64-linux-gnu \
     LIB1="-lboost_program_options -lboost_filesystem -lboost_thread -lOpenCL" \
     SRC="./lib/*.cpp ./OpenCL/src/wrapcl.cpp" DOCKING_BOX_SIZE=-DMEDIUM_BOX
```
(drop the header-only `-lboost_system`; link `-lboost_thread` rather than compiling Boost's thread
sources). Validated natively against CPU and CUDA: `--cluster_ligands --rigid_core` and
`--prepare_batch` outputs are **byte-identical** across all three engines, and a tethered 2r3f dock
recovers the reference pose at 0.710 Å (CPU 0.675 / CUDA 0.746).

### Chemistry toolchain (external, C++ except Meeko)
`obabel`/`obrms` (Open Babel 3.1.0), RDKit, Meeko and spyrmsd live in a userspace conda env
`/home/melih/vs6env` (Python 3.11 — system Python 3.14 has no RDKit wheels). `obrms` is heavy-atom and
**in-place by default**; it agrees with spyrmsd to ~1e-5 Å.

## File formats
- `db.mol2`: concatenated `@<TRIPOS>MOLECULE` blocks; each molecule's `mol_name` line is its id.
- `clusters.txt`: `# cluster <id> size <n> core_atoms <k> rigid <0/1> sig <signature>` then
  `member <ligand_id>` lines, then a `core_idx <space-separated core atom indices of member 0>` line.
- `<id>_ref.txt`: the existing `--tether_reference` format (`x y z [tol]` per scaffold atom).

## Honest limitation (no Python workaround)
In-engine SMILES parsing (2D→3D embedding) is a large, error-prone job in C++ (ring perception +
stereo + a force-field embed) and is out of scope; the pipeline therefore requires **3D mol2/sdf**
input and does NOT smuggle in RDKit to convert SMILES. Stated openly per the advisor's rule.
