# AutoDock Vina with scaffold restraints

[![build](https://github.com/melihcimen/AutoDock-Vina-tether/actions/workflows/tether-ci.yml/badge.svg?branch=vs-screen)](https://github.com/melihcimen/AutoDock-Vina-tether/actions/workflows/tether-ci.yml)

A fork of AutoDock Vina that can keep a shared chemical core (scaffold) near known 3D reference coordinates while letting the rest of the molecule dock normally.

In drug discovery, chemists often know how one compound binds to a target protein (from X-ray crystallography or Cryo-EM) and then test many **analogs** that keep the same core ring system while changing the side groups (R-groups). Standard ("blind") docking ignores that known pose and searches the entire binding box from scratch for every analog. This fork adds a smooth flat-bottom restraint so the shared scaffold stays near the template position, while new side groups remain free to search.

![Blind docking vs. scaffold-tethered docking](docs/media/blind_vs_tethered.gif)

> [!IMPORTANT]
> Several benchmark numbers in this repository are conditional or negative. Read [`benchmark/HEADLINE.md`](benchmark/HEADLINE.md) before quoting any number: it lists the conditions under which every result was measured, along with every earlier claim that was withdrawn and why.

## How the restraint works

Instead of locking atoms in place rigidly (which breaks gradient-based optimization) or using a simple harmonic spring (which penalizes small natural shifts of 0.2–0.4 Å between analogs), the engine adds a **flat-bottom quadratic penalty** to the score that Vina's BFGS optimizer already minimizes.

For selected **atom positions** (position tether):

```math
E_{\mathrm{pos}} = \sum_{i} k \cdot \max\left(0,\; \|\mathbf{r}_i - \mathbf{r}_{\mathrm{ref},i}\| - \mathrm{tol}\right)^2
```

For selected **rotatable bonds** (dihedral / torsion-angle tether, wrapped periodically across $\pm 180^\circ$):

```math
E_{\mathrm{dih}} = \sum_{j} k_{\mathrm{dih}} \cdot \max\left(0,\; \left|\mathrm{wrap}(\theta_j - \theta_{\mathrm{ref},j})\right| - \mathrm{tol}_{\mathrm{dih}}\right)^2
```

![Flat-bottom quadratic restraint curve and spring model](docs/media/flat_bottom_potential.gif)

What this means in practice:
- Inside the tolerance radius (`--tether_tol`, default `0.5 Å` or `10°`), the penalty and force are both zero, so the core moves freely under Vina's scoring function.
- Outside the tolerance radius, energy rises smoothly and quadratically, so BFGS pulls the core back without numerical jumps.
- No Monte Carlo search operator is replaced. Setting `--tether_k 0` turns the restraint off with no other change in behavior.
- Reported affinities (`REMARK VINA RESULT`) are always scored **without** the tether penalty. Per-atom deviations, violation counts, and total penalty are written separately in `REMARK TETHER DEV` lines so you can check whether a pose actually satisfied the anchors.

## Workflow and sibling GPU repositories

This repository is the CPU reference engine and main entry point. The same restraint math, C++ scaffold-preparation tools, flags, and defaults are ported to two GPU repositories (`test/flag_parity.sh` verifies flag parity across all three):

| Repository | Engine | Hardware | Notes |
| :--- | :--- | :--- | :--- |
| **[AutoDock-Vina-tether](https://github.com/melihcimen/AutoDock-Vina-tether)** *(this repo)* | CPU (C++14) | Multi-core CPU | Reference implementation, 9 unit tests, benchmark kit, `make_tether_file.py` |
| **[Vina-GPU-2.1-tether](https://github.com/melihcimen/Vina-GPU-2.1-tether)** | OpenCL | NVIDIA / AMD / Intel GPU | OpenCL port of `AutoDock-Vina-GPU-2.1`, batch `--ref_dir` screening |
| **[Vina-CUDA-tether](https://github.com/melihcimen/Vina-CUDA-tether)** | CUDA | NVIDIA GPU | CUDA port of `Vina-CUDA_v1.1`, includes upstream shared-memory race fix |

Typical end-to-end workflow:

```mermaid
flowchart LR
    A["1. Cluster analogs (--cluster_ligands)"] --> B["2. Pick known template (X-ray / Cryo-EM)"]
    B --> C["3. Match & align core (--prepare_tether)"]
    C --> D["4. Prepare PDBQT (Meeko / make_tether_file.py)"]
    D --> E["5. Tethered docking (CPU / OpenCL / CUDA)"]
    E --> F["6. Check clean score & REMARK TETHER DEV"]
```

## When to use (and when not to use)

Tethering assumes that the new analog binds in the **same orientation** as the template inside a **rigid pocket**.

| Situation | Recommendation | Reason |
| :--- | :--- | :--- |
| Congeneric series with a known X-ray / Cryo-EM template | **Good fit** | Keeps the shared rigid core aligned while side groups explore freely. |
| Fragment-to-lead growing from a crystal fragment | **Good fit** | Anchors the small core while elaborations are docked (tune `--tether_tol` if the core shifts slightly). |
| Preparing consistent poses for FEP or 3D-QSAR | **Good fit** | Reduces seed-to-seed pose spread across analogs. |
| Prospective 3D conformers generated from SMILES | **Use with care** | Internal geometry differences often exceed `--tether_resolve_tol 0.3 Å`. Use `make_tether_file.py` with `--tether_file`, and check ring puckers (Vina keeps rings rigid). |
| Binding-mode flips (same core, rotated pose) | **Do not use** | If substituents flip the scaffold in the pocket, tethering forces the ligand into the wrong pose. |
| Unvalidated blind-docked templates | **Do not use** | Reusing an unverified blind pose simply copies blind errors across the series. |
| Large induced-fit pocket changes or diverse HTVS libraries | **Do not use** | The receptor stays rigid and diverse scaffolds share no common binding mode. |

The 3D comparison below illustrates both cases on real RCSB PDB X-ray structures (docked from SMILES-generated 3D conformers): on the left (`BRD4`, PDB `3MXF` / JQ1), the binding mode is conserved and tethering recovers the crystal pose (`0.47 Å` vs. `7.14 Å` blind); on the right (`CDK2`, PDB `2A4L` / Roscovitine), the purine core actually flips in the crystal, so forcing the `1H1Q` template anchors pulls the ligand away from its true pose (`5.55 Å`).

![3D X-ray pose comparison showing conserved binding mode vs flipped binding mode](docs/media/crystal_3d_overlay.gif)

## What was added

Everything stock AutoDock Vina can do still works unchanged (upstream docs: [autodock-vina.readthedocs.io](https://autodock-vina.readthedocs.io/)). See [`CHANGES.md`](CHANGES.md) for the exact list of added and modified files.

| Feature | Where |
| :--- | :--- |
| Position tether on scaffold atoms | `src/lib/tether.cpp`, flags `--tether_reference`, `--tether_file`, `--tether_k`, `--tether_tol` |
| Torsion-angle tether | `src/lib/dihedral_tether.cpp`, flags `--dihedral_tether_file`, `--dihedral_tether_k`, `--dihedral_tether_tol` |
| Scaffold prep: subgraph match, Kabsch alignment, anchor file | `src/lib/prepare_tether.cpp`, flag `--prepare_tether` with `--ref`, `--analog`, `--scaffold_mol2` or `--scaffold_smarts` |
| Batch prep for a whole series | flag `--prepare_batch` with `--analogs` and `--out_dir` |
| Rigid-core reduction of a scaffold | `src/lib/cluster.cpp`, flag `--rigid_core` |
| Congeneric-series clusterer in C++ | `src/lib/cluster.cpp`, flags `--cluster_ligands`, `--sim`, `--out_clusters`, `--core_dir` |
| Anchor-to-atom resolution with a refusal guard | `src/lib/vina.cpp`, flags `--tether_resolve_tol` (default `0.3 Å`), `--tether_ambiguity_tol` (default `0.5 Å`) |
| Strict matching that leaves doubtful atoms unmatched | flag `--scaffold_strict` |
| Atom-indexed anchors written at prep time | `prepare_tether` writes `<id>_match.txt`; [`benchmark/make_tether_file.py`](benchmark/make_tether_file.py) converts it safely to `--tether_file` |
| Graph matching, SMARTS front end, mol2 I/O, Kabsch | `src/lib/subgraph_match.cpp`, `smarts.cpp`, `mol2.cpp`, `kabsch.cpp` |
| Nine unit tests and a three-layer test runner | `src/lib/*_test.cpp`, `test/run_tests.sh`; see [`TESTING.md`](TESTING.md) |
| Benchmark kit, result CSVs, findings ledger | `benchmark/`; see [`benchmark/BENCHMARK.md`](benchmark/BENCHMARK.md) |

## Build and tests

CPU engine on Linux:

```bash
git clone https://github.com/melihcimen/AutoDock-Vina-tether.git
cd AutoDock-Vina-tether/build/linux/release
make -j8
./vina --version
```

Toolchain tested here: `g++ 15.2.0`, Boost `1.90` (`thread`, `serialization`, `filesystem`, `program_options`), GNU Make `4.4.1`, Ubuntu Linux.

Run the test suite:

```bash
bash test/run_tests.sh           # Unit tests + cross-engine flag parity (no GPU needed)
bash test/run_tests.sh --engines # Also runs determinism, regression, and E4 index checks
```

See [`TESTING.md`](TESTING.md) for details on what each test layer covers and skips. Build instructions for the GPU ports are in [`Vina-GPU-2.1-tether`](https://github.com/melihcimen/Vina-GPU-2.1-tether) and [`Vina-CUDA-tether`](https://github.com/melihcimen/Vina-CUDA-tether).

## Worked example

One template whose pose is known, one analog to dock, two steps:

```bash
# 1. Match the scaffold, align the analog onto the template, and write anchor coordinates
vina --prepare_tether --ref template.mol2 --analog analog.mol2 \
     --scaffold_mol2 core.mol2 --out_ligand aligned.mol2 --out_ref analog_ref.txt

# 2. Convert aligned.mol2 to PDBQT with Meeko and dock with restraints
obabel aligned.mol2 -O aligned.sdf
mk_prepare_ligand.py -i aligned.sdf -o aligned.pdbqt
vina --receptor receptor.pdbqt --ligand aligned.pdbqt --out docked.pdbqt \
     --center_x -2.896 --center_y 11.765 --center_z -9.112 \
     --size_x 17.143 --size_y 17.143 --size_z 17.143 \
     --tether_reference analog_ref.txt --tether_k 5 --tether_tol 0.5 \
     --exhaustiveness 16 --seed 42 --cpu 8
```

Step 1 prints the match summary and alignment residual, and writes `aligned.mol2`, `analog_ref.txt`, and `analog_ref_match.txt`:

```text
scaffold  : core.mol2 (11 heavy atoms) (11 query atoms)
analog matches   : 1 (using match #1, lowest RMSD)
scaffold RMSD after alignment: 0.0345 A
wrote aligned analog   -> aligned.mol2
wrote reference coords -> analog_ref.txt (11 atoms)
```

In this example from [PLBenchmark](https://github.com/openforcefield/protein-ligand-benchmark) (staged with [`benchmark/stage_plb.sh`](benchmark/stage_plb.sh)), Step 2 applies 11 anchors and returns a top pose at `0.591 Å` RMSD (`-8.860 kcal/mol`), compared to `5.903 Å` without tethering on the same box and seed. This is a single illustrative case rather than a benchmark rate, and PLBenchmark's reference poses are themselves core-restrained Glide SP poses (see [Limitation 1](#limitations-and-negative-results)).

## A trap in `--tether_file`

> [!WARNING]
> Do not write `--tether_file` atom indices by counting `ATOM` lines in a PDBQT file.

`--tether_file` takes `atom x y z tol`, where `atom` indexes Vina's internal **movable atom array**. That array is not in the same order as the `ATOM` records in the PDBQT file: `parse_pdbqt.cpp::postprocess_branch()` walks the torsion tree and places each branch's immobile axis atom into its parent segment. Using file-order indices silently restrains the wrong atoms without an error.

A concrete example is kept in [`validation/1t46/`](validation/1t46):
- `vina_atoms.txt` — exact index-to-coordinate map from Vina (27 of 39 atoms have a different index than in the PDBQT file).
- `scaffold_fixed.tether` — correct internal indices.
- `scaffold_auto_FILEORDER_BUGGY.tether` — file-order indices kept as a cautionary example (2 of 3 anchors sit `5.7 Å` away from the atoms they name).

To build a safe `--tether_file`, use [`benchmark/make_tether_file.py`](benchmark/make_tether_file.py). It probes Vina with `--tether_k 0` to collect the exact `Tether added: atom <i> at current coords (...)` map for that ligand file, matches each anchor from `<id>_match.txt` by coordinate, and refuses to write if any anchor is ambiguous (for instance, ligands with Meeko macrocycle ring-closure pseudo-atoms). Check `E4` in `test/engine_checks.sh` tests this against `validation/1t46/` (`39/39` atoms, worst error `0.00000 Å`).

## Results

Every number below carries its conditions. The full ledger, including retracted numbers, is in [`benchmark/HEADLINE.md`](benchmark/HEADLINE.md); the 26 per-ligand CSVs are in [`benchmark/results/`](benchmark/results).

Blind docking (no restraint, 72 ligands, tight boxes, Meeko prep, 5 seeds; success = top pose `< 2.0 Å` from reference):

| Engine | Success (`< 2.0 Å`) |
| :--- | :---: |
| CPU | `51 / 72` (`70.8%`) |
| CUDA, before shared-memory fix | `43 / 72` (`59.7%`) |
| CUDA, after shared-memory fix (blind arm only) | `55 / 72` (`76.4%`) |
| OpenCL | `57 / 72` (`79.2%`) |

The CUDA jump comes from fixing an upstream race condition in `bfgs_optimized` (five arrays were declared `__shared__`, one copy per block, while `--rilc_bfgs 0` ran 32 independent trajectories per block). After giving each trajectory its own slice, `compute-sanitizer --tool racecheck` reports `0` hazards and `--rilc_bfgs 1` runs without aborting.

Restrained docking against blind on 63 PLBenchmark analogs (strict matching, canonical settings): **`50/63 = 79.4%`** (`b = 9`, `c = 6`, McNemar exact **$p = 0.607$**). Excluding four `pfkfb3` analogs with no output ($N = 59$), molecule-level $p = 0.0654$ and cluster-level **$p = 0.5625$**.

## Limitations and negative results

Checked against the five audit criteria in [`benchmark/AUDIT_CHECKLIST.md`](benchmark/AUDIT_CHECKLIST.md):

1. **The PLBenchmark reference poses are not crystallography.** They come from `02_ligands/ligands.sdf`, which is Glide SP output produced under a core restraint (`CORE_DEFINITION mcssmarts`, `CORE_RESTRAIN True`, `CORE_POS_MAX_RMSD 0.25`). An accuracy claim cannot rest on that set alone.
2. **The strict restrained PLB arm is not significant.** `50/63 = 79.4%` against blind, McNemar exact `p = 0.607` (cluster-level `p = 0.5625` on `N = 59`).
3. **Rule-selected blind templates are not distinguishable from blind docking** once multiplicity is accounted for. Two earlier conflicting claims about this protocol were withdrawn.
4. **Arm B (self-tether, 93%) is a re-docking upper bound**, not a screening result (it starts from the ligand's own reference pose).
5. **`--rigid_core` is a no-op on three of the nine PLB clusters** (`pfkfb3`: 26/26, `syk`: 22/22, `tnks2`: 16/16), so those clusters do not test the flag.
6. **The `0.5 Å` ambiguity guard (`--tether_ambiguity_tol`) was never swept**; its default was chosen, not tuned.
7. **The external three-engine validation gap has no settled number** after correcting the box definition.
8. **`--tether_rank` is implemented separately on CPU and GPU** (`src/lib/vina.cpp` vs. GPU `main.cpp`) and the two paths are not cross-checked by tests. They can disagree on surviving mode counts in `penalized` or `deviation` mode; use the default `--tether_rank clean` when engines must agree.
9. **The receptor (and ligand rings) are rigid in every run.** Induced fit and ring-pucker inversion are outside what was measured.
10. **Upstream byte-equivalence in the default script** compares against an earlier revision of this project unless `STOCK_VINA` points to a pristine upstream AutoDock Vina binary.

## Reproducibility

[`benchmark/BENCHMARK.md`](benchmark/BENCHMARK.md) describes the frozen configuration and regeneration procedure. To verify all box and cluster definitions against `benchmark/definitions/`:

```bash
bash benchmark/verify_regen.sh /tmp/regen --plb /path/to/plb/data
```

To recompute McNemar p-values and confidence intervals directly from the committed CSVs in `benchmark/results/`:

```bash
python3 benchmark/stats.py
```

*(Legacy VS6 poses were run before `--seed` was logged and cannot be reproduced; runs from VS9 onward record explicit seeds.)*

## Status and license

Research project at Ege University, supervised by Assist. Prof. Dr. Süleyman Selim ÇINAROĞLU (paper in preparation). Fork of [AutoDock Vina](https://github.com/ccsb-scripps/AutoDock-Vina), distributed under the Apache License 2.0 (`LICENSE` unchanged). See [`CHANGES.md`](CHANGES.md) for upstream attribution.
