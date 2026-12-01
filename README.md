<div align="center">

# AutoDock Vina with Scaffold Restraints (`AutoDock-Vina-tether`)

**Flat-bottom position & torsion-angle scaffold tethering for congeneric-series molecular docking — with identical CLI parity across CPU, OpenCL, and CUDA.**

[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)
[![Engine](https://img.shields.io/badge/Engine-CPU_(C%2B%2B14)-0EA5E9.svg)](#build--tests)
[![OpenCL Port](https://img.shields.io/badge/OpenCL_Port-Vina--GPU--2.1--tether-10B981.svg)](https://github.com/melihcimen/Vina-GPU-2.1-tether)
[![CUDA Port](https://img.shields.io/badge/CUDA_Port-Vina--CUDA--tether-A855F7.svg)](https://github.com/melihcimen/Vina-CUDA-tether)

[How It Works](#how-it-works) • [Ecosystem & Pipeline](#three-engine-ecosystem--pipeline) • [When to Use](#when-to-use-and-when-not-to-use) • [Quickstart](#build--tests) • [`--tether_file` Warning](#important-a-trap-in---tether_file) • [Benchmarks & Limitations](#benchmark-results)

</div>

---

## Overview

In lead optimization and congeneric-series drug discovery, you often already know the 3D binding pose of one series member (a **template** from X-ray crystallography or Cryo-EM), while designing dozens or thousands of **analogs** that keep the same core scaffold and vary only their side groups (R-groups).

Standard ("blind") docking discards that structural knowledge and searches the entire box from scratch for every analog—often flipping the core, landing in scoring-function false minima, or producing inconsistent poses across random seeds.

**`AutoDock-Vina-tether`** extends AutoDock Vina with a **smooth, flat-bottom quadratic scaffold restraint** (for both atomic positions and torsion angles) plus a zero-dependency C++ scaffold-preparation toolkit (`--cluster_ligands`, `--prepare_tether`). Selected scaffold atoms stay gently guided near their template coordinates while the rest of the molecule searches freely, and **final reported affinities are always scored penalty-free**.

<p align="center">
  <img src="docs/media/blind_vs_tethered.gif" alt="Blind Docking vs. Scaffold-Tethered Docking Animation" width="92%">
</p>

> [!IMPORTANT]
> **Read before citing any benchmark number from this repository:** Several numbers in our internal benchmark ledger are conditional or negative. Read [`benchmark/HEADLINE.md`](benchmark/HEADLINE.md) and [`benchmark/AUDIT_CHECKLIST.md`](benchmark/AUDIT_CHECKLIST.md) for the exact conditions of every measurement and the complete list of withdrawn earlier claims.

---

## How It Works

### Flat-Bottom Quadratic Potential

Instead of a rigid clamp (which breaks gradient-based BFGS optimization) or a pure harmonic spring (which penalizes natural 0.2–0.4 Å core breathing across analogs), the restraint uses a $C^1$-smooth **flat-bottom quadratic penalty**:

$$E_{\text{pos}} = \sum_{i} k \cdot \max\!\left(0,\; \|\mathbf{r}_i - \mathbf{r}_{\text{ref},i}\| - \text{tol}\right)^2$$

$$E_{\text{dih}} = \sum_{j} k_{\text{dih}} \cdot \max\!\left(0,\; \left|\operatorname{wrap}(\theta_j - \theta_{\text{ref},j})\right| - \text{tol}_{\text{dih}}\right)^2$$

<p align="center">
  <img src="docs/media/flat_bottom_potential.gif" alt="How the Flat-Bottom Quadratic Restraint Works" width="92%">
</p>

Key design properties:
- **Zero penalty inside `tol` (default `0.5 Å` / `10°`):** Within the tolerance bowl, the core moves freely under Vina's physical scoring function alone.
- **Smooth restoring force outside `tol`:** Both energy and gradient are continuous across $d = \text{tol}$, so Vina's BFGS local optimizer converges cleanly with no discontinuities.
- **Unchanged search operators:** No Monte Carlo move or mutation is replaced. Setting `--tether_k 0` disables the restraint completely with no other change in behavior.
- **Clean affinity reporting + transparent deviation audit:** Final binding affinities (`REMARK VINA RESULT`) are evaluated **without** the tether penalty; per-atom deviations, violation counts, and total restraint penalty are written transparently to `REMARK TETHER DEV` lines in the output PDBQT.

---

## Three-Engine Ecosystem & Pipeline

This repository is the **main entry point and CPU reference engine**. The exact same restraint math, C++ scaffold-prep modules, CLI flags, and numeric defaults (`k = 5.0`, `tol = 0.5 Å`) are ported to two GPU sibling repositories (verified by [`test/flag_parity.sh`](test/flag_parity.sh)):

| Repository | Compute Backend | Target Hardware | Role & Key Extras |
| :--- | :---: | :--- | :--- |
| **[`AutoDock-Vina-tether`](https://github.com/melihcimen/AutoDock-Vina-tether)** *(this repo)* | **CPU (C++14)** | Multi-core CPU | Reference engine, 9 unit tests, 3-layer test runner, benchmark kit, audit ledger, `make_tether_file.py` |
| **[`Vina-GPU-2.1-tether`](https://github.com/melihcimen/Vina-GPU-2.1-tether)** | **OpenCL** | NVIDIA / AMD / Intel GPUs | 8,000+ parallel search lanes, device-side tether kernels, batch `--ref_dir` screening, OpenCL gradient tests |
| **[`Vina-CUDA-tether`](https://github.com/melihcimen/Vina-CUDA-tether)** | **NVIDIA CUDA** | NVIDIA GPUs | Native CUDA single-thread & 32-thread cooperative tether kernels, upstream `bfgs_optimized` `__shared__` race fix |

<p align="center">
  <img src="docs/media/ecosystem_pipeline.png" alt="Three-Engine Ecosystem and 5-Step Workflow" width="96%">
</p>

---

## When to Use (and When NOT to Use)

Scaffold tethering relies on one physical assumption: **the analog shares the template's binding mode in the same rigid pocket.** When that assumption holds, tethering can rescue scoring-function false minima and collapse seed-to-seed variance; when it breaks (such as a binding-mode flip), tethering will actively pull the ligand into the wrong pose.

<p align="center">
  <img src="docs/media/when_to_use_guide.png" alt="Decision Guide: When to Use Scaffold-Tethered Docking" width="96%">
</p>

### Visual Example: Valid Rescue vs. Binding-Mode Flip Trap (Real 3D X-Ray Structures)

The 360° 3D overlay below shows both sides of the coin on real RCSB PDB X-ray crystal complexes (docked from prospective SMILES→3D conformers):
- **Left (`BRD4`, PDB `3MXF` / JQ1 — Valid Use):** Blind docking flips the molecule upside down (`7.14 Å`), whereas tethering the conserved triazolodiazepine scaffold recovers the crystal pose to **`0.47 Å`**.
- **Right (`CDK2`, PDB `2A4L` / Roscovitine — Misuse / Flip Trap):** Although Roscovitine shares the same purine ring as `1H1Q`, its real crystal pose is rotated in the hinge pocket. Forcing it onto the template anchors locks it into the wrong orientation (`5.55 Å`).

<p align="center">
  <img src="docs/media/crystal_3d_overlay.gif" alt="Real 3D X-Ray Crystal Overlay: Valid Rescue vs. Flip Trap" width="92%">
</p>

---

## What Was Added

Everything stock AutoDock Vina can do still works unchanged (see [autodock-vina.readthedocs.io](https://autodock-vina.readthedocs.io/)). The table below summarizes every added module and CLI flag; [`CHANGES.md`](CHANGES.md) maps every modified upstream file.

| Feature | Implementation & CLI Flags |
| :--- | :--- |
| **Position tether on scaffold atoms** | `src/lib/tether.cpp` — `--tether_reference`, `--tether_file`, `--tether_k` (default `5.0`), `--tether_tol` (default `0.5 Å`) |
| **Torsion-angle (dihedral) tether** | `src/lib/dihedral_tether.cpp` — `--dihedral_tether_file`, `--dihedral_tether_k` (`5.0`), `--dihedral_tether_tol` (`10.0°`) |
| **Scaffold prep (subgraph match + Kabsch)** | `src/lib/prepare_tether.cpp` — `--prepare_tether` with `--ref`, `--analog`, `--scaffold_mol2` or `--scaffold_smarts` |
| **Batch prep for a whole series** | `--prepare_batch` with `--analogs` and `--out_dir` |
| **Congeneric-series clusterer & rigid core** | `src/lib/cluster.cpp` — `--cluster_ligands`, `--rigid_core`, `--sim`, `--out_clusters`, `--core_dir` |
| **Anchor resolution refusal guard** | `src/lib/vina.cpp` — `--tether_resolve_tol` (default `0.3 Å`), `--tether_ambiguity_tol` (default `0.5 Å`) |
| **Strict scaffold matching** | `--scaffold_strict` (leaves doubtful atoms unmatched rather than guessing) |
| **Safe atom-indexed anchor generator** | `--prepare_tether` writes `<id>_match.txt`; [`benchmark/make_tether_file.py`](benchmark/make_tether_file.py) converts it safely to `--tether_file` |
| **Zero-dependency C++ cheminformatics** | `src/lib/subgraph_match.cpp`, `smarts.cpp`, `mol2.cpp`, `kabsch.cpp` |
| **Three-layer verification suite** | `src/lib/*_test.cpp` (9 unit tests), [`test/run_tests.sh`](test/run_tests.sh), [`TESTING.md`](TESTING.md) |
| **Benchmark kit & findings ledger** | [`benchmark/BENCHMARK.md`](benchmark/BENCHMARK.md), [`benchmark/HEADLINE.md`](benchmark/HEADLINE.md), [`benchmark/AUDIT_CHECKLIST.md`](benchmark/AUDIT_CHECKLIST.md) |

---

## Build & Tests

### Build (Linux, CPU Engine)

```bash
git clone https://github.com/melihcimen/AutoDock-Vina-tether.git
cd AutoDock-Vina-tether/build/linux/release
make -j8
./vina --version
```

> [!NOTE]
> Tested toolchain: `g++ 15.2.0`, Boost `1.90` (`thread`, `serialization`, `filesystem`, `program_options`), GNU Make `4.4.1`, Ubuntu Linux. For GPU builds, see [`Vina-GPU-2.1-tether`](https://github.com/melihcimen/Vina-GPU-2.1-tether) (OpenCL) and [`Vina-CUDA-tether`](https://github.com/melihcimen/Vina-CUDA-tether) (CUDA).

### Run the Test Suite

```bash
# Layer 1 (9 C++ unit tests) + Layer 2 (cross-engine CLI flag parity, no GPU required)
bash test/run_tests.sh

# Add Layer 3 (determinism, regression, cross-engine prep & E4 index-map checks)
bash test/run_tests.sh --engines
```

See [`TESTING.md`](TESTING.md) for what each test layer covers and skips.

---

## Worked Example

One template with a known pose, one analog to dock, two stages:

```bash
# 1. Match the shared scaffold, Kabsch-align the analog onto the template, and write anchor files
vina --prepare_tether \
     --ref template.mol2 \
     --analog analog.mol2 \
     --scaffold_mol2 core.mol2 \
     --out_ligand aligned.mol2 \
     --out_ref analog_ref.txt

# 2. Convert aligned analog to PDBQT via Meeko and dock with flat-bottom anchors
obabel aligned.mol2 -O aligned.sdf
mk_prepare_ligand.py -i aligned.sdf -o aligned.pdbqt

vina --receptor receptor.pdbqt \
     --ligand aligned.pdbqt \
     --out docked.pdbqt \
     --center_x -2.896 --center_y 11.765 --center_z -9.112 \
     --size_x 17.143 --size_y 17.143 --size_z 17.143 \
     --tether_reference analog_ref.txt \
     --tether_k 5 --tether_tol 0.5 \
     --exhaustiveness 16 --seed 42 --cpu 8
```

Step 1 prints the subgraph match and Kabsch alignment residual and writes both `aligned.mol2` and `analog_ref.txt` (plus `analog_ref_match.txt`):

```text
scaffold  : core.mol2 (11 heavy atoms) (11 query atoms)
analog matches   : 1 (using match #1, lowest RMSD)
scaffold RMSD after alignment: 0.0345 A
wrote aligned analog   -> aligned.mol2
wrote reference coords -> analog_ref.txt (11 atoms)
```

On this single example from [PLBenchmark](https://github.com/openforcefield/protein-ligand-benchmark) (staged by [`benchmark/stage_plb.sh`](benchmark/stage_plb.sh)), Step 2 applies 11 anchors and recovers the reference pose at **0.591 Å RMSD** (`-8.860 kcal/mol`), compared to **5.903 Å** without tethering (same box, same seed). Note that this is a single illustrative case—not a benchmark rate—and PLBenchmark's analog poses are themselves core-restrained Glide SP poses (see [Limitation #1](#limitations-and-negative-results)).

---

## Important: A Trap in `--tether_file`

> [!WARNING]
> **Never write `--tether_file` indices from PDBQT line numbers!**  
> `--tether_file` takes `atom x y z tol`, where `atom` indexes Vina's internal **movable atom array**—**not** the `ATOM` line order in the PDBQT file.

During PDBQT loading, `parse_pdbqt.cpp::postprocess_branch()` traverses the torsion tree and hoists each branch's immobile axis atom into its parent segment. As a result, Vina's internal atom numbering is a permutation of the PDBQT file's line order. Writing file-order indices into `--tether_file` silently restrains the **wrong atoms** without throwing an error, and the run completes with corrupted poses.

The repository preserves a concrete demonstration in [`validation/1t46/`](validation/1t46):
- `vina_atoms.txt` — exact index-to-coordinate map harvested from the engine (27 of 39 atoms differ from PDBQT line order).
- `scaffold_fixed.tether` — correct Vina internal indices.
- `scaffold_auto_FILEORDER_BUGGY.tether` — cautionary file-order example (2 of 3 anchors sit 5.7 Å away from the intended atoms).

**How to generate a safe `--tether_file`:** Do not guess the permutation. Use [`benchmark/make_tether_file.py`](benchmark/make_tether_file.py), which probes the engine with `--tether_k 0` to harvest its exact `Tether added: atom <i> at current coords (...)` map, matches each anchor from `<id>_match.txt` by 3D coordinate, and refuses to write if any anchor does not resolve uniquely (such as Meeko macrocycle ring-closure pseudo-atoms). Test `E4` in [`test/engine_checks.sh`](test/engine_checks.sh) verifies this behavior directly against `validation/1t46/` (39/39 atoms, worst error `0.00000 Å`).

---

## Benchmark Results

Every number below carries its measurement conditions. Full tables—including all withdrawn earlier claims—are maintained in [`benchmark/HEADLINE.md`](benchmark/HEADLINE.md), and all 26 per-ligand result CSVs are committed in [`benchmark/results/`](benchmark/results).

### Cross-Engine Blind Baseline (72 Ligands, Tight Boxes, Meeko Prep, 5 Seeds)

Success is defined as Top-1 pose within `2.0 Å` RMSD of the reference pose:

| Engine | Blind Success (`< 2.0 Å`) | Notes |
| :--- | :---: | :--- |
| **CPU** (`AutoDock-Vina-tether`) | `51 / 72` (**70.8%**) | Reference CPU baseline |
| **CUDA** — *before* upstream shared-memory fix | `43 / 72` (**59.7%**) | Corrupted by upstream `__shared__` race in `bfgs_optimized` |
| **CUDA** — *after* upstream shared-memory fix | `55 / 72` (**76.4%**) | `compute-sanitizer --tool racecheck`: **0 hazards** |
| **OpenCL** (`Vina-GPU-2.1-tether`) | `57 / 72` (**79.2%**) | Parallel OpenCL baseline |

> [!NOTE]
> The CUDA jump (`43/72 → 55/72`) came from fixing an **upstream race condition** in `Vina-CUDA`'s `bfgs_optimized` kernel (five arrays were declared `__shared__` per block while `--rilc_bfgs 0` ran 32 independent trajectories per block), not from tethering itself. See [`Vina-CUDA-tether`](https://github.com/melihcimen/Vina-CUDA-tether) for details.

### Restrained vs. Blind on the Committed PLBenchmark Series (63 Analogs)

Under strict scaffold matching and the canonical frozen configuration:
- **Restrained arm:** `50 / 63` (**79.4%**) vs. blind (`b = 9`, `c = 6`, McNemar exact **$p = 0.607$**).
- On the $N = 59$ subset (excluding four `pfkfb3` analogs with no output): molecule-level $p = 0.0654$, cluster-level **$p = 0.5625$**.

---

## Limitations and Negative Results

These are documented scientific findings checked against the five audit criteria in [`benchmark/AUDIT_CHECKLIST.md`](benchmark/AUDIT_CHECKLIST.md):

1. **PLBenchmark reference poses are not crystallography.** The analog poses in PLBenchmark's `02_ligands/ligands.sdf` are Glide SP outputs produced under a core restraint (`CORE_DEFINITION mcssmarts`, `CORE_RESTRAIN True`, `CORE_POS_MAX_RMSD 0.25`)—the same operation this fork implements, at tighter tolerance. An accuracy claim cannot rest on that set alone.
2. **The strict restrained PLB arm is not statistically significant** (`50/63 = 79.4%` vs. blind, McNemar exact $p = 0.607$; cluster-level $p = 0.5625$ on $N = 59$).
3. **Rule-selected blind templates are indistinguishable from blind docking** once multiplicity is accounted for; two earlier conflicting claims about this protocol were withdrawn.
4. **Arm B (self-tether, 93%) is a re-docking upper bound**, not a prospective screening result (it starts from the ligand's own reference pose).
5. **`--rigid_core` is a no-op on 3 of 9 PLB clusters** (`pfkfb3`: 26/26, `syk`: 22/22, `tnks2`: 16/16), so results on those clusters do not test the flag.
6. **The `0.5 Å` ambiguity guard (`--tether_ambiguity_tol`) was never swept**; its default was chosen rather than tuned empirically.
7. **The external three-engine validation gap has no settled number** after correcting the box definition.
8. **`--tether_rank` has separate CPU and GPU code paths.** On CPU, pose selection lives in `src/lib/vina.cpp` (`TetherRank`); on both GPU engines, it lives in `main.cpp` and can disagree on surviving mode counts in `penalized` or `deviation` modes. Use the default `--tether_rank clean` when cross-engine parity is required.
9. **The receptor (and ligand rings) are rigid in every run.** Induced-fit pocket rearrangements and ring-pucker inversions are outside what tethering can solve.
10. **Upstream byte-equivalence in the repo's default script** compares against an earlier project revision unless `STOCK_VINA` is pointed at a pristine upstream AutoDock Vina build.

---

## Reproducibility

[`benchmark/BENCHMARK.md`](benchmark/BENCHMARK.md) documents the frozen benchmark configuration and regeneration steps. To verify that all box and cluster definitions regenerate byte-for-byte against the committed files in `benchmark/definitions/`:

```bash
bash benchmark/verify_regen.sh /tmp/regen --plb /path/to/plb/data
```

To recompute all McNemar $p$-values and confidence intervals directly from the committed CSVs in `benchmark/results/` without re-docking:

```bash
python3 benchmark/stats.py
```

*(Note: legacy VS6 poses predated explicit `--seed` logging and are not reproducible; all results from VS9 onward record explicit seeds.)*

---

## Status, Attribution & License

- **Affiliation:** Research project at **Ege University**, supervised by Assist. Prof. Dr. Süleyman Selim ÇINAROĞLU (manuscript in preparation).
- **Upstream & License:** Fork of [AutoDock Vina](https://github.com/ccsb-scripps/AutoDock-Vina) (Dr. Oleg Trott & The Scripps Research Institute). Distributed under the **Apache License 2.0** (`LICENSE` unchanged). See [`CHANGES.md`](CHANGES.md) for the complete list of added and modified files.
