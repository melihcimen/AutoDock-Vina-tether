# AutoDock Vina with scaffold restraints

A fork of AutoDock Vina 1.2.5 that can hold part of a ligand near coordinates you
supply while the rest of the molecule is searched normally. The intended use is pose
transfer inside a congeneric series: one member's pose is known, and the shared
scaffold of the other members is restrained to it. The restraint is a flat-bottom
quadratic penalty, `E = sum_i k * max(0, d_i - tol)^2`, added to the score that the
BFGS optimiser already sums, so no search operator is replaced and `--tether_k 0`
disables it with no other change in behaviour. The same feature is ported to two GPU
engines, linked below.

The results below are mostly negative or conditional. Read
[`benchmark/HEADLINE.md`](benchmark/HEADLINE.md) before quoting any number from this
repository: it carries the current value of every claim, the conditions it was measured
under, and a table of every number that was withdrawn and why.

## What was added

| Feature | Where |
|---|---|
| Position tether on scaffold atoms | `src/lib/tether.cpp`, flags `--tether_reference`, `--tether_file`, `--tether_k`, `--tether_tol` |
| Torsion-angle tether | `src/lib/dihedral_tether.cpp`, flags `--dihedral_tether_file`, `--dihedral_tether_k`, `--dihedral_tether_tol` |
| Scaffold prep: subgraph match, Kabsch alignment, anchor file | `src/lib/prepare_tether.cpp`, flag `--prepare_tether` with `--ref`, `--analog`, `--scaffold_mol2` or `--scaffold_smarts` |
| Batch prep for a whole series | flag `--prepare_batch` with `--analogs` and `--out_dir` |
| Rigid-core reduction of a scaffold | `src/lib/cluster.cpp`, flag `--rigid_core` |
| Congeneric-series clusterer in C++ | `src/lib/cluster.cpp`, flags `--cluster_ligands`, `--sim`, `--out_clusters`, `--core_dir` |
| Anchor-to-atom resolution with a refusal guard | `src/lib/vina.cpp`, flags `--tether_resolve_tol` (default 0.3 A), `--tether_ambiguity_tol` (default 0.5 A) |
| Strict matching that leaves doubtful atoms unmatched | flag `--scaffold_strict` |
| Atom-indexed anchors, written at prep time | `prepare_tether` writes `<id>_match.txt`; `benchmark/make_tether_file.py` turns it into a `--tether_file` the engine accepts. Read the warning below before writing one by hand |
| Graph matching, SMARTS front end, mol2 I/O, Kabsch | `src/lib/subgraph_match.cpp`, `smarts.cpp`, `mol2.cpp`, `kabsch.cpp` |
| Nine unit tests and a three-layer test runner | `src/lib/*_test.cpp`, `test/run_tests.sh`; see [`TESTING.md`](TESTING.md) |
| Benchmark kit, result CSVs, findings ledger | `benchmark/`; see [`benchmark/BENCHMARK.md`](benchmark/BENCHMARK.md) |

The GPU ports are separate repositories, since each is a fork of a different upstream:
[Vina-CUDA-tether](https://github.com/melihcimen/Vina-CUDA-tether) and
[Vina-GPU-2.1-tether](https://github.com/melihcimen/Vina-GPU-2.1-tether). Flags and
defaults are kept identical across the three engines, and `test/flag_parity.sh` checks
that.

## Build

Everything stock Vina can do, this fork can still do, and upstream's documentation at
[autodock-vina.readthedocs.io](https://autodock-vina.readthedocs.io/) applies unchanged
to those parts.

CPU engine, Linux. These commands were run from a clean checkout while writing this
file:

```bash
git clone https://github.com/melihcimen/AutoDock-Vina-tether.git
cd AutoDock-Vina-tether/build/linux/release
make -j8
./vina --version
```

Toolchain used here: g++ 15.2.0, Boost 1.90, GNU Make 4.4.1, Ubuntu 26.04, kernel
7.0.0-44. Boost needs `thread`, `serialization`, `filesystem` and `program_options`.

Tests:

```bash
bash test/run_tests.sh
```

That runs the unit tests and the cross-engine flag parity check in a few seconds, and
needs no GPU. `--engines` adds determinism and regression checks and needs a built
binary; `TESTING.md` lists what each layer covers and what it skips.

The two GPU engines build from their own repositories and were not rebuilt from a clean
checkout while writing this file. Their requirements are in their own READMEs.

## Worked example

One template, one analog, two commands. The template is a series member whose pose is
known; the analog is the molecule being placed.

```bash
# 1. match the scaffold, align the analog onto the template, write the anchors
vina --prepare_tether --ref template.mol2 --analog analog.mol2 \
     --scaffold_mol2 core.mol2 --out_ligand aligned.mol2 --out_ref analog_ref.txt

# 2. convert and dock with the anchors
obabel aligned.mol2 -O aligned.sdf
mk_prepare_ligand.py -i aligned.sdf -o aligned.pdbqt
vina --receptor receptor.pdbqt --ligand aligned.pdbqt --out docked.pdbqt \
     --center_x -2.896 --center_y 11.765 --center_z -9.112 \
     --size_x 17.143 --size_y 17.143 --size_z 17.143 \
     --tether_reference analog_ref.txt --tether_k 5 --tether_tol 0.5 \
     --exhaustiveness 16 --seed 42 --cpu 8
```

Step 1 prints the scaffold match and the alignment residual, and writes two files:

```
scaffold  : core.mol2 (11 heavy atoms) (11 query atoms)
analog matches   : 1 (using match #1, lowest RMSD)
scaffold RMSD after alignment: 0.0345 A
wrote aligned analog   -> aligned.mol2
wrote reference coords -> analog_ref.txt (11 atoms)
```

Step 2 applies 11 anchors and returns four poses, best score −8.860 kcal/mol. Against
this analog's reference pose the top pose is at 0.591 A RMSD. The same input docked
without the tether flags, same box, same seed, gives 5.903 A. That is one case from one
series, it is not a success rate, and the reference pose it is measured against is
itself core-restrained docking output, which is the subject of the first limitation
below.

The series data is not in this repository. It comes from
[PLBenchmark](https://github.com/openforcefield/protein-ligand-benchmark) and is staged
by [`benchmark/stage_plb.sh`](benchmark/stage_plb.sh), which expects the PLB tree in
`$HOME/tether_benchmarks/plb/data` or wherever `--plb` points.

## A trap in `--tether_file`

`--tether_file` takes `atom x y z tol`, and `atom` indexes the engine's MOVABLE ATOM
array. That array is not the order of ATOM records in the PDBQT file.
`parse_pdbqt.cpp::postprocess_branch()` inserts atoms in torsion-tree traversal order
and handles each branch's immobile atom separately, so the model's numbering is a
permutation of the file's. A tether file written from line numbers therefore restrains
the wrong atoms, and nothing reports it: any index inside the range is accepted and the
run completes with a wrong answer.

This was found during an early pilot and the evidence is in the repository.
[`validation/1t46/`](validation/1t46) holds the ligand, the receptor, the
index-to-coordinate map harvested from the engine (`vina_atoms.txt`), the correct triad
(`scaffold_fixed.tether`), and the same three coordinates with line-order indices kept
as a cautionary example (`scaffold_auto_FILEORDER_BUGGY.tether`). On that ligand 27 of
39 atoms have a different index in the two orderings, and two of the three anchors in
the file-order version sit 5.7 A away from the atoms they name.

The way to get the indices right is not to model the permutation. Ask the engine: a
`--tether_k 0` pass with a tether file listing every index against a dummy reference
makes it print one `Tether added: atom <i> at current coords (...)` line per atom, which
is the map for that exact ligand file.
[`benchmark/make_tether_file.py`](benchmark/make_tether_file.py) does that, matches each
anchor from `prepare_tether`'s `<id>_match.txt` to its atom by coordinate, and refuses
to write anything if an anchor does not land on exactly one atom. It does not support
ligands whose PDBQT carries Meeko's macrocycle ring-closure pseudo-atoms, because those
sit exactly on real atoms and the match stops being unique; it refuses in that case
rather than guess.

`test/engine_checks.sh` E4 asserts three things against the committed `validation/1t46`
data: a live probe reproduces `vina_atoms.txt` (39 atoms, worst deviation 0.00000 A),
the indices in `scaffold_fixed.tether` point at the coordinates it lists, and the
indices in the file-order version do not. The third assertion is what makes the second
one mean anything.

## Results

Every number here carries its conditions. The full set, including numbers that were
withdrawn, is in `benchmark/HEADLINE.md`; the per-ligand CSVs are in
[`benchmark/results/`](benchmark/results) (26 files, from 41 to 3150 rows).

Blind docking, no restraint, 72 ligands, tight boxes, Meeko ligand prep, five seeds,
success is top pose within 2.0 A of the reference pose:

| engine | success |
|---|---|
| CPU | 51/72 = 70.8% |
| CUDA, before the shared-memory fix | 43/72 = 59.7% |
| CUDA, after the fix, blind arm only | 55/72 = 76.4% |
| OpenCL | 57/72 = 79.2% |

The CUDA difference is a defect in upstream's optimiser, not an effect of this feature.
Five arrays in `bfgs_optimized` were declared `__shared__`, one copy per block, while
`--rilc_bfgs 0` runs 32 independent trajectories per block. Each trajectory now has its
own slice. `compute-sanitizer --tool racecheck` goes from reporting hazards to 0
hazards, and `--rilc_bfgs 1` goes from aborting to running. This was found by reading
the code, not by docking.

Restrained docking against blind, 63 analogs, strict matching, canonical configuration:
**50/63 = 79.4%**, with b = 9, c = 6 and McNemar exact **p = 0.607**. On the N = 59
variant that excludes four `pfkfb3` analogs with no output, the molecule-level p is
0.0654 and the cluster-level p is **0.5625**.

## Limitations and negative results

These are findings, not caveats added for balance. [`benchmark/AUDIT_CHECKLIST.md`](benchmark/AUDIT_CHECKLIST.md) lists
the five criteria every claim here was checked against, and the reason each one exists.

1. **The reference poses are not crystallography.** The analog poses in the benchmark
   are rows of PLBenchmark's `02_ligands/ligands.sdf`, which is Glide SP output produced
   under a core restraint: `CORE_DEFINITION mcssmarts`, `CORE_RESTRAIN True`,
   `CORE_POS_MAX_RMSD 0.25`. That is the same operation this fork implements, at a
   tighter tolerance, by another program. An accuracy claim cannot be built on this set.
2. **The strict restrained arm is not significant.** 50/63 = 79.4% against blind, McNemar
   exact p = 0.607. The cluster-level p on the N = 59 variant is 0.5625.
3. **The rule-selected template protocol is not distinguishable from blind docking** at
   any resolve-guard setting once multiplicity is accounted for. Two earlier claims about
   it, one favourable and one unfavourable, were both withdrawn.
4. **Arm B, self-tether, 93%, is a re-docking upper bound and not a screening result.**
   It starts from the ligand's own reference pose.
5. **`--rigid_core` is a no-op on three of the nine clusters.** In
   `benchmark/definitions/`, `pfkfb3` has `core_atoms 26` and `rigidcore_atoms 26`; `syk`
   has 22 and 22; `tnks2` has 16 and 16. The rigid reduction removes nothing there, so
   results on those clusters say nothing about the flag.
6. **The 0.5 A ambiguity guard was never swept**, on any box. Its default was chosen, not
   measured.
7. **The external three-engine validation gap has no trustworthy number.** The box
   definition was corrected; the gap itself is still unresolved.
8. **`--tether_rank` is implemented twice, and the two implementations are not checked
   against each other.** On the CPU the pose-selection logic lives in `src/lib/vina.cpp`
   (`m_pose_tether_rank`, `TetherRank`). On both GPU engines it lives in `main.cpp`
   instead, and `TetherRank` does not appear in their procedure files at all. They are
   separate code paths for the same flag, so the engines can disagree about which poses
   survive, and nothing in the test suite compares them. An external review reported
   pose-count differences between the engines in `penalized` and `deviation` mode; the
   structural cause is confirmed here, the specific counts are not yet reproduced. Use
   `--tether_rank clean`, the default, if you need the engines to agree.
9. **The receptor is rigid in every run.** Induced fit is outside what was measured.
10. **Upstream equivalence is not shown.** The byte-identity regression check compares
   against an older revision of this project, not against a pristine AutoDock Vina
   1.2.5, because no pristine copy was available on the machine used.

## Reproducibility

`benchmark/BENCHMARK.md` holds the frozen configuration and the regeneration procedure.
[`benchmark/verify_regen.sh`](benchmark/verify_regen.sh) regenerates the box and cluster definitions from their rule
and compares them against the committed files in `benchmark/definitions/`, which is the
kit's own self-test:

```bash
bash benchmark/verify_regen.sh /tmp/regen --plb /path/to/plb/data
```

It needs the PLBenchmark tree, which this repository does not redistribute. Run from a
clean checkout of this commit against the PLB data it reports `VERIFY: PASS` for all
nine targets on all five definition types (box, tight box, middle box, cluster members,
clusters), in 148 seconds.

The
per-ligand CSVs in `benchmark/results/` are committed, so the statistics can be
recomputed without re-docking: [`benchmark/stats.py`](benchmark/stats.py) regenerates the McNemar p-values and
the confidence intervals from them.

One set of results cannot be reproduced. The VS6 poses were produced before seeds were
recorded, so those specific poses are gone. Everything quoted from VS9 onwards was run
with an explicit `--seed` and can be repeated.

## Status

Research project at Ege University, supervised by Assist. Prof. Dr. Süleyman Selim
ÇINAROĞLU. Paper in preparation. Upstream work and license are described in
[`CHANGES.md`](CHANGES.md); this fork is Apache 2.0, like its upstreams.
