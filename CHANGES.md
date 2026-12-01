# Changes relative to upstream

This repository is a fork of [AutoDock Vina](https://github.com/ccsb-scripps/AutoDock-Vina),
distributed by its authors under the Apache License 2.0. Upstream copyright is held by
Dr. Oleg Trott and The Scripps Research Institute. `LICENSE` is unchanged.

This file exists to satisfy Apache License 2.0 section 4(a) and to make it obvious on
sight which work is upstream and which was added here. Anything not listed below is
upstream.

Upstream base: AutoDock Vina 1.2.7, which is the version the Python bindings in this
tree declare (`build/python/vina/__init__.py`). Note that this history does not contain
a pristine upstream commit: `master`'s first commit already adds the tether, so
`git merge-base master vs-screen` marks where this project's branches diverged from each
other and not where it diverged from upstream. Comparing against upstream means fetching
upstream separately.

## Added: restrained docking

| File | What it does |
|---|---|
| `src/lib/tether.cpp`, `.h` | Position tether: the flat-bottom quadratic penalty and its gradient |
| `src/lib/dihedral_tether.cpp`, `.h` | The same penalty applied to a torsion angle |
| `src/lib/prepare_tether.cpp`, `.h` | Scaffold matching, Kabsch alignment of an analog onto a template, anchor files, and the resolution forecast |
| `src/lib/cluster.cpp`, `.h` | Clusters a ligand database by shared scaffold and writes the core files |
| `src/lib/kabsch.cpp`, `.h` | Closed-form optimal rigid superposition |
| `src/lib/subgraph_match.cpp`, `.h` | Graph subgraph matching, exact and partial |
| `src/lib/smarts.cpp`, `.h` | SMARTS pattern front end for scaffold queries |
| `src/lib/mol2.cpp`, `.h` | mol2 reader and writer |

## Added: tests

`src/lib/*_test.cpp` (nine unit tests), `test/run_tests.sh`, `test/flag_parity.sh`,
`test/engine_checks.sh`. See `TESTING.md`.

## Added: benchmark

`benchmark/` holds the congeneric-series benchmark: the driver scripts, the per-ligand
result CSVs, the box and cluster definitions, the regeneration kit
(`benchmark/BENCHMARK.md`, `benchmark/verify_regen.sh`), the current numbers with their
conditions and every retracted number (`benchmark/HEADLINE.md`), and the five criteria
any docking claim here is checked against (`benchmark/AUDIT_CHECKLIST.md`).

## Modified upstream files

| File | Change |
|---|---|
| `src/lib/model.h`, `model.cpp` | Tether lists carried on the model |
| `src/lib/quasi_newton.cpp` | Tether energy and gradient added to the terms BFGS already sums |
| `src/lib/vina.cpp`, `vina.h` | API, tether file parsing, resolution of reference coordinates to movable atoms |
| `src/main/main.cpp` | Command-line flags and defaults, and a warning when `--tether_file` anchors land far from the atoms they name |
| `src/lib/mol2.cpp`, `mol2.h` | Extended for the scaffold tooling |
| `build/makefile_common`, `build/linux/release/Makefile` | Build the added sources and the unit tests |

The restraint enters as one more term in the score that BFGS already optimises. No
search operator is replaced, and with `--tether_k 0` the code returns before computing
anything.

## Note on committed binaries

Upstream tracks compiled binaries in this tree, so they remain tracked here. Where one
differs from upstream it is a local build of the modified source. A committed binary is
not evidence of anything: rebuild from source and compare.
