# Running the tests

One command:

```bash
bash test/run_tests.sh            # unit tests + cross-engine flag parity (seconds)
bash test/run_tests.sh --engines  # the above, plus determinism and regression checks against a built binary
```

Exit code `0` means **no regression**. The open findings listed below print as
`OPEN` and do not fail the suite. They are recorded defects that an audit found
and deliberately did not fix.

> **Terminology.** A *unit test* here is a small program that exercises one
> function against known input and output, with no docking. A *regression test*
> checks that something which used to be correct still is. *Determinism* means the
> same input and the same `--seed` produce the same output.

---

## Layer 1 — Unit tests (always run, no build required)

**Nine** programs under `src/lib/*_test.cpp`. Each carries its own `main()` and is
compiled against the real library sources.

| Test | What it catches |
|---|---|
| `tether_test` | Position tether energy and gradient: analytic gradient against finite differences |
| `dihedral_tether_test` | Dihedral tether gradient and the `±pi` seam (wrap-around) |
| `tether_boundary_test` | Added by audit. Boundary and malformed input (see below) |
| `kabsch_test` | Recovery of a known rotation plus translation, and the reflection trap |
| `mol2_test` | mol2 read-write round trip: coordinates and bonds preserved |
| `subgraph_match_test` | Scaffold matching, and selection of the lowest-RMSD match among symmetric ones |
| `smarts_test` | The SMARTS front end produces the same match graph |
| `cluster_test` | `--cluster_ligands`: Murcko reduction, the bond-based definition of `core_is_rigid`, `rigid_subcore` dropping an sp3 bridge, the denominator of `--sim` similarity, the rejection gates, determinism, and the input-order dependence (see below) |
| `prepare_tether_test` | `--prepare_tether`: exact recovery of the Kabsch alignment, the symmetry gate, per-ligand partial anchoring, thresholds not changing the written file, and no half-written file on refusal |

**Why this layer was added:** six of these test files were already in the
repository, but **nothing compiled them**. They are absent from the `LIBOBJ` list
in `build/makefile_common`, which they cannot be part of since each carries its own
`main()`, and no target built them. They were dead source. They all pass, but
nobody was running them.

### Boundary cases in `tether_boundary_test`

Two audit findings that were previously marked `OPEN` have been fixed in the core
(`eval_tether_deriv`, `eval_dihedral_tether_deriv`) and in the API and CLI layers,
and now pass:

| Label | Case | Finding | Status |
|---|---|---|---|
| **B4** | Negative `--tether_tol` with the atom exactly on the reference: `tol` is clamped to 0, `d == 0` is preserved, and negative `k` or `tol` is rejected at the CLI and API layer | C-3 | **PASS (fixed)** |
| **B7** | Two reference atoms binding to the same movable atom: rejected at the CLI and API layer, and in the core only the first restraint per atom is applied | C-2 | **PASS (fixed)** |
| **B10** | Negative `tol` and duplicate `torsion_index` guards for the dihedral tether | C-2 / C-3 | **PASS (new)** |

### The open finding inside `cluster_test`

| Label | What is pinned | Status |
|---|---|---|
| Cluster representative depends on input order | Giving the same molecules in a different order does not change *which* ligands cluster together, but it does change the cluster's **representative** (`mem[0]`) and therefore the `cluster_<id>_core.mol2` and `_rigidcore.mol2` files that ship. Because `stage_plb.sh` builds its database with `cat */mol2/*.mol2`, which is shell glob order with no `LC_ALL=C`, this means file order decides the data set. | **OPEN** (see `benchmark/HEADLINE.md`; does not fail the suite) |

The test reports this through `check_known`: if the ordering is ever made
deterministic the line turns `PASS` and this table has to be updated.

**Two of the tests build their own input.** They read no molecule from the data
set; the benzene, biphenyl, diphenylmethane and naphthalene topologies are
constructed inside the test. The reason is that an expected value which moves with
the data is the quietest form of a failure this project hit nine times, where a
tool ends up looking somewhere other than at the thing it claims to validate.
Geometry is exact only where a claim rests on it: the rotation and translation are
applied by the test itself, so the correct answer is known in closed form.

---

## Layer 2 — Cross-engine flag parity (always runs)

`test/flag_parity.sh` compares the 33 CLI flags this project adds, including
`--tether_ambiguity_tol` and `--scaffold_min_frac`, and seven numeric defaults,
across the three engines (CPU, CUDA, OpenCL).

**Why this is a test:** the same tether feature is written three times, in three
separate repositories. A flag that exists in one engine and not another, or that
carries a different default, means a measurement ran under **different conditions
than the ones on record**. That is the most expensive class of error in this
project's history.

Flags that are engine-specific by design are marked `CPU-only by design` or
`GPU-only by design` and do not count as errors; the list is at the top of the
script. Any other divergence prints `UNEXPECTED` and fails the suite.

The GPU repositories are located through these variables. If they are absent the
layer prints `SKIP` rather than passing silently:

```bash
CUDA_REPO=/path/to/Vina-CUDA_v1.1 OPENCL_REPO=/path/to/AutoDock-Vina-GPU-2.1 \
  bash test/run_tests.sh
```

---

## Layer 3 — Engine-level checks (`--engines`)

`test/engine_checks.sh`. Requires a built binary. If an input is missing it `SKIP`s
**with a stated reason** and never passes vacuously.

| Code | What it does |
|---|---|
| **D1** | Same binary, same `--seed 42`, same input: identical output |
| **D2** | Different seeds (42 against 7): **different** output. This proves D1 is not a vacuous pass |
| **R1** | With no tether flag, output is byte-identical to a **reference binary**. This is a regression check and **not upstream equivalence**: the `STOCK_VINA` available here is not pristine upstream v1.2.5 but an older revision of this project (`93cdc3d-mod`, which contains `tether.cpp` and exposes eight tether flags). An upstream claim would need a clean copy of AutoDock Vina 1.2.5 |
| **E1** | `--cluster_ligands --rigid_core` output (`clusters.txt` and `cluster_0_rigidcore.mol2`) is byte-identical across the CPU, CUDA and OpenCL binaries |
| **E2** | `--prepare_tether` output (`aligned.mol2` and `ref.txt`) is byte-identical across the CPU, CUDA and OpenCL binaries |
| **E3** | Tether input with a negative `tol` or a duplicate atom index is rejected by the engine with an error code |

R1 needs a reference binary. The path below is **not upstream**; it is this
project's `93cdc3d-mod` revision, and the variable keeps its name because recorded
claims refer to it:

```bash
STOCK_VINA=/path/to/reference/vina \
  CUDA_REPO=../Vina-CUDA/Vina-CUDA_v1.1 \
  OPENCL_REPO=../Vina-GPU-2.1/AutoDock-Vina-GPU-2.1 \
  bash test/run_tests.sh --engines
```

---

## Benchmark and verification tools (`benchmark/`)

Audit findings that were once listed as "not automated yet" are now runnable
scripts:

| Tool | What it does | Finding it closes |
|---|---|---|
| `test/engine_checks.sh` (**E1/E2**) | Verifies that `--cluster_ligands` and `--prepare_tether` output is byte-identical across the CPU, CUDA and OpenCL binaries | O-5 |
| `benchmark/verify_regen.sh` with `benchmark/stage_plb.sh` | Regenerates the `box.txt` (loose box), `tight_box.txt` (K=8 union plus 5 Å) and `middle_box.txt` (max_span plus 10 Å) definitions from their rule and checks them against `definitions/` | C-5 |
| `benchmark/check_box.sh` | Checks the rotational containment gate, `box_side >= max_interatomic + 2.085 Å`, for every ligand | C-4 |
| `benchmark/stats.py` | Regenerates the McNemar exact binomial p-values, the 95 percent Clopper-Pearson intervals, the `N=63` against `N=59` (`pfkfb3`) distinction, and the `HEADLINE.md` tables from the result CSVs in one command | C-1, C-9, K-1, K-2 |
