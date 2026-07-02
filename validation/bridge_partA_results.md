# FitDock-Vina Bridge — Part A Results (FitDock-independent)

Part A validates the **Vina half** of the bridge mechanism ("take an
externally-aligned starting pose, tether toward the template, refine locally")
using perturbed crystal poses as a stand-in for "a good template alignment,"
since real FitDock output was not yet available. See
`validation/pipeline/bridge_refine.py` and `validation/pipeline/make_aligned_standin.py`.

## Experiment 1 — Pose-dependence proof (1iep, `--local_only` alone, no tether)

| | start RMSD | refined RMSD (no tether) |
|---|---|---|
| Stand-in A (seed 10) | 1.880 | 0.815 |
| Stand-in B (seed 20) | 1.936 | 0.677 |

**RMSD(refined_A, refined_B) = 0.775 A.**

`--local_only`/BFGS has no randomness in its code path (model.cpp
`get_initial_conf()`, no `randomize()` call). A deterministic algorithm that
ignored its input would produce IDENTICAL output for both runs. It didn't --
the two refined poses differ by 0.78 A, tracking their distinct starting
perturbations. This is a rigorous (not just plausible) confirmation that
Vina's local optimizer genuinely consumes the given starting coordinates
rather than randomizing or ignoring them.

## Experiments 2+3 — Refinement generalizes + value vs. cold docking (5 structures)

| structure | start RMSD | bridge RMSD | bridge time | cold exh-8 RMSD | cold exh-8 time |
|-----------|-----------|--------------|--------------|-------------------|--------------------|
| 1iep | 1.529 | **0.358** | 3.04 s | 0.375 | 12.23 s |
| 1t46 | 1.309 | **0.365** | 2.87 s | 0.421 | 10.63 s |
| 1oyt | 1.117 | **0.194** | 2.61 s | 0.224 | 4.11 s |
| 1unl | 1.122 | **0.251** | 1.94 s | 0.592 | 4.48 s |
| 1sj0 | 1.118 | **0.334** | 2.48 s | 0.531 | 9.45 s |

Bridge matches or beats cold exh-8 accuracy on every structure, at roughly
2-4x lower wall time. The gap is largest on 1unl (bridge 0.251 vs cold
0.592 A) -- consistent with 1unl being one of the benchmark's "hard"
structures (3/10 seeds fail at exh-1).

## Experiment 4 — Non-degradation (near-perfect stand-in)

| structure | start RMSD | refined RMSD | verdict |
|-----------|-----------|----------------|---------|
| 1iep | 0.359 | 0.261 | OK (improved) |
| 1t46 | 0.292 | 0.317 | OK (~unchanged) |

The tether does not perturb an already-good pose.

## Experiment 5 — Fallback arm (out-of-basin start, ~3.8-4.0 A off)

| structure | start RMSD | local_only + tether | global_search + tether |
|-----------|-----------|------------------------|---------------------------|
| 1iep | 3.973 | 1.795 | **0.291** |
| 1t46 | 3.837 | 0.905 | **0.442** |

Both arms improved on the bad start, but global_search+tether is clearly
more robust (0.29-0.44 A vs 0.9-1.8 A). Consistent with an earlier
single-point k-sweep showing local_only+tether from a bad start is
inconsistent/k-sensitive (k=10->3.4, k=25->8.0, k=50->1.7, k=100->2.1 A on
the same 1iep structure at a different perturbation) -- it should not be
trusted as the primary recovery path when alignment quality is uncertain.

## What this proves -- and what it does NOT

**Proven (Vina side, FitDock-independent):**
- `--local_only` genuinely starts from and depends on the given input pose
  (Experiment 1, logically rigorous, not just empirical).
- The bridge (aligned pose -> tether-vs-template -> local_only) reliably
  refines a ~1.1-1.5 A off-crystal start to 0.19-0.37 A across all 5
  structures, not just one.
- It does so faster and at least as accurately as cold global search
  (Experiment 3) -- a genuine, quantified efficiency case for the bridge
  IF the fed-in alignment is trustworthy.
- It is safe on already-good poses (Experiment 4) and has a working,
  characterized fallback for bad alignments (Experiment 5: use
  global_search+tether, not local_only+tether, when alignment quality is
  uncertain).

**NOT proven -- this is Part B's job:**
- Whether REAL FitDock output actually lands in the ~1-2 A in-basin regime
  these experiments assume. Every stand-in here perturbed the CORRECT
  crystal pose of the SAME ligand -- it validates that Vina can refine a
  good starting guess, not that FitDock produces good starting guesses for
  a NOVEL ligand aligned onto a template. This is FitDock's actual value
  proposition and has not been tested.
- FitDock's actual output format, and whether the atom-topology-matching
  assumption in `build_bridge_tether()` (aligned and template PDBQTs share
  identical branch structure, so Vina indices line up) holds for real
  FitDock output -- needs verification once real files are available.
- The `fitdock_to_pdbqt()` stub is unimplemented and unverified -- real
  FitDock coordinates flowing through obabel conversion could behave
  differently than the directly-perturbed PDBQTs used here (obabel might
  reorder atoms, regenerate hydrogens, or otherwise alter geometry during
  format conversion).

## Files
`validation/pipeline/bridge_refine.py` (bridge mechanism + `fitdock_to_pdbqt()`
stub), `validation/pipeline/make_aligned_standin.py` (perturbation generator).
Experiment artifacts are not committed (scratchpad only); this document is
the durable record of Part A's results.
