# Audit checklist

**Every error class this project found falls inside these five criteria.** Each was discovered the
expensive way — by publishing a number and later retracting it. Any docking claim, from this project or
another, should be checked against all five before it is quoted.

| # | criterion | the failure it catches | where this project failed it |
|---|---|---|---|
| **1** | **Defensible box**, built from the extent of *the molecules being docked* (never a template or reference), with the **rotational containment check** passed: box side ≥ max interatomic distance, ≥ ~2 Å clearance | An oversized box suppresses the blind/untethered arm while leaving tethered arms untouched, inflating any gap between them | The 37 Å frozen box cost 25 points of blind success (VS10). B1/B2 and M8 sized from a *template* ligand (B3/B4). B3's own correction repeated the error |
| **2** | **≥ 5 seeds**, always explicit, never `auto_seed()` | Single-seed numbers are not estimates; blind arms swing ~±9 points | VS6 ran unseeded and its poses are permanently unreproducible. VS10's arm D moved 21 points on one seed. B1 was single-seed |
| **3** | **The statistic measures what the claim asserts** | A number that sounds like the claim but is a different quantity | M8's "reproducibility" was the std of a *scalar distance*, not pose dispersion (§5.1). Pooling 5 seeds × 63 ligands as 315 independent observations inflated every b/c count (VS12) |
| **4** | **Converged search budget, demonstrated not assumed** — success flat and seed spread stable across at least two further doublings | A converged arm compared against an unconverged one | Every published gap (25.1 pts, 13 pts) was measured against an unconverged blind arm (B6/B7) |
| **5** | **Engine-verified** — the result reproduces on at least two independent engines | A silent single-engine defect | CUDA reaches 60.0% on blind where CPU and OpenCL reach 76.4/75.8% with the same flag and units; unexplained (§5.8) |

## The surviving claims, checked

| claim (§) | 1 box | 2 seeds | 3 statistic | 4 converged | 5 engines |
|---|---|---|---|---|---|
| **§4.1** Tether never makes a resolved ligand worse; recovers 9 blind misses (b = 9, c = 0, p = 0.0039) | ✅ tight box, containment passed on all 9 | ✅ 5 seeds, majority vote | ✅ paired McNemar on 63 **independent** ligands | ✅ vs converged blind (exh 16, plateau shown on all 9) | ✅ arm C identical on CPU/CUDA/OpenCL; blind baseline from CPU |
| **§4.2** Arm C insensitive to box, seed, engine, budget; blind sensitive to all four | ✅ measured *across* boxes | ✅ 5 seeds | ✅ the claim is about sensitivity and that is what is measured | ✅ budget sensitivity is one of the four axes (105/105 at both) | ✅ this is the engine axis |
| **§4.3** Tethered pose dispersion sub-0.2 Å on all 20 ligands | ✅ re-measured at tight box (VS13) | ⚠️ **5 seeds, but 3 clusters only** | ✅ mean pairwise pose RMSD — the right quantity, unlike M8's | ✅ tethered arm is budget-insensitive | ❌ **CUDA only.** Not re-run on CPU/OpenCL |
| **§4.4** The strict-form claim is NOT supported (p = 0.607) | ✅ | ✅ | ✅ | ✅ | ✅ |
| **§4.5** Tether reaches higher accuracy at half the search budget | ✅ | ⚠️ **seed 42 only** — a timing measurement, but the accompanying success rates are single-seed | ✅ wall time on identical hardware; the CPU-vs-GPU version was deleted, not caveated | ✅ each arm at its own plateau | ✅ holds independently on CPU **and** OpenCL |
| **§4.6** Scoring function, not search, caps blind at 76% | ✅ | ✅ 5 seeds | ✅ the evidence is success *decreasing* with more search — direct | ✅ measured at 16/32/64 | ⚠️ **CPU only** |

**Three claims do not get a clean sweep, and are marked rather than ticked:** §4.3 is CUDA-only and rests on
3 clusters; §4.5's success column is single-seed (its *timing* claim is sound); §4.6 is CPU-only. None of
these are retracted — they are stated at the strength the evidence supports.

## Two standing rules adopted from these failures

1. **Boxes** are built from the extent of the molecules being docked, never a template, and pass the
   containment check before use.
2. **Blind baselines** are reported at a converged search budget with the setting stated, and the
   convergence is demonstrated across two further doublings — never assumed from a default.
