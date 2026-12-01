# THE CANONICAL NUMBERS

**This file is the single source of truth. If a number appears in an older document and not here, it is
superseded. Every retracted number is listed in §5 with the reason — check §5 before quoting anything.**

Last updated: **W7 (two regimes — read §13 first, then §12, §11 and §9).**

> **§11 re-scores every pose by what it touches instead of by RMSD**, because "RMSD ≤ 2.0 Å" is a
> convention and a structural reader checks contacts. The arm C vs blind comparison survives unchanged;
> the external 36.3-point gap does **not** survive as a structural claim; and one measure — **polar
> contact recovery** — is robust to every threshold tried and becomes the headline, *but only with a
> verified reference*: §11.6 shows the automatic pipeline's template carries its own error into the
> tether. Read §11.7 for what moved.
>
> **§12 then raises the series count from 9 to 14** — the audit's binding limitation. The design floor
> drops from 0.0625 to **0.0020**, so it no longer limits anything, and **at the shipped defaults** the
> comparison is **still not significant at the series level (p = 0.1055)**: 8 of 10 informative series
> favour the tether and **2 oppose**. That is now a statement about the effect rather than about the
> sample. The molecule-level p falls to 0.0043 and must not be quoted; §12.2 says why.
>
> **Two of those numbers change once §13.4 is read, and one of the two opposing series was an artifact.**
> `pfkfb3`'s −2 is two *alignment refusals* — no docking attempted — and both recover under
> `--tether_resolve_tol 0.5 --scaffold_strict` (§13.4.2), leaving **one** series that genuinely loses
> accuracy out of fourteen. Re-run under that configuration on all 14 series (§13.4.3), the result is
> **92/98 vs 75/98, +17.3 pt, nominal p = 0.0430** against a floor of 0.0039 — eleven times the floor,
> the project's first *accuracy* result under 0.05 at the correct unit, every value pre-registered. It
> is **nominal**: no multiplicity correction, and it does not clear §4's corrected α of 0.00625. It is
> also **not the shipped behaviour**. Quote it the way §13.4.3's box quotes it or not at all.
>
> **26 November: the one remaining losing series was an artifact too — this time in shipped C++.**
> `hif2a`'s two losses were not bad dockings either. Its rigid core is a bare benzene ring, so all 24
> scaffold matches superpose to within 1e-4 Å of each other and `prepare_tether` was choosing between
> them on noise: for `lig_156` the chosen match beat the correct one by **0.00008 Å** of scaffold RMSD
> and placed the whole molecule **9.84 Å** from the crystal pose, with every anchor sitting 2.8 Å — one
> benzene diameter — from where the crystal puts that atom. The published runs recorded it in plain
> sight: `nviol 6`, penalty 47–72 kcal/mol, affinity −2.4 kcal/mol where the series' other ligands
> score −11. With the symmetry gate added to `prepare_tether.cpp` (row 20) the same recipe gives RMSD
> 0.374–0.481 Å, **0 violations, penalty 0.0000** on 10/10 cells, so `hif2a` is **7/7** and **no series
> loses accuracy out of fourteen**. The two numbers above become **91/98** at the shipped defaults
> (p = 0.0430) and **94/98, +19.4 pt, +8/−0** under the two knobs. Do not read that as a stronger
> result: its p is **0.0078, which is exactly the attainable floor for 8 informative series**, so it is
> once again a statement about the sample rather than the effect. And read row 22 first — the series
> count itself is not stable under an arbitrary file ordering.
>
> **§13 describes two regimes. Its explanation of them was withdrawn on 25 November.** ~~The tether's
> per-series benefit is predicted by how badly blind docking does (ρ = −0.886, permutation p = 0.0001).~~
> **That correlation is a coupling artifact** — the net is `arm C − blind`, so it was correlated against
> its own subtrahend; under the correct null the expected ρ is −0.875 and p = 0.447, and the direct
> arm-to-arm correlation is **+0.047**. Five of the fourteen series are at 7/7 blind, where a gain is
> *arithmetically impossible*. See the retraction box at the head of §13.
> What remains is description: where blind fails the tether rescues the series (`cdk2`, `cdk8`: blind
> 28.6 % → 100 % / 85.7 %); where blind already succeeds on every ligand it costs two (`pfkfb3`,
> `hif2a`). A pooled average over both regimes cannot be significant, and a larger sample would add
> more of both — but "regime" here is a label for that description, not a mechanism this document has
> established. **§9.5.4** adds the matching caveat for the
> reproducibility claim: its significance holds on CUDA/9 and CPU/14 but **not** on CPU/9.

> ⚠️ **§§4–5 of this file were all measured on the pre-fix CUDA build.** §1.1 says exactly which files
> that is (every `vs*` and `b3` file, i.e. almost all of them) and §9 re-measures them. Three of the four
> headline statements change: the **p = 0.0039** of §4.1 becomes **p = 0.3125** at the cluster level, the
> **p = 4.18 × 10⁻⁷** "significantly harmful" of §4.7 becomes **p = 0.2188 / 1.0000**, and three of the four
> axes of §4.2 are withdrawn outright. **Quote §9.8, not §4.1.**

Backing data, pre-fix: `results/b6_convergence.csv`, `results/vs11_blind_three_box.csv` (1080 rows),
`results/vs11_arms_tight.csv` (945 rows), `results/vs12_resolve_tol_sweep.csv` (3150 rows),
`results/vs13_pose_dispersion_tight.csv`, `results/vs11_templates_seed*.txt`.
Backing data, post-fix: `forum/data/wave4/vs11/` + `forum/LEDGER.jsonl` (`w4.*` ids).

**VS12 stated "no measurements remain that would change these conclusions". That was wrong, and VS13
disproved it within one milestone:** re-measuring pose dispersion at the canonical box cut the
reproducibility ratio from 47× to 15.6×. The claim was made about the *PLB* numbers, which do hold up, but
it was written into a file that also carries inherited pre-box-change claims. **§8 now lists every claim
that has not been re-measured since the box change** — that list, not a blanket assurance, is the honest
statement of what is outstanding.

**Before quoting anything here, see [`AUDIT_CHECKLIST.md`](AUDIT_CHECKLIST.md)** — the **six** criteria
every claim in §4 is checked against, and the three that do not get a clean sweep. Criterion 6, **unit of
analysis**, was added in W4 and is the one that cost §4.1 and §4.7 their p-values.

---

## 1. Configuration these numbers were produced in

| setting | value |
|---|---|
| engine | **not one engine — see §1.1.** Every `vs*`/`b3` number is CUDA (`Vina-GPU-2-1-CUDA`, `--rilc_bfgs 0`, `--thread 8000`) on the **pre-fix, racy** build (§5.8); only `b4`/`b6`/`b8`/`p1` vary the engine, and they say so in an `engine` column |
| ligand prep | Meeko from SDF (`mk_prepare_ligand.py`) |
| seeds | **42, 7, 1234, 99, 2718** — always explicit, never `auto_seed()` |
| box | **tight** = `definitions/tight_boxes.txt` (K=8 union extent + 5 Å) |
| benchmark set | `definitions/<target>_c0_members.txt`, K = 8 per cluster, 9 clusters |
| search depth | default (per-ligand heuristic; measured median 11) |
| tether | `--tether_k 5`, `--tether_tol 0.5`, rigid-core reference |
| resolve guard | `--tether_resolve_tol` **default 0.3** on all three engines (ported to CUDA/OpenCL in VS12). A **separate** ambiguity guard is still hard-coded at **0.5 Å** and becomes binding above ~0.75. |

Blind arm = 72 ligands × 5 seeds = 360 runs. Template arms dock members 2–8 (the first member supplies
arm C's template), so 63 ligands × 5 seeds = 315 runs each.

### 1.1 Which engine produced which number (resolves W2-A1)

**Verdict: the W2-A1 prediction was correct, and it is worse than the prediction.** Every docking call in
`blind.sh`, `armcd.sh`, `sweep.sh`, `disp.sh` and `b1_rerun.sh` goes through `$G`, i.e. the CUDA binary.
`$V` (CPU `vina`) appears in those five scripts **only** for `--prepare_tether` reference generation,
never for a docking run. So the whole `vs9`/`vs10`/`vs11`/`vs12`/`vs13`/`b3` family — and with it
§4.1, §4.2's box and seed rows, §4.3, §4.4, §4.7 and §5.2 — is **pre-fix CUDA**, measured on a build
carrying the three defects §5.8 fixes:

1. the shared-memory race in `bfgs_optimized` (`g_new`/`x_new`/`g_orig`/`x_orig`/`p` declared `__shared__`
   while the `--rilc_bfgs 0` path runs 32 independent Monte-Carlo trajectories per block),
2. the stale rotation origin, and
3. the discarded host-side refinement result.

| file family | engine column? | engine actually used | status |
|---|---|---|---|
| `vs9_per_ligand`, `vs10_*`, `vs11_*`, `vs12_*`, `vs13_*`, `b3_b1_rerun_tight` | **no** | CUDA, `--rilc_bfgs 0` | **pre-fix — do not quote without the re-measurement** |
| `b4_b1_rerun_union` | yes | cuda 320 / cpu 64 / opencl 64 | CUDA rows pre-fix |
| `b6_convergence` | yes | cpu 994 / cuda 360 / opencl 360 | CUDA rows pre-fix |
| `p1_cross_engine_scope` | yes | cpu 135 / cuda 135 / opencl 135 | CUDA rows pre-fix |
| `b8_same_engine_timing` | yes | cpu 30 / opencl 30 | no CUDA rows — unaffected |

Per-arm configuration, stated honestly:

| arm | engine | budget knob |
|---|---|---|
| blind / arm A, in the `vs*` families | CUDA, `--rilc_bfgs 0 --thread 8000` | GPU search depth (no `--exhaustiveness`) |
| blind / arm A, in `b6` and `p1` | cpu / cuda / opencl, per row | CPU rows carry an explicit `--exhaustiveness` |
| arm C / D / Df | CUDA, `--rilc_bfgs 0 --thread 8000` | GPU search depth |
| W4 re-measurement (§9) | **post-fix** CUDA; CPU `--exhaustiveness 16` for the engine row | stated per table |

**The second half of W2-A1 — "§4's reference arm is CPU `--exhaustiveness 16`" — was wrong when written.**
It is true of `b6`/`p1` only. The reference arm of §4.1 is CUDA, the *same* engine as the tethered arm,
which is the one piece of luck in this: the defect hit both arms of §4.1, so it biased the comparison
less than it biased any absolute rate.

**What it changes:** the “✅ engine” tick in `AUDIT_CHECKLIST.md` is unearned for §4.1, §4.2, §4.3,
§4.4, §4.7 and §5.2 — not for §4.3 alone. §9 re-measures them.

## 2. Metric definitions

- **PRIMARY — whole-molecule RMSD.** Heavy-atom RMSD of the top-scoring pose to the crystal pose:
  `obrms -f <id>.sdf <pose>.mol2`, in place, **no `-m`**. Success = **< 2.0 Å**. This is what VS6 used and
  what the reference paper's Eq. 4 defines success on. *All headline numbers below are this metric.*
- **SECONDARY — rigid-core RMSD.** Core coordinates in the absolute receptor frame (no superposition),
  extracted with a self-referential `vina --prepare_tether --prepare_batch`. Success = < 2.0 Å.
  A pose can have a correct core and a wrong tail, so the two metrics **disagree** and are always reported
  together.

## 3. Refusal accounting — three numbers, and which one to quote

A tethered ligand can fail before docking: the reference may not resolve (0.3 Å guard) or the scaffold may
never have matched. That is not a docking failure, so success rate is ambiguous unless the denominator is
stated. Three conventions:

- **attempted-only** — successes ÷ ligands the tether actually fired on. *Flatters the method*: silently
  drops the hard cases.
- **strict** — successes ÷ all ligands, refusal counted as failure. *Penalises* the pipeline for ligands it
  never claimed to handle.
- **fallback-to-blind** — refused ligands are docked blind instead and scored normally. **Quote this one.**
  It is the only convention describing an achievable operational outcome: a real screen that cannot resolve
  a tether docks the ligand blind rather than discarding it.

## 4. THE NUMBERS — what survives, in order of strength

**All comparisons are majority-vote (each ligand = one outcome, successful in ≥ 3 of 5 seeds → **63
ligands in 9 protein clusters** — 63 *ligands*, which is NOT 63 independent units, see the box below)
against the CONVERGED blind baseline (§5.6): CPU `--exhaustiveness 16`. That baseline
has two denominators, and they are NOT interchangeable — the arm C b/c counts below are ligand-level, so
they pair against the ligand-level number:**
- **run-level: 275/360 = 76.4%** (360 blind runs, for pooled rate reporting);
- **majority-vote, ligand-level: 50/63 = 79.4%** (63 ligands — **this is the baseline for every
  b/c comparison in §4**).

> ### ⚠ UNIT OF ANALYSIS — read this before quoting any p-value in §4
>
> The 63 ligands are **9 clusters × 7 analogs** (members 2–8 of one congeneric series per protein;
> member 1 supplies arm C's template). Analogs inside a cluster share a receptor, a box, a scaffold and a
> preparation pipeline, so they are **not independent trials**. Every p-value printed in §4 is a
> **molecule-level** statistic that treats them as independent, and is therefore **optimistic**.
>
> The cluster-level counterparts — exact sign-flip (Fisher randomisation) over the 2⁹ sign assignments of
> the 9 per-cluster paired differences, plus a paired t on those 9 cluster deltas — are computed by
> `python3 benchmark/stats.py` §7 and are quoted inline beside every molecule-level p below.
> **Where the two disagree, the cluster-level number is the defensible one.** Measured ICC on the arm-C
> strict vector is **+0.48**, a design effect of **3.9** and an effective sample size of **~16, not 63**
> (`stats.py` §6); even the best-behaved vector (arm C fallback, ICC +0.04) is flattered only because it
> sits near a 93.7% ceiling that crushes the variance.
>
> **The design floor, stated once.** With G clusters all leaning the same way the sign-flip test returns
> 2 × (1/2)^G. For G = 9 that is **0.0039** — numerically identical to the molecule-level McNemar p for
> b = 9, c = 0, because both are 2 × (1/2)⁹. So **§4.1's p = 0.0039 is simultaneously the headline value
> and the smallest p-value a 9-cluster design can ever produce.** A headline that lands exactly on its own
> design floor is not evidence of a large effect; it is evidence that the design is saturated. Raising
> significance here needs **more protein series**, not more analogs or more seeds — at ICC 0.48 extra
> analogs add almost nothing to N_eff.

Convergence is demonstrated on all 9 clusters (§5.6, §5.7) — never quote a default-budget blind number.

> ✅ **RESOLVED — both problems are fixed and the pair is now 90.5 % / 93.7 %.** See §9.1 for the
> comparison and §9.1.1 for the two accountings.
>
> **(a) The engine.** Re-measured post-fix: strict **84.1 % → 90.5 %**, fallback **93.7 % → 93.7 %**
> (unchanged). **(b) The denominator.** The published fallback vector had 7 of 63 outcomes *copied from
> the reference arm*, 6 of them in `pfkfb3`, so `pfkfb3` carried zero information by construction and the
> honest denominator was 56. With codex's MCS matcher (audit finding C-1) **all 63 are measured** and
> `pfkfb3` becomes informative — and it goes **against** the tether. The prediction said this *"can move
> the headline either way"*; it moved it against.

### 4.1 The tether never makes a resolved ligand worse — and recovers ligands blind docking misses

Arm C (crystal-pose template), fallback accounting, against the converged baseline:
**59/63 = 93.7% vs 79.4%**, paired **b = 9, c = 0**, **McNemar exact p = 0.0039** (molecule level).
Nine ligands recovered, **zero** made worse.

**Cluster level — the form that survives the unit-of-analysis box above.** The 9 recovered ligands sit in
**4 of the 9 clusters**; the per-cluster net differences are
`cdk8 +4, mcl1 +2, shp2 +2, p38 +1, eg5 0, pde2 0, pfkfb3 0, syk 0, tnks2 0` (percentage points per
cluster: mean **+14.3 pts**). So:

| unit of analysis | statement | test | p |
|---|---|---|---|
| molecule (63 ligands) | 59/63 vs 50/63, b = 9, c = 0 | McNemar exact | **0.0039** |
| cluster (9 series) | **4 of 9 clusters improved, 0 worsened**, mean +14.3 pts | exact sign-flip | **0.1250** |
| cluster (9 series) | mean cluster delta +14.3 pts | paired t, df = 8 | **0.0667** |

**Molecule-level significance does not survive clustering**, and it cannot be rescued on these data: with
only **4 informative clusters** the sign-flip floor is 0.1250, so **no cluster-level p below 0.1250 is
attainable here whatever the effect size.** The cluster bootstrap 95% CI of the rate difference is
`[+3.2, +28.6] pts`, but it is uninformative about the null (no cluster goes the other way, so only 0.5% of
resamples reach 0) and is reported for magnitude only.

**What is therefore quotable without an independence assumption:** *the tether recovers ligands blind
docking misses in 4 of 9 protein series, changes nothing in 5, and loses a ligand in none* — a direction
and a count, not a p-value. This is still the strongest surviving result; the **p = 0.0039** attached to it
is not.

### 4.2 Arm C is insensitive to box size, seed, engine and search budget; blind is sensitive to all four

A result in its own right — it does not depend on beating any baseline, and it is the cleanest thing in
this project.

> ✅ **RESOLVED by §9.3.** Three of the four axes below are withdrawn for the blind arm: box
> (+25 pts → **2.8 pts**), seed (25 pts → **2.8–6.9 pts**), engine (19 pts → **1.4 pts, 2 ligands**).
> The budget axis survives only as a run-level effect in 1 of 3 clusters. The arm C half of every row is
> **confirmed and strengthened** (0 divergent ligands across boxes and engines). **Read §9.3.**

| factor | arm C | blind |
|---|---|---|
| **box size** | ±1 pt (VS10); 92.7 → 93.0% across the whole resolve sweep | 34% → 59% frozen → tight (+25) |
| **seed** | spread 1.6–4.8 pts | spread up to 25 pts unconverged |
| **engine** | **identical on all 9 clusters**, CPU = CUDA = OpenCL = 53/63 (§5.5) — pre-fix CUDA | CPU 76.4 / OpenCL 75.8 / **CUDA 60.0** (§5.6) — **pre-fix CUDA; this row is the one the §5.8 fix attacks, see W2-A5 and §5.5** |
| **search budget** | **105/105 = 100%** at both exhaustiveness 8 and 16 (§5.6) | 75% → 88% from 8 → 16 on syk |

### 4.3 Tethered pose reproducibility is 0.128 Å mean (< 0.20 Å on 16/20, < 0.35 Å on 20/20)

> ✅ **RESOLVED by §9.5.** Re-measured on the fixed engine: the tethered arm is **tighter**, not
> unchanged — pooled mean 0.128 Å → **0.0562 Å**, < 0.20 Å on **20/20** instead of 16/20, max 0.320 Å →
> **0.157 Å**. The ratio falls 15.6× → **5.65×** (per-cluster 1.9–7.4×) and should be quoted as a range
> — **and §9.5.3 then extends the measurement from these 3 pilot clusters to all 9**, where the paired
> ratio is **4.21×** over a range of **0.5–15.2×**, 59/60 ligands are under 0.20 Å, and the comparison
> becomes the project's only cluster-level significant result (p = 0.0117). Read §9.5.3, not this box,
> for the dispersion numbers
> or not at all. **The numbers in this subsection are superseded; read §9.5.**

Mean pairwise seed-to-seed core RMSD is **< 0.20 Å on 16/20 ligands and < 0.35 Å on all 20/20 ligands**
(median 0.111 Å, mean 0.128 Å, range 0.017–0.320 Å on the tight box; mean 0.084 Å on the frozen box).
Box-independent. The tethered-vs-blind *ratio* is quoted only as a per-cluster **range, 6–40×** (§5.2),
never as a point estimate.

### 4.4 What is NOT supported: the strict-form claim

> **Tethering does not reach statistical significance over blind docking on strict accounting when both
> are measured at a converged search budget.**
> - On all **N = 63** analogs (where 4 `pfkfb3` near-scaffold analogs had `status=no_output` in pre-fix
>   batch staging and were counted as failures): Arm C strict **53/63 = 84.1%** vs converged blind
>   **50/63 = 79.4%** (**b = 9, c = 6, McNemar exact p = 0.607**).
> - On the **N = 59** analogs that were actually staged and docked (excluding those 4 `pfkfb3` `no_output`
>   analogs; audit finding C-1): Arm C strict **53/59 = 89.8%** vs converged blind **46/59 = 78.0%**
>   (**b = 9, c = 2, McNemar exact p = 0.0654 — marginal, still > 0.05**).
> *(Note: `--prepare_tether --prepare_batch` now includes connected partial-scaffold matching via
> `--scaffold_min_frac 0.7`, aligning all 7/7 `pfkfb3` analogs at 0.06–0.08 Å scaffold RMSD.)*

**Cluster level.** Both strict variants are further from significance at the cluster level than at the
molecule level, i.e. clustering does not rescue the strict claim either:

| basis | molecule level | cluster nets (pts) | sign-flip | paired t (df = 8) |
|---|---|---|---|---|
| **N = 63** | b = 9, c = 6, p = 0.607 | cdk8 +4, mcl1 +2, shp2 +2, p38 +1, **pfkfb3 −6**, rest 0 | **p = 0.8125** | p = 0.724 |
| **N = 59** | b = 9, c = 2, p = 0.0654 | cdk8 +4, mcl1 +2, shp2 +2, p38 +1, **pfkfb3 −2**, rest 0 | **p = 0.5625** | p = 0.558 |

The N = 59 variant's "marginal" molecule-level 0.0654 is **0.5625** once the unit of analysis is the
protein series — an order of magnitude away from significance, and the 5 informative clusters put the
attainable floor at 0.0625 anyway. (`stats.py` §7; mean cluster delta +4.8 pts at N = 63, +6.9 pts at
N = 59, cluster-boot 95% CI `[−22.2, +25.4]` and `[−3.9, +27.0]`.)

The 4.7-point strict margin is inside the noise. Every larger gap this project has published
(25.1 points, 13 points) was measured against an unconverged blind arm; see §5.6 and the retraction table.

### 4.5 The compute-cost argument — same engine, same hardware

Each arm is run at the budget where it plateaus: **blind at exhaustiveness 16, arm C at exhaustiveness 8**.
Same engine, same machine, same thread count, seed 42, on cdk8 + mcl1 (the two hardest clusters).
Data: `results/b8_same_engine_timing.csv`.

| engine | arm | budget | s / ligand | success (these 2 clusters) |
|---|---|---|---|---|
| **CPU** (8 threads) | blind | 16 | **7.97** | 5/16 = 31% |
| **CPU** (8 threads) | arm C | 8 | **3.93** | 12/14 = 86% |
| **OpenCL** (one GPU) | blind | 16 | **2.81** | 7/16 = 44% |
| **OpenCL** (one GPU) | arm C | 8 | **1.71** | 12/14 = 86% |

**The tether reaches higher accuracy at half the search budget on identical hardware — 2.03× less wall time
on CPU, 1.64× on OpenCL.** The claim holds on both engines independently, so it is a property of the search
budget, not of the device. CUDA is excluded: it is documented as defective on the blind arm (§5.8).

*The success column is for these two clusters only, chosen because they are the hardest; the project-wide
rates are in §4.1–4.4. Only the timing ratio is being claimed here.*

### 4.6 The scoring function, not the search, is what caps blind docking at 76%

**cdk8 and mcl1 both get *worse* with 4× more search** — cdk8 22 → 20 → 20%, mcl1 52 → 52 → 48% at
exhaustiveness 16 → 32 → 64 (§5.7) — the same signature VS10 recorded for cdk8 at depth 48. A search that
is working correctly and still returns poses further from the crystal is finding the scoring function's
global minimum *more reliably*, and that minimum is not the crystal pose. **These are scoring-function
failures, not search failures.**

This is why converged blind sits at **76%** rather than climbing toward the tethered arm's 84%: the
remaining ~24% is not reachable by searching harder, because the target the search is optimising is wrong
on those systems. **The tether cannot fix it either** — it constrains *where* the core sits but still scores
the substituents with the same function, which is why arm C is 84% and not higher, and why loosening the
resolve guard buys nothing on mcl1 (§4.7).

**Three separate puzzles, one cause.** cdk8's failure of the VS6 consensus selection rule (the rule looks
for agreement among blind poses; if the scoring minimum is consistently wrong, the poses agree on the wrong
answer — VS6 recorded cdk8 as the rule's worst case), cdk8/mcl1's negative response to more search, and the
ceiling on converged blind are all the same defect seen from three directions.

### 4.7 Without a validated template (arm D — template chosen by VS6's consensus rule)

**`--tether_resolve_tol` controls the coordinate-resolution guard that decides whether a transferred tether
is accepted at all. It is not a tuning knob for accuracy — it is a filter, and its setting changes the
answer.** The whole curve (VS12; 5 seeds, 63 ligands per cell):

> ✅ **RESOLVED (W2-A2) — re-measured end to end on the fixed engine; see §9.6 for the full table.**
> The five-row sweep below is PRE-FIX CUDA and is superseded. Post-fix, arm D, 301 cells per tolerance:
> refusals **34.9 % → 12.6 % → 1.0 %** at tol 0.3 / 0.5 / 0.75, saturating at 0.75; the 102 cells the
> 0.3 default refused succeed at **82.4 %** once admitted (median RMSD 0.67 Å) against an **89.3 %**
> baseline; and the 196 cells that already resolved **never change status at any tolerance**
> (14 of them shift RMSD by ≤ 0.06 Å; corrected 25 November, see §9.6). The gain lands
> in exactly the three series §9.2 named (pde2, pfkfb3, tnks2 → 100 %). Cluster-level +26.7 pt, sign-flip
> **p = 0.2500** with 3 informative clusters of 9 — the floor for 3, not significance.
>
> **The recorded prediction was wrong, and the published column it was compared against was wrong too.**
> - *The prediction* said the `refused` column would move **< 5 points** because refusal is a geometry
>   decision, not a search decision. On the same ligand set and the same definition it moved **14.6
>   points** (44.6 % → 30.0 % at tol 0.3). The premise was right; the conclusion did not follow, because
>   **arm D's tether reference *is* a blind-docked pose.** The pre-fix blind poses came from the racy
>   build, sat further from the analog's geometry, and therefore pushed more reference atoms outside the
>   tolerance. Refusal is decided by geometry — but for arm D that geometry is the output of a search.
>   `syk` is the clearest case: **35/35 refused before, 0/35 after.** This is the same error I made in
>   §9.5 (predicting the tethered dispersion arm would be unchanged; it halved): both times I
>   underestimated how far the race propagated.
> - *The published column* reported 52 % / 30 % / 15 % / 13 % / 13 %. Reproducing it shows it was
>   `(skipped_unresolved + no_output) / 315` — it **added 20 `no_output` cells, an infrastructure
>   failure, into a geometry-refusal rate.** That is this project's own audit criterion C-1 (ERROR ≠ FAIL)
>   violated in its own table. The geometry-refusal-only rates were 46.0 / 23.5 / 8.9 / 6.3 / 6.3 %.
> Ledger `w5.a2-tahmin-tutmadi`, `w5.a2-oynama`, `w5.a2-eski-kolon-erortoplami`, and the post-fix set
> `w5.a2-*`, all PASS.

**Superseded table (pre-fix CUDA; `refused` conflates ERROR with FAIL — see the box above):**

| tol | refused | attempted-only | strict | **fallback** | fallback b/c | fb spread |
|---|---|---|---|---|---|---|
| **0.3** (default) | 52% | 76.0% | 36.2% | **66.0%** | 34 / 12 | 9.5 |
| 0.5 | 30% | 72.4% | 50.8% | 68.9% | 51 / 20 | 11.1 |
| 0.75 | 15% | 77.2% | 65.4% | **74.3%** | 68 / 20 | 12.7 |
| 1.0 | 13% | 77.8% | 67.9% | **74.3%** | 68 / 20 | 12.7 |
| 1.5 | 13% | 77.8% | 67.9% | **74.3%** | 68 / 20 | 12.7 |

Arm C over the same sweep is **nearly flat** (refused 11% → 8%, fallback 92.7% → 93.0%, c = 0 throughout):
**the guard costs almost nothing when the template is good, and a great deal when it is not.**

**The 0.3 default carries no information about whether a transfer succeeds.** Ligands it *admitted* succeed
at **76.0%** (114/150); ligands it *rejected* but that resolve at 1.0 succeed at **80.0%** (100/125). That
4-point difference is **not significant**: two-proportion z-test, pooled p̂ = 0.778, SE = 0.050,
**z = 0.80, p = 0.43**. Admitted and rejected ligands succeed at statistically indistinguishable rates, so
**the guard is useless as a filter** — it discriminates nothing. (An earlier draft called it
"anti-correlated with success"; the direction claim is not supported by n = 275 and has been withdrawn. The
uselessness conclusion is unchanged.) The curve **saturates at 0.75–1.0** because a *separate*, still
hard-coded **0.5 Å ambiguity guard** (nearest vs second-nearest atom) becomes binding.

**Majority-vote, paired against blind (63 ligands in 9 clusters — molecule-level counts; cluster-level counterparts are given after the table).** *Multiplicity:* the sweep runs
**4 distinct tolerance levels** (1.0 and 1.5 are identical rows) **× 2 accounting bases = 8 distinct
tests**, and the tolerance level quoted below **was chosen after seeing the sweep**, so no p-value here may
be read at a nominal α = 0.05. Bonferroni/Holm across the 4 distinct **fallback** tests alone gives
**α = 0.0125**; across the full family of 8, **α = 0.00625**.

| | vs default blind (exh 8, 38/63) | vs converged blind (exh 16, 50/63) | corrected α | passes? |
|---|---|---|---|---|
| **tol 0.3** strict | 33.3% (21/63), b=4 **c=21**, p=0.0009 | 33.3% (21/63), b=3 **c=32**, p=**4.18×10⁻⁷** | 0.00625 | molecule level **yes**; **cluster level NO** (sign-flip p = 0.0547) |
| **tol 0.3** fallback (Rule 1: `skipped_unresolved` only) | 57.1% (36/63), b=4 c=6, p=0.754 | 73.0% (46/63), b=3 c=7, p=0.344 | 0.0125 | no |
| **tol 0.3** fallback (Rule 2: all `status!=ok`) | 63.5% (40/63), b=4 c=2, p=0.688 | 79.4% (50/63), b=3 c=3, p=1.000 | 0.0125 | no |
| **tol 1.0** strict | 69.8% (44/63), b=14 c=8, p=0.286 | 69.8% (44/63), b=3 c=9, p=0.146 | 0.00625 | no |
| **tol 1.0** fallback (Rule 2: all `status!=ok`) | **76.2%** (48/63), b=14 c=4, p=0.031 | **76.2%** (48/63), b=3 c=5, p=0.727 | 0.0125 | **no** |

*(Reproduced by `python3 benchmark/stats.py`; see audit findings K-1 and C-9. The 0.5 Å ambiguity guard is now configurable via `--tether_ambiguity_tol` across all three engines, audit finding O-1.)*

**Correction to the strict row (audit finding R-8).** The two-sided exact binomial p for `b = 3, c = 32` is
**4.177×10⁻⁷**, not the 2.5×10⁻⁷ an earlier draft printed. No standard variant yields 2.5×10⁻⁷
(one-sided 2.09×10⁻⁷; `b=3,c=33` two-sided 2.27×10⁻⁷; χ² with continuity correction 2.21×10⁻⁶; χ²
uncorrected 9.49×10⁻⁷). The "Reproduced by `stats.py`" line above was therefore **not** true of that one
cell; it is now, because `stats.py` §7 prints p in scientific notation below 1e-4 instead of rounding it to
`0.0000`, which is what masked the mismatch. The conclusion is unchanged — both values are astronomically
small at the molecule level.

**But at the cluster level the harm claim does not stand.** Arm D strict's per-cluster nets are
`pde2 −7, syk −7, tnks2 −7, pfkfb3 −6, mcl1 −3, cdk8 −2, p38 +1, shp2 +2, eg5 0` — **8 of 9 clusters
informative, 7 of 8 negative, mean −46.0 pts**, and yet the exact sign-flip p is **0.0547**, nearly nine
times the Bonferroni/Holm-corrected α = **0.00625** demanded by this table's own multiplicity argument.
(Paired t on the cluster deltas gives p = 0.0299, still above 0.00625; cluster-boot 95% CI
`[−77.8, −12.7]` pts.) The same holds for the `Df strict` variant: 7 informative clusters, mean −42.9 pts,
**sign-flip p = 0.0938**.

**So the one "surviving significant result in arm D" does not survive either.** Nine protein series cannot
produce a corrected-significant result in this family at all: the design floor at 8 informative clusters is
0.0078, which already fails α = 0.00625. The defensible statement is the direction and its size — *arm D
at the shipped 0.3 default is worse than blind in 7 of the 8 series where it changes anything, by a mean of
46 percentage points* — with **no** p-value attached. That is a strong enough claim not to need one.

**Arm D is not distinguishable from blind docking at any resolve-guard setting once multiplicity is
accounted for.** The best cell (0.031) does not survive even the most permissive family of 4, and it sits
on 18 discordant ligands with a post-hoc-selected tolerance. The only surviving significant result in arm D
is the *negative* one: at the shipped 0.3 default, strict accounting, it is significantly **worse** than
blind.

### 4.8 One-line summary

> Converged blind **76.4% run-level / 79.4% ligand-level**. With a validated crystal template, **93.7%
> (fallback) / 84.1% (strict)** — **0 ligands made worse** (fallback, majority-vote vs converged blind) —
> but that is substituent placement given a near-exact core, not general docking, and the *strict* margin
> over converged blind is not significant. With a template chosen automatically, **not distinguishable from
> blind at any resolve-guard setting** once multiplicity is accounted for.
>
> **Significance, both units, in one place.** Fallback: molecule level b = 9, c = 0, **p = 0.0039**;
> cluster level **4 of 9 series improved, 0 worsened, mean +14.3 pts, sign-flip p = 0.1250, paired
> t p = 0.0667**. Strict: molecule level **p = 0.607**, cluster level **p = 0.8125**. **Quote the
> cluster-level form.** The molecule-level 0.0039 is also exactly the floor a 9-cluster design can reach
> (2 × (1/2)⁹), so it carries no information beyond "all informative clusters leaned one way".

## 5. SUPERSEDED NUMBERS — do not quote these

| number | status | what was wrong |
|---|---|---|
| **VS6 "28% blind vs 96% template"** | **RETRACTED** | Run **unseeded**; poses permanently unreproducible. 28% sat near the bottom of the blind seed range, and 96% dropped non-alignable members from the denominator. Both halves flattered the result. |
| **VS9 "35% blind vs 85% template"** | **RETRACTED** | Measured in the frozen 37 Å box, which was 90–95% empty and suppressed the blind arm by ~25 points. The template arm was box-insensitive, so the gap was inflated. |
| **The published gap figures: 25.1 points (arm C vs CUDA-default blind) and 13 points (vs CPU exhaustiveness 8)** | **RETRACTED** | Both measured against an **unconverged blind arm**. Against the converged baseline the strict gap is 4.7 points and not significant (p = 0.607). Only the fallback comparison survives (§4.1). |
| **VS12 arm C fallback "b = 21, c = 0, p = 9.5 × 10⁻⁷"** | **SUPERSEDED by B6** | Measured against **unconverged** tight blind (majority-vote 38/63 = 60.3%, CUDA default budget). The converged baseline (50/63 = 79.4%) recovers 12 of those 21 "helped" ligands, so the same comparison becomes **b = 9, c = 0, p = 0.0039** (§4.1). The only change is the baseline; the ligand set, metric and refusal handling are identical (verified from `vs11_blind_three_box.csv` box=tight vs `b6_convergence.csv`). **The live fallback significance is p = 0.0039, not 9.5 × 10⁻⁷.** |
| **Every blind-arm number produced at default search budget (VS9 35%, VS10/VS11 58.9%, VS12's 60.3% majority-vote)** | **SUPERSEDED** | All measured at an unconverged search budget on CUDA. The converged CPU baseline is **76.4%** (§5.6), which cuts the headline gap from 25.1 to 7.6 points and removes significance from the strict comparison (p = 0.61). |
| **VS10 "58% blind vs 84% template"** | **REVISED** | Box and blind number stand (59% on the arm C/D ligand set). The template numbers are superseded by VS11's five-seed values; VS10's arm C/D used a single seed for D and a different tether-input route. |
| **VS10 "arm D fallback 60% vs blind 58% — no benefit"** | **REVISED** | One seed, and the weaker fixed-template variant, at its worst seed. But its *conclusion* was closer to right than VS11's — see the next row. |
| **VS11 "arm D beats blind by +7.0 points"** | **RETRACTED** | Pooled 5 seeds × 63 ligands and treated 315 repeated measures as independent. On 63 majority-vote ligand outcomes the same comparison is b = 4, c = 2, **p = 0.688 — indistinguishable from blind** (and the molecule level is already the generous reading; see the unit-of-analysis box at the head of §4). |
| **VS12 "arm D becomes distinguishable from blind at ≥ 0.75 Å (p = 0.031)"** | **RETRACTED** | Uncorrected, and its tolerance level was selected after seeing the sweep. Family = 4 distinct tolerances × 2 bases; Bonferroni/Holm α = 0.0125 (fallback only) or 0.00625 (full family). 0.031 fails both. **Arm D is not distinguishable from blind at any setting.** |
| **VS12 "the resolve guard is anti-correlated with success"** | **RETRACTED (direction only)** | 76.0% vs 80.0% on n = 275 is z = 0.80, **p = 0.43**. The correct statement is that the guard carries **no information** about transfer success. The conclusion that it is useless as a filter stands. |
| **M8 "competitive with / indistinguishable from" the ssBind reference tools; best-of-5 46%** | **STANDS — with a noted, unverified assumption** | M8's `paper/METHODS.md` builds the box as *"centre = geometric midpoint of B_aligned.mol2; size = longest atom extent + 20 Å"* — the same +20 Å construction VS10 found defective. But **the placement figure comes from the tethered arm, and VS10 measured tethered arms as box-insensitive (±1 point)**, so the box defect does not obviously reach it. Not marked provisional. **Caveat: box-insensitivity was measured on the PLB systems, not on the ssBind systems, and has not been directly verified there.** Note also that if the tethered arm is box-insensitive, a correction would not move this number **in either direction** — an earlier version of this row argued the correction "could only weaken it", which does not follow and is withdrawn. |
| **M8 reproducibility: tethered 0.013 Å vs untethered 0.131 Å, ratio 9.9×, Wilcoxon p = 0.0013** | **STANDS as stated — but it is not a pose-reproducibility claim, and its ratio is an upper bound** | This is the arm-pair that actually contains an untethered arm, so it is the one exposed. Two corrections. **(i) VS12's reasoning that it is safe because it is "within-box paired" was wrong** and is withdrawn: pairing controls for *system* effects, not for an arm's differential sensitivity to box size — precisely the error VS10 diagnosed on PLB, where one box served both arms and the gap still inflated by 25 points. **The direction of the bias in 9.9× is NOT determined.** Two known effects push opposite ways and neither has been quantified: the oversized box *inflates* the ratio (the untethered arm has more room to wander), while the scalar-distance metric *deflates* it (poses equidistant from the reference on opposite sides contribute zero, hiding untethered dispersion). M8's box was also centred on the aligned pose, where the box effect appears to have been small. The earlier "9.9× is an upper bound" wording was a one-directional claim of the same species as "anti-correlated", and is withdrawn. **(ii) The quantity is narrower than "reproducibility" suggests** — see §5.1. |
| **VS11 "`--tether_resolve_tol` missing from CUDA is a defect whose repair would favour the project"** | **RETRACTED (framing)** | Wrong in both directions. The CPU default is *also* 0.3, so CUDA was not behaving differently; and the guard is a **filter**, not a bug. VS12 ported the flag and swept it rather than choosing a value. The filter turns out to be anti-correlated with success (§4.3), which no single chosen setting would have revealed. |
| **VS6 "zero ligands made worse"** | **PARTLY REINSTATED** | False as originally stated (VS9 found c = 10, VS10 c = 18, VS11 c = 26 on the **strict** basis). It **is** true on the **fallback** basis for arm C: **c = 0**. Quote it only with the basis attached. |
| **VS6 "CUDA has no `--seed`"** | **RETRACTED** | Wrong. `--seed` already existed; the check ran the wrong binary path and read empty `--help` output as an absent flag. CUDA is bitwise reproducible when seeded. |
| **VS7 cross-scoring-function decorrelation gate (50% "ambiguous")** | **VOID** | Measured entirely in the frozen box, where vinardo was docking a **different pocket** (core-to-crystal 13–19 Å). In a tight box vinardo scores 7/8. The 2×2 and the gate measured a box artifact. The VS7 refutation is therefore void, which makes cross-SF consensus **UNTESTED** — not reopened, and not supported. The tight-box counter-observation is n = 8, one cluster, one seed, and carries no conclusion of its own. |
| **VS7 "vinardo collapses"** | **RETRACTED** | Same box artifact as above. |
| **VS8 "prep effect = 0"** | **CORRECTED** | The 2×2×2 is not additive. Across the four {engine × metric} cells the obabel-vs-Meeko effect is 0, +1, **−2**, 0, with the −2 in {CUDA, rigid-core} — the canonical cell. Meeko is canonical; obabel writes all-zero partial charges and one fewer torsion. |
| **VS5 "template-selection rule generalizes"** | **RETRACTED** | It does not — ~1/5 in VS5, 3/9 in VS6, and VS11 shows it is not even **seed-stable**: 2–4 distinct templates across 5 seeds on every cluster. |
| **VS4 "tt-crystal 96%, blind 28%"** | **RETRACTED** | Inherited VS6's unseeded run and frozen box. |

### 5.1 Reconciliation: M8's 0.131 Å and VS7 Phase E's 3.97 Å are **not** the same quantity

Recorded so this is never re-litigated. These two numbers look like a 30× contradiction in the same
measurement under the same defective box. They are not in conflict, for **two independent reasons, either
of which alone would produce most of the gap**.

| | M8 (Milestone 8) | VS7 Phase E |
|---|---|---|
| **untethered / blind arm** | `B.pdbqt`, i.e. the analog **pre-aligned onto the reference scaffold**, docked in a box **centred on that aligned pose** with no tether flags. A global search, but tightly centred on a near-native starting geometry. | Genuinely blind CUDA docking, no tether, no pre-alignment. |
| **what the number is** | Median over 16 systems of the per-system **standard deviation, across 7 seeds, of the scalar top-1 RMSD-to-B**. | Per-ligand **mean pairwise in-place core RMSD over the 10 seed pairs**, pooled. Explicitly *not* a std. |
| **n** | 16 systems × 7 seeds; identical quantity for the tethered arm (0.013 Å) | 3 clusters × 7 members × 5 seeds; identical quantity for the tethered arm (0.0842 Å) |

**Verdict: different quantity *and* different starting conditions — not a genuine discrepancy.** VS7's own
record already flagged it ("metric = mean pairwise … **not std** — note when comparing to M8"; "M8's 0.131 Å
untethered implies a near-native/local-search regime"), and that reading is confirmed here from M8's
`METHODS.md`.

**The consequence that matters:** a std of a *scalar distance to a fixed target* is not a measure of pose
dispersion. Two poses on opposite sides of B, equidistant from it, contribute **zero** to M8's statistic
while being far apart. So **M8's 9.9× is a ratio of scalar-distance stabilities, not of pose
reproducibility** — the stronger-sounding reading. VS7 Phase E's 47× is the pose-dispersion measurement,
and it is the one to cite when the claim is "the tether makes docking reproducible" — **but only in the
re-measured, box-independent form below, not at its original 47×.**

### 5.2 Pose reproducibility, re-measured at the canonical tight box (VS13)

VS7 Phase E's 47× was itself measured in the **frozen** box, the same defect this audit existed to find.
Re-measured with VS7's exact design — 3 pilot clusters, members 2..8, crystal-template tether vs blind,
**seeds 1–5**, metric = per-ligand **mean pairwise in-place core RMSD over the 10 seed pairs** — changing
only the box. Per-ligand table: `results/vs13_pose_dispersion_tight.csv`.

| cluster | blind (tight) | tethered (tight) | ratio | frozen (VS7 Phase E) |
|---|---|---|---|---|
| cdk8 | 2.330 Å (n=7) | 0.143 Å (n=6) | 16.3× | 3.135 / 0.116 / 27.0× |
| p38 | 1.081 Å (n=7) | 0.181 Å (n=7) | **6.0×** | 3.728 / 0.098 / 38.1× |
| eg5 | 2.574 Å (n=7) | 0.063 Å (n=7) | 40.5× | 5.051 / 0.043 / 116.9× |
| **POOLED** | **1.995 Å (n=21)** | **0.128 Å (n=20)** | **15.6×** | 3.971 / 0.084 / **47.1×** |

**Only about a third of the 47× survives**, and the ratio should not be quoted as a point estimate at all:
per cluster it runs **6.0× (p38) to 40.5× (eg5)** — a sevenfold spread on three clusters. State it as a
**range**.

> **PRIMARY, box-independent form — quote this.** Tethered mean pairwise seed spread is **< 0.20 Å on
> 16 of 20 ligands and < 0.35 Å on all 20** (range 0.017–0.320 Å; pooled 0.128 Å tight, 0.084 Å frozen).
> *Tethered poses are seed-stable in absolute terms.* This depends on no ratio, no box, and no blind arm.
> (Earlier drafts of this box said "sub-0.2 Å on all 20 ligands", which the stated range 0.017–**0.320** Å
> contradicts on its face; §4.3 was corrected by audit finding K-2 but this box and the paragraph below it
> were not. `stats.py` §5 prints `16/20` and `20/20`.)
>
> **SECONDARY — the ratio, as a range.** Tethered-vs-blind pose-dispersion ratio is **6–40× across three
> clusters** (pooled 15.6×, shown only as a descriptive summary — **not** an estimate with precision).

The 47× is retracted: blind dispersion halves at the tight box (3.971 → 1.995 Å) while tethered is flat, so
that figure was substantially a box artifact as well.

**What survives regardless of box: the tethered arm's absolute stability.** Mean pairwise core RMSD across
seeds is **0.084 Å frozen and 0.128 Å tight** — a *mean* under 0.2 Å in both, with the **per-ligand**
bound being **< 0.20 Å on 16/20 and < 0.35 Å on 20/20** (range 0.017–0.320 Å). *Tethered poses are seed-stable in absolute terms* is a claim that does not depend on
any ratio, on the box, or on the blind arm's behaviour, and it is the form in which this result should be
stated.

## 6. Honest limitations that belong in any write-up

1. **Neither arm is site-naive.** The box is built from crystallographic ligand poses plus a margin, so all
   success rates are an **upper bound** on prospective performance. The tight box uses the K=8 members'
   crystal poses, so it is *more* site-informed than the frozen box, not less.
2. **Arm C's tether is close to the ligand's own answer.** The K=8 crystal cores superpose to 0.03–0.06 Å
   scaffold RMSD, so transferring one member's core position hands each ligand very nearly its own. Arm C
   measures that the tether *machinery* works; it is not a prospective result.
3. **Arm B (self-tether, 93%) is a re-docking upper bound.** It starts from the ligand's own crystal
   conformer restrained to its own core. Never quote it as a screening result.
4. **Arm D's 46% refusal rate is an engine limitation, not chemistry.** `--tether_resolve_tol` was added on
   the CPU build in VS3 because the 0.3 Å coordinate-resolution guard is too strict for real analog
   transfer — **but it was never ported to the CUDA engine**, which is hard-wired at 0.3 Å. Refusal is
   bimodal by cluster (0% on eg5/mcl1/p38/shp2; 83–100% on cdk8/pde2/pfkfb3/syk/tnks2).
5. **Arm D can actively harm.** It is worse than blind on mcl1 (29% vs 49%).
6. **The selection rule is not seed-stable** (§5, VS5 row). Arm D's *fixed-template* variant has a
   22-point seed spread.
7. **n is small, and n is 9, not 63 or 72.** 8 members × 9 clusters; per-cluster rates move in 14-point
   steps at one seed. The **unit of analysis is the protein series**: 9 clusters × 7 docked analogs, with
   ICC up to +0.48 inside a cluster (`stats.py` §6), so the effective sample size of the blind baseline is
   ~25 and of arm C strict ~16. The hard consequence is a **design floor**: an exact sign-flip test on 9
   clusters cannot return a p below 2 × (1/2)⁹ = **0.0039**, and on the 4 clusters that are informative for
   §4.1 it cannot return a p below **0.1250**. **More analogs per series and more seeds cannot fix this;
   only more protein series can.**
8. **The box formula is not validated against the reference protocol.** No copy of the ssBind reference is
   on this machine; whether it matches is **unknown**, not assumed.

## 7. Every caveat a reviewer will raise, largest first — and our answer

| # | Caveat | Answer |
|---|---|---|
| 1 | **Sample size: 9 clusters × 8 ligands = 72 — and the analysis unit is the cluster, not the ligand.** Per-cluster rates move in 14-point steps. An earlier version of this row conceded the sample size while §4 went on computing p-values on 63 *ligands*; those two positions contradicted each other. | Conceded, and it is the binding limitation. **The contradiction is now resolved in favour of this row:** §4 reports molecule-level and cluster-level statistics side by side and instructs the reader to quote the cluster-level form (see the unit-of-analysis box at the head of §4). The consequences are explicit: §4.1's fallback result is **4/9 clusters improved, 0 worsened, sign-flip p = 0.1250** (molecule level 0.0039); §4.4 strict is **p = 0.8125** (molecule level 0.607); §4.7's arm-D harm is **p = 0.0547** against a corrected α of 0.00625. With 9 clusters the attainable floor is 2 × (1/2)⁹ = **0.0039** — effectively **0.0625**, since only 5 of the 9 were informative — so at 9 clusters **no result in this project could be significant at the cluster level by more than a hair**, and several named above are not significant at all. **§12 removes that limitation:** the series count is now **14**, 10 of them informative, and the floor is **0.0020**. The arm C vs blind comparison is still not significant there **at the shipped defaults** (**p = 0.1055**), which is now a statement about the effect rather than about the sample — two series oppose with magnitudes comparable to the positives. **§13.4.2 and §13.4.3 revise this:** one of those two opposing series (`pfkfb3`) opposed only because of alignment refusals, and with both knobs on across all 14 series the comparison reaches **nominal p = 0.0430** at a floor of 0.0039 — eleven times the floor, and the first accuracy result here to fall under 0.05 at the series level. It still does not clear the corrected α of 0.00625 applied below, and it is not the shipped configuration. **One result does clear it:** the pose-dispersion comparison of §9.5.3, at **p = 0.0117** on 9 clusters — three times the floor — which is possible there because the metric is continuous and the effect is 4.2× with 8 of 9 clusters agreeing. It is a reproducibility claim, not an accuracy claim. Nothing here supports per-cluster claims, and nothing here supports a molecule-level p-value as the headline. |
| 2 | **The blind baseline is protocol-dependent.** It moves 34% → 54% → 59% across three box choices and has not converged at any tested search depth. | Conceded and reported as a **range** (54–59%), not a point. The canonical tight box is the one that gives blind its *best* showing, i.e. the conservative choice against our own claim. |
| 3 | **The box encodes crystal knowledge.** It is built from crystallographic ligand poses plus a margin. | Conceded. All rates are an **upper bound** on prospective performance. Both arms use the same information, so arm-to-arm comparison is internally consistent, but **neither arm is site-naive** and we do not claim otherwise. |
| 4 | **Arm C is close to self-tethering.** The K=8 crystal cores superpose to 0.03–0.06 Å. | Conceded — §4.2. Arm C measures substituent placement *given a correct core*. It is the real use case (one solved structure per series) but it is **not** a general docking improvement. Arm B (93%) is a pure re-docking upper bound and is never quoted as a result. |
| 5 | **Arm D's template selection is unstable.** The consensus rule picks 2–4 different templates across 5 seeds on **every** cluster. | Conceded, and it is why arm D is weak. Template *selection*, not transfer, is the unsolved problem — the same conclusion VS5 and VS6 reached. The fixed-template variant has a 22-point seed spread. |
| 6 | **No enrichment claim.** This is pose reproduction on known binders, not virtual-screening enrichment. | Conceded. No AUC, no EF, no decoys. Nothing here says the method enriches actives, and no such claim is made. |
| 7 | **No flexible-receptor systems.** All docking is rigid-receptor. | Conceded. Every result is conditional on rigid receptors; induced fit is untested. |
| 8 | **No head-to-head against the reference paper.** | Conceded. No copy of the ssBind reference is on this machine, its box protocol is unknown, and we do not guess it. Comparisons are internal only. |

## 8. Claims NOT re-measured or re-audited since the box change

Kept so a fourth one is not discovered by accident. Listed, not acted on.

| claim | status | why it is exposed |
|---|---|---|
| **M8 placement — best-of-5 46%, "competitive with"** | audited for box construction, **never re-measured** | Tethered arm, and tethered arms were measured box-insensitive **on PLB**. Never verified on the ssBind systems. |
| ~~M8 reproducibility — 9.9×~~ | **CLOSED — removed from the quotable set, not corrected** | It is the std of a *scalar distance*, the wrong statistic for a pose-reproducibility claim, and the right statistic now exists at the right box (§5.2). Retained in §5 with that reasoning; **do not quote 9.9× for anything.** |
| VS8 prep effect (obabel vs Meeko) | **CLOSED by argument, no measurement** | Meeko is the advisor-sanctioned tool and is canonical on that basis, not on the n=8 comparison. The prep comparison is **descriptive, not load-bearing** — it documents that obabel differs (all-zero charges, one fewer torsion), which is reason enough to prefer Meeko regardless of the frozen-box numbers. No re-run needed. |
| B1/B2 external 3-engine validation | **BOX FIXED, GAP STILL UNRESOLVED (§5.3–5.4)** | Box corrected and containment-checked; B3's "62" is void, B4's "49" is **overstated** because its untethered arm is CUDA-only and CUDA understates blind (~18 pts at seed 42). **No converged, engine-clean external gap number exists** — flagged for a CPU/OpenCL re-measure. Plus the unexplained CUDA thrombin failure. |
| Cross-SF consensus | **CLOSED by downgrading the wording** | "Reopened" overstated n=8, one cluster, one seed. The supported statement is only that VS7's *refutation* was void, so the idea is **UNTESTED**, not reopened. Fixed wherever it appeared. |
| **The 0.5 Å ambiguity guard** | never swept on any box | Deliberately deferred; needs an independent rationale and fresh systems. |
| **CUDA search deficiency at small boxes** | **NEW, open — scoped, localised, not fixed** | See §5.5. Scope-checked against the PLB headline: **arm C is engine-identical, arm A is not.** |

### 5.3 B1/B2 external validation — box audited, re-measured properly (B3 → B4)

**Audit.** (a) **Box: the same `+20 Å` rule** — `run_tierB.py:82` *"box from template ligand (bbox center +
longest extent + 20)"*, `astex.py:81` identical (29.9–37.2 Å). (b) **The comparison arm is genuinely
blind**: `dock(..., ref=None)`, the analog's own Meeko pdbqt, identical box/receptor/seed, no tether flags —
*not* a pre-aligned local search, so the M8 let-off does not apply. (c) 97/85/97% = success @ 2.0 Å of the
docked analog against **its own** reference pose, n = 33/33/30 teth vs 41/41/40 untet, **`SEED=12345`, a
single seed.** **Verdict: exposed.**

**B3's first re-measurement is RETRACTED.** It built the box from the *template* extent + 5 Å, repeating
B1's original error of sizing from the wrong reference set. The geometry gate (VS11 criterion, engine-visible
pdbqt atoms) shows why:

| target | template longest | analogs' union longest | analogs' max interatomic | B3 box | clearance | |
|---|---|---|---|---|---|---|
| cdk2 | 10.234 | 10.314 | 12.760 | 15.234 | +2.474 | pass |
| thrombin | 12.872 | 11.535 | 12.667 | 17.872 | +5.205 | pass |
| tyk2 | 9.876 | 11.189 | 12.916 | 14.876 | **+1.960** | **FAIL** (< VS11's 2.085 Å floor) |
| ptp1b | 17.231 | 12.422 | 14.098 | 22.231 | +8.133 | pass |

**B3's "78 → 62 points, most survives" is withdrawn.** Note the gate did *not* support the hypothesis that
thrombin's tethered drop was clipping — thrombin had the second-largest clearance. See below for what it
actually was.

**B4 — re-measured at a box built from the molecules being docked** (analogs' union bbox centre, side =
analogs' union longest extent + 5 Å; `definitions/b1_union_boxes.txt`). Containment re-checked: all four
PASS with +2.55 to +3.87 Å. CUDA, **5 seeds** (42, 7, 1234, 99, 2718), same metric.
Data: `results/b4_b1_rerun_union.csv`.

> ✅ **RESOLVED by §9.7.** The whole grid is re-measured on **three engines at 5 seeds**: untethered
> **60.6 / 61.9 / 61.9 %** (published 38 %, a CUDA artifact) and tethered **96.9 / 96.2 / 96.9 %**
> (published 87 %), 960 runs all `ok`. The ⚠ box's own estimate — *"the true untethered baseline is
> ~60 %"* — was right to half a point, so **the external B1/B2 gap is 36.3 points, not 49.** The
> tethered seed spread is **0.0 pt** on CPU and OpenCL. **The table below is superseded; read §9.7.**

| target | untethered per-seed /8 | pooled | tethered per-seed /8 | pooled |
|---|---|---|---|---|
| cdk2 | 1 1 2 1 2 | 7/40 = 18% | 8 8 8 8 8 | **40/40 = 100%** |
| thrombin | 0 1 0 1 1 | 3/40 = 8% | 3 6 5 6 4 | **24/40 = 60%** |
| tyk2 | 7 7 4 4 5 | 27/40 = 68% | 8 8 8 8 8 | **40/40 = 100%** |
| ptp1b | 6 4 5 2 7 | 24/40 = 60% | 7 7 7 7 7 | **35/40 = 88%** |
| **POOLED** | | **61/160 = 38%** (spread **21.9** pts) | | **139/160 = 87%** (spread 9.4 pts) |

Three boxes side by side (CUDA): untethered **10% (+20 Å, 1 seed) → 16% (B3) → 38% (union, 5 seeds)**;
tethered **85% → 94% → 87%**. A first reading gave "the gap narrows from ~75 to 49 points," **but that
49-point gap is not trustworthy and is withdrawn as a final number** (see box below). The untethered arm's
21.9-point seed spread does show B1's single-seed untethered rates were never estimates.

> **⚠ The B1/B2 external gap has no converged, engine-clean number yet — not 62 (B3, void), not 49 (B4).**
> B4's pooled untethered arm (38%) is **CUDA-only** (5 seeds), and §5.5 establishes CUDA *understates* the
> blind/untethered arm. At the one seed where CPU and OpenCL were also run (seed 42), untethered scores
> **CPU 62.5% (20/32), OpenCL 59% (19/32), CUDA 44% (14/32)** — CUDA low by ~18 points, the same direction
> as every other artifact in this project. So the true untethered baseline is ~60%, not 38%, and the
> **49-point gap is overstated by roughly the same margin.** A converged, CPU/OpenCL-measured B1/B2 gap has
> not been produced; the number is **flagged for a CPU/OpenCL re-measure, not reported.**

**Is the tethered arm box-insensitive? Yes on 3 of 4 targets** (cdk2 100%, tyk2 100%, ptp1b 88% — 115/120 =
96%, consistent with PLB's ±1 point). The pooled 87% is dragged down entirely by thrombin, and that turns
out not to be a box effect at all:

### 5.4 A three-engine disagreement on thrombin — CUDA only

Phase 3 re-ran all three engines at the corrected box, **seed 42** (one seed is sufficient because the
question is engine *agreement*, not effect size). Tethered arm, per target:

> ✅ **RESOLVED by §9.7, and the prediction held.** CUDA thrombin tethered is **39/40** across 5 seeds
> (the one miss `lig_2a` at seed 42, 3.04 Å), pooled CUDA tethered **154/160 = 96.2 %** against CPU and
> OpenCL 155/160. **The three-engine disagreement is gone.** Note the placeholder's own warning proved
> necessary: §5.8 verified the fix at **seed 42 only**, where CUDA thrombin is 8/8 — the first 5-seed
> pass looked like 33/40 until a GPU-contention artifact of mine was found and the block re-measured
> (§9.7's box). *"Agreement at one seed is much weaker evidence than disagreement at one seed"* was
> exactly right.

| target | CPU | CUDA (pre-fix) | OpenCL |
|---|---|---|---|
| cdk2 | 8/8 | 8/8 | 8/8 |
| **thrombin** | **8/8** | **3/8** | **8/8** |
| tyk2 | 8/8 | 8/8 | 8/8 |
| ptp1b | 7/8 | 7/8 | 7/8 |
| **pooled** | 31/32 = 97% | 26/32 = 81% | 31/32 = 97% |

Untethered, same seed: CPU 62%, CUDA 44%, OpenCL 59% — so B1's headline that *"untethered swings by engine
(54/10/40)"* was substantially a box artifact; **CUDA's catastrophic 10% becomes 44%** at a defensible box,
and the engines' untethered rates are far closer than reported.

**The engines agree exactly on three targets and disagree only on thrombin, where CUDA gets 3/8 against
8/8 on both other engines** — same box, same seed, same inputs, same 6-atom benzene tether. This is a
**CUDA-specific defect, not a property of the tether and not a box effect**, and it violates the project's
own 3-engine agreement standard (0.044–0.065 Å elsewhere). It is **unexplained and not root-caused here**;
thrombin's 6-atom benzene core is the weakest scaffold in the set, which B2 had already flagged as a
degradation case, but that is a correlation, not a diagnosis. **Until it is resolved, quote the tethered
B1/B2 result as CPU/OpenCL 97% with CUDA 81% and the thrombin discrepancy stated.**

**Standing method rule adopted from this episode:** *any box in this project is built from the extent of
**the molecules being docked**, never from a template or reference ligand, and every box passes the
rotational containment check (side ≥ max interatomic distance, with ≥ ~2 Å clearance) before use.* That
rule would have caught both B1's original box and B3's correction of it.

### 5.5 Cross-engine scope check on the PLB headline (P1) — and what the CUDA defect is

Every headline number in this project was produced on CUDA alone, so the CUDA/thrombin disagreement had to
be scoped before it was debugged. Arms A (blind) and C (crystal template), canonical tight box, 9 clusters,
K=8, **seed 42 only — the question is engine agreement, not effect size.** CUDA rows were re-run on the
identical inputs and **cross-checked 63/63 against the committed VS12 seed-42 record**.
Data: `results/p1_cross_engine_scope.csv`.

| cluster | arm A blind CPU/CUDA/OpenCL | arm C template CPU/CUDA/OpenCL |
|---|---|---|
| cdk8 | 2 / 2 / 2 | 6 / 6 / 6 |
| eg5 | 5 / 5 / 6 | 5 / 5 / 5 |
| mcl1 | 4 / 3 / 4 | 6 / 6 / 6 |
| p38 | 6 / 5 / 7 | 7 / 7 / 7 |
| **pde2** | **8 / 5 / 8** | 7 / 7 / 7 |
| pfkfb3 | 7 / 8 / 8 | 1 / 1 / 1 |
| shp2 | 6 / 6 / 6 | 7 / 7 / 7 |
| **syk** | **5 / 1 / 8** | 7 / 7 / 7 |
| tnks2 | 8 / 8 / 8 | 7 / 7 / 7 |
| **POOLED (pre-fix CUDA)** | **51/72 = 71% / 43/72 = 60% / 57/72 = 79%** | **53/63 = 84% on all three** |
| **POOLED (post-fix CUDA, blind arm only)** | 51/72 = 71% / **55/72 = 76.4%** / 57/72 = 79% | not re-measured |

**The CUDA column of the blind arm has since been re-measured on the fixed engine (§5.8) and it moves a
long way.** Same inputs, same tight box, same seed 42, same `--thread 8000 --rilc_bfgs 0`, blind arm A:

| cluster | arm A blind, **pre-fix** CUDA | arm A blind, **post-fix** CUDA | OpenCL | CPU |
|---|---|---|---|---|
| cdk8 | 2/8 | 2/8 | 2/8 | 2/8 |
| eg5 | 5/8 | 5/8 | 6/8 | 5/8 |
| mcl1 | 3/8 | **5/8** | 4/8 | 4/8 |
| p38 | 5/8 | **6/8** | 7/8 | 6/8 |
| **pde2** | 5/8 | **8/8** | 8/8 | 8/8 |
| pfkfb3 | 8/8 | 8/8 | 8/8 | 7/8 |
| shp2 | 6/8 | 6/8 | 6/8 | 6/8 |
| **syk** | 1/8 | **7/8** | 8/8 | 5/8 |
| tnks2 | 8/8 | 8/8 | 8/8 | 8/8 |
| **POOLED** | **43/72 = 59.7%** | **55/72 = 76.4%** | 57/72 = 79.2% | 51/72 = 70.8% |

Median RMSD falls 1.293 → **0.848 Å**, mean 2.316 → **1.528 Å**, mean affinity −10.02 → **−10.46**
kcal/mol (OpenCL −10.47, CPU −10.47) — i.e. the fixed engine now finds the same minima the other two find,
which is what makes this a search fix and not a scoring change. **The two clusters this section named as the
evidence of contamination, `syk` (1 vs 5 and 8) and `pde2` (5 vs 8 and 8), are exactly the two that
recover** (syk 1→7, pde2 5→8).

> **⚠ Do not read “76.4%” here as the converged blind baseline.** The post-fix figure above is
> **seed 42, one seed, default heuristic search depth, run-level over 72 ligands**. §5.6's 76.4% is
> **5 seeds, CPU, `--exhaustiveness 16`, 275/360 runs**. The two quantities happen to print the same
> number and are **not** the same measurement; quoting one for the other would be exactly the
> denominator/protocol conflation criterion 3 of `AUDIT_CHECKLIST.md` exists to catch.

**Provenance of the post-fix column.** Measured in wave 1 by the GPU agent; the numbers above are
transcribed from `final_gemini/RAPOR.md` §2 item 5, which cites
`final_gemini/cuda_blind_p1_scope_seed42.csv` (72 data rows, header
`cluster,member_stem,arm,engine,seed,whole_molecule_rmsd,affinity,status`). **That CSV is not present on
this machine** (see RAPOR2.md §4) — so this column is currently backed by a report, not by data in the
tree, and it is **not yet independently recomputable here.** It must not be promoted into §4 until the CSV
lands under `results/`.

> ✅ **RESOLVED in two parts.** (a) The cross-engine grid: §9.3.1 measures arm A **and** arm C on
> CPU / CUDA / OpenCL at **5 seeds** rather than 1 — arm C 57/63 on all three with **0 divergent
> ligands**, blind within 2 ligands. Engine agreement no longer rests on a single seed. (b) The box
> ladder: §9.5.1, with a `box_size` CSV (closes audit finding R-4). The ladder **flattens for the
> tethered arm** — 0.38–0.39 Å at every side against the published 3.59 Å — so the "box-coupled
> sampling deficiency" framing is **withdrawn**. The untethered arm, however, does collapse at the
> largest box on this ligand (5/5 → 2/5), which qualifies §9.3 rather than confirming it.

**Verdict, in two halves.**

**(a) The tethered arm is clean.** Arm C is **identical on all nine clusters across all three engines**,
53/63 (seed 42, run-level) on each. The claims that rest on it — the fallback advantage (**live value
b = 9, c = 0, p = 0.0039 against the converged baseline**; the b = 21 / p = 9.5 × 10⁻⁷ once quoted here was
against the *unconverged* blind and is superseded, see §5 retraction table) and the pose stability
(< 0.20 Å on 16/20 ligands, < 0.35 Å on 20/20, §4.3) — are **not engine-contaminated**.

**(b) The blind arm is contaminated, and in the UNFAVOURABLE direction.** CUDA is the low outlier on two
clusters by more than one ligand against *both* other engines: **syk 1 vs 5 and 8**, **pde2 5 vs 8 and 8**.
The brief anticipated that a defect depressing the *tethered* arm would mean the headline was understated.
**That is not what happened.** The defect lands on the *blind* baseline, so the headline gap is
**overstated**: at seed 42 the blind→crystal-template gap is 24 points on CUDA, **13 points on CPU, and
5 points on OpenCL.**

**This is the largest outstanding threat to the headline in the project, and it points the wrong way.**
Two honest qualifiers: this is a **single seed**, and the blind arm swings ~±9 points across seeds
(VS9/VS10), so any one of those three gap figures is inside the noise band on its own — but the *pattern*
(CUDA lowest, on the same two clusters, by 3–7 ligands) does not look like seed noise. **The blind baseline
must be re-measured across engines and seeds before any gap is quoted.** Not done here.

**What the defect is (localised, not fixed).** Same box, same ligand, same tether, same seed
(thrombin `lig_1a`, 16.535 Å): **CPU −8.864 (RMSD 0.36), OpenCL −8.9 (0.44), CUDA −7.8 (3.59)**. CUDA
returns a pose **~1.0 kcal/mol worse in its own scoring function**, so this is a **search failure**, not a
scoring, tether-application or metric difference. It is modulated by box size at a fixed centre:

| box side (Å) | 16.535 | 17.872 | 21.000 | 26.000 | 32.872 |
|---|---|---|---|---|---|
| RMSD | **3.59** | 1.25 | 0.58 | 1.45 | 1.22 |
| affinity | **−7.8** | −8.3 | −8.6 | −7.8 | −8.3 |

Ruled out: **memory errors** — `compute-sanitizer --tool memcheck` reports **0 errors** on a failing case
(first run of the sanitizer in this project); **silent truncation** — `MAX_NUM_OF_ATOMS` 128 vs 31,
`MAX_NUM_OF_LIG_TORSION` 48 vs 8, `MAX_NUM_OF_TETHERS` 32 vs 6, `MAX_NUM_OF_RIGID` 48, all far above
actuals; **tether loss** — tether records constant across box sizes; **search budget** — `search_depth` 15
and `bfgs_steps` 18 identical at 16.535 and 32.872 Å. The remaining hypothesis is a **box-coupled sampling
or initialisation deficiency on the CUDA Monte Carlo path**. Deliberately **not fixed**: a fix designed
before the mechanism is understood is how the RILC-BFGS attempts failed.

### 5.6 The converged blind baseline (B6) — most of the headline effect does not survive

**The blind arm had never been converged in any dimension**: VS10 found it monotonic in box volume and
still climbing at depth 48, VS11 found its seed spread scaling with box, §5.5 found a 19-point engine
spread. The tethered arm is insensitive to all three. Every gap this project has quoted was therefore a
converged number minus an unconverged one. Data: `results/b6_convergence.csv`.

**Phase 1 — the plateau is `--exhaustiveness 16`, demonstrated not assumed.** CPU, blind, tight box,
3 clusters. *Declared reduction: 5 seeds at 8 and 16, **3 seeds at 32 and 64** (5 seeds everywhere projected
~5.6 h from a measured 10:35 per cluster-seed at 64).*

| cluster | exh 8 | exh 16 | exh 32 | exh 64 |
|---|---|---|---|---|
| **syk** | 30/40 = 75% (spread **25.0**) | 35/40 = 88% (spread **0.0**) | 21/24 = 88% (0.0) | 21/24 = 88% (0.0) |
| pde2 | 40/40 = 100% (0.0) | 100% | 100% | 100% |
| tnks2 | 40/40 = 100% (0.0) | 100% | 100% | 100% |

Success stops rising at 16 and the seed spread collapses to **zero** and stays there through 64.

**Phase 2 — arm C is budget-insensitive: 105/105 = 100% at both exh 8 and exh 16**, all three clusters.
The converged-vs-unconverged framing is correct.

**Phase 3 — the converged baseline, 9 clusters, 5 seeds, CPU `--exhaustiveness 16`: 275/360 = 76.4%**, with
seed spread **0.0 on 7 of 9 clusters** (cdk8 and mcl1 12.5). Per cluster: cdk8 22%, eg5 62%, mcl1 52%,
p38 88%, pde2 100%, pfkfb3 100%, shp2 75%, syk 88%, tnks2 100%.

**Engine spread at nominal budget 16: CPU 76.4%, OpenCL 75.8%, CUDA 60.0% — all three PRE-FIX.** CPU and
OpenCL converge to within **0.6 points**. Pre-fix CUDA does not move at all (58.9% → 60.0%). **The CUDA
defect was NOT demoted to an unmatched search budget:** OpenCL uses the *same `--search_depth` flag with
the same units* as CUDA and reaches 75.8%, so the units argument never rescued it — and §5.8 has since
root-caused it to three concrete defects, which settles the question.

> ✅ **RESOLVED by §9.3.2 — and deliberately NOT by the measurement this placeholder proposed.**
> `--search_depth` (GPU MC steps per lane) and `--exhaustiveness` (independent CPU runs) are different
> quantities, so a CUDA 8→16 ladder could not confirm or refute a claim derived from the CPU ladder.
> The question it asks is answered at zero cost by §9.3.1: post-fix CUDA lands on CPU's result to within
> 2 borderline ligands, which a search ignoring its budget could not do. The 58.9 % → 60.0 %
> non-response is **retired, not corrected.**

**The recomputed headline, 63 majority-vote ligand outcomes in 9 clusters** (arm C data unchanged; it is
engine-identical and budget-insensitive). The McNemar column is molecule-level; the cluster-level
counterparts are **sign-flip p = 0.8125** (strict) and **p = 0.1250** (fallback), §4.1/§4.4:

| | success | vs converged blind | McNemar exact |
|---|---|---|---|
| converged blind (CPU exh 16) | **50/63 = 79.4%** | — | — |
| arm C **strict** | 53/63 = 84.1% | b = 9, c = 6 | **p = 0.607 — not significant** |
| arm C **fallback** | 59/63 = 93.7% | b = 9, c = 0 | **p = 0.0039** |

**The gap three ways** (pooled, arm C strict 84% against blind):

| blind baseline | value | gap |
|---|---|---|
| old CUDA default (the published number) | 58.9% | **25.1 pts** |
| CPU at default exhaustiveness 8 (seed 42) | 71% | 13 pts |
| **converged CPU at exhaustiveness 16** | **76.4%** | **7.6 pts** |

**About 30% of the originally claimed effect survives convergence, and on the strict accounting the
remainder is not statistically distinguishable from blind docking (p = 0.61).** What survives is the
fallback comparison — 93.7% vs 79.4%, b = 9, c = 0, p = 0.0039 — i.e. **the tether never makes a ligand
worse, and it recovers ligands blind docking misses, but the margin is now small and the strict form of the
claim is gone.**

**Standing method rule adopted:** *a blind baseline must be reported at a converged search budget, with the
setting stated, and the convergence must be **demonstrated** (success flat and seed spread stable across at
least two further budget doublings) — never assumed from a default.*

### 5.7 The two holdout clusters — convergence closed on all 9 (B7)

B6's plateau was established on 3 clusters; cdk8 and mcl1 still showed a 12.5-point seed spread at
exhaustiveness 16, so the baseline was provisional. Closed here: CPU, blind, tight box, **5 seeds**
(calibration measured 3:25 per cluster-seed at exh 64 → ~48 min projected, so no seed reduction was needed).

| cluster | exh 16 | exh 32 | exh 64 |
|---|---|---|---|
| cdk8 | 9/40 = 22% (spread 12.5) | 8/40 = 20% (12.5) | 8/40 = 20% (12.5) |
| mcl1 | 21/40 = 52% (spread 12.5) | 21/40 = 52% (25.0) | 19/40 = 48% (12.5) |

**Both plateau at exhaustiveness 16.** Neither improves with 4× more search; both drift *down* slightly
(cdk8 −2, mcl1 −4 points), the same scoring-function-limitation signature VS10 saw at depth 48 — more
search finds better-scoring poses that are further from the crystal.

**The residual 12.5-point spread is one un-converged ligand per cluster, and 12.5 is the smallest that
represents.** (Both cannot be dressed up as "not un-convergence": a non-zero spread on K = 8 means exactly
one ligand flips across seeds, and that ligand is not converged.) From `b6_convergence.csv`, of the **72
blind ligands, 70 are seed-stable and exactly 2 are seed-sensitive**: **cdk8 `lig_18` (4/5 seeds succeed)**
and **mcl1 `lig_30` (1/5)**. Both sit inside clusters dominated by the scoring pathology of §4.6 (cdk8 is
6/8 always-fail, mcl1 3/8 always-fail at convergence), i.e. the two remaining flippers are co-located with,
not separate from, the scoring-function ceiling. mcl1's 25.0-point spread at exh 32 is two ligands flipping
and returns to one (12.5) at 64. **So: converged on 70 of 72 blind ligands; two remain seed-sensitive, and
this does not move the pooled 76.4%.**

**Consequence: the plateau setting is 16 for every cluster, so the pooled converged baseline is unchanged —
275/360 = 76.4% pooled, 50/63 = 79.4% majority-vote.** No per-cluster plateau setting exceeds 16, so no
recomputation was required and **no post-hoc per-cluster setting was chosen.** The Phase-2 comparison is
therefore unchanged: arm C strict b = 9, c = 6, **p = 0.607**; arm C fallback b = 9, c = 0, **p = 0.0039**.

### 5.8 The CUDA defect — root-caused and fixed (`inc/cuda/quasi_newton.cuh`, `inc/cuda/kernel2.cu`)

At a converged budget in the pre-fix build, **CPU (76.4%) and OpenCL (75.8%) agreed to 0.6 points, while
CUDA reached 60.0%** and returned a pose ~1 kcal/mol worse in its own scoring function on `thrombin lig_1a`
(`-7.8 kcal/mol, RMSD 3.59 Å` vs CPU `-8.864, 0.36 Å` and OpenCL `-8.9, 0.44 Å`).

**Root cause (identified via `compute-sanitizer --tool racecheck`):**
1. **`bfgs_optimized` shared-memory data race (`quasi_newton.cuh:2541-2570`)**: `compute-sanitizer --tool memcheck`
   only checks global/local bounds, not shared-memory races. Running `--tool racecheck` caught >150,000
   shared-memory hazards: in `--rilc_bfgs 0`, each block has `16×2 = 32` independent Monte Carlo threads,
   yet `bfgs_optimized` declared `g_new`, `x_new`, `g_orig`, `x_orig`, and `p` as `__shared__`, causing all
   32 threads in every block to overwrite each other's BFGS trajectory (`*x = x_new`) at every step.
2. **Stale rotation origin in `mutate_conf_cl_optimized` (`kernel2.cu:495`)**: `kernel2_update` passed the
   unmoved input coordinate `m.ligand.rigid.origin[0]` instead of the live `m_gpu_ligand.rigid.origin[0]`
   when computing `gyration_radius`, inflating `gr` whenever the ligand moved from its initial position and
   shrinking rotational mutations `amplitude / gr`.
3. **Discarded refinement in `kernel2_update` (`kernel2.cu:528`)**: the second `bfgs_optimized` call when
   `tmp.e < best_e` passed `&candidate` instead of `&tmp`.

**Verification after fix:** `compute-sanitizer --tool racecheck` reports **0 hazards (0 errors, 0 warnings)**,
and on `thrombin` (box 16.535 Å, seed 42) `lig_1a` improves from `-7.8 kcal/mol (3.59 Å)` to **`-8.9 kcal/mol
(RMSD 0.44 Å)`** with **8/8** analogs succeeding on CUDA (matching CPU 8/8 and OpenCL 8/8).

---

## 9. W4 — re-measurement on the fixed engine

Everything in §§4–5 was measured on the pre-fix CUDA build (§1.1). This section re-measures it on the
fixed build. **Nothing here is a correction of a rounding error; three of the project's four headline
statements change sign or dissolve.**

**Protocol, identical across every table in this section unless stated:** 9 PLB clusters, K = 8 per
cluster, canonical tight box (`definitions/tight_boxes.txt`), seeds **42, 7, 1234, 99, 2718**, success =
`status == ok` **and** whole-molecule heavy-atom RMSD ≤ 2.0 Å, per-ligand verdict by **majority vote over
the 5 seeds**. Blind arm docks all 8 members (72 ligands); template arms dock members 2–8 (63 ligands),
because member 1 supplies arm C's template. Backing data: `forum/data/wave4/vs11/`. Every number below is
registered in `forum/LEDGER.jsonl` under a `w4.*` id and re-derivable by the command stored with it.

**Prerequisite that had to be fixed first (audit finding C-5):** the nine targets were re-staged from
scratch and **45/45** checks — 3 box definitions + cluster membership + cluster assignment per target —
matched the canonical definitions byte for byte (`w4.c5-regen`, PASS). Without that, none of the numbers
below would be comparable to §§4–5.

### 9.1 §4.1 re-measured: the p = 0.0039 headline does not survive

| arm | post-fix | published (pre-fix) |
|---|---|---|
| **arm C** — crystal-pose template tether | **57/63 = 90.5 %** | 53/63 = 84.1 % |
| **blind** — same 63 ligands, no tether | **50/63 = 79.4 %** | 43/63 = 68.3 % |
| **blind** — all 72 ligands | **55/72 = 76.4 %** | 43/72 = 59.7 % |

Both arms rose. The *gap* did not: 11.1 points post-fix against 15.8 pre-fix.

| level | statistic | p |
|---|---|---|
| molecule (63 analogs) | b = 9, c = 2 | **0.0654** |
| **cluster (9 protein series)** | nets `cdk8 +4, mcl1 +2, shp2 +2, p38 +1, pfkfb3 −2`, 4 ties | **0.3125** |

The published **p = 0.0039** collapses for three compounding reasons, and it is worth separating them
because only one is a statistics mistake:

1. **The engine.** The defect hit both arms, so it inflated both absolute rates — but it did not cancel.
2. **The missing-data fix (audit finding C-1).** Four `pfkfb3` ligands used to come back `no_output` and
   were counted as failures in *both* arms, i.e. as ties. codex's MCS matcher (8/10 core atoms at
   0.5126 Å, default element+connectivity mode) turns them into measured results — and they go **against**
   the tether: `pfkfb3` is the one cluster with a negative net. **The missing data was flattering the
   method.** Repairing it added a fifth informative cluster, which lowered the attainable sign-flip floor
   from 0.1250 to 0.0625, and the data still did not reach it.
3. **The unit of analysis** (criterion 6, `AUDIT_CHECKLIST.md`): 63 analogs from 9 series are not 63
   independent trials.

**What is still quotable:** *arm C beats its own blind baseline in 5 of 9 protein series, loses in 1, ties
in 3, on 63 analogs at 5 seeds.* A direction and a count. Not a p-value.

### 9.1.1 Arm C's two accountings, with every cell measured (resolves W2-A3)

| accounting | post-fix | published | what it means |
|---|---|---|---|
| **strict** — an unresolved reference counts as failure | **57/63 = 90.5 %** | 53/63 = 84.1 % | the pessimistic bound |
| **fallback** — an unresolved reference falls back to the untethered run | **59/63 = 93.7 %** | 93.7 % | **the production behaviour** |

Only **3** ligands fail to resolve, and they fail cleanly: `cdk8/lig_21`, `pfkfb3/lig_26`,
`pfkfb3/lig_29` refuse at **every** seed, **every** box side (17 / 25 / 32 Å) and on **all three
engines** — so the refusal is a property of the reference geometry, not of the search. Of those three,
blind docking recovers two (`pfkfb3/lig_26`, `pfkfb3/lig_29`) and misses one, which is exactly why the
fallback path exists and why it buys 2 ligands. Ledger `w4d.armC-strict-fallback` (PASS),
`forum/bin/armC_strict_fallback.py`.

**The denominator is now 63 measured cells, not 56 measured and 7 copied.** That is the single most
important repair in §9: it is what made `pfkfb3` informative, which lowered the attainable sign-flip
floor from 0.1250 to 0.0625 — and the data still did not reach it (§9.1).


**The single canonical arm C figure** (tight box, 5 seeds, majority-vote, primary metric,
`results/vs12_resolve_tol_sweep.csv` @ tol 0.3, 63 ligands): **strict 53/63 = 84.1%, fallback 59/63 =
93.7%.** The run-level pooled equivalents (266/315 = 84.4% strict) and the frozen-box VS9 value (84.7%) are
the same quantity at a different denominator / a superseded box; they do not appear as competing figures in
§4 and are recorded in §5.


### 9.2 §4.7 re-measured: arm D's harm is a template-resolution failure, not a tethering effect

Arm D = the template is itself chosen by the consensus rule and blind-docked at that seed and box — the
honest full-pipeline measurement, and the arm the published text called *significantly harmful*
(p = 4.18 × 10⁻⁷ / 0.0009).

**`cdk8` is excluded from this comparison, and the reason is a result in itself.** A coverage audit
(`forum/bin/coverage_audit.py`) found `cdk8` carried only **seed 42** in the arm D data — 28 rows absent.
The cause is not a timeout: it is the project's own **C-4 rotational containment gate** (criterion 1)
refusing the run. Arm D docks the *aligned* analogs, and the alignment depends on the per-seed template
pose, so `cdk8/lig_20`'s required box side lands either side of the canonical 17.143 Å by **one
milliångström**:

| seed | template | aligned `lig_20` requires | gate |
|---|---|---|---|
| 42 | `lig_17` | 17.143 Å | **PASS** (ledger `w4.kutu-kapisi-cdk8-s42`) |
| 7 | `lig_17` | 17.144 Å | **FAIL** (ledger `w4.kutu-kapisi-cdk8`) |
| 1234 | `lig_18` | — | FAIL |
| 99 | `lig_20` | — | FAIL |
| 2718 | `lig_17` | 17.144 Å | FAIL |

Keeping seed 42 alone would be selecting the one seed that cleared a 1 mÅ threshold — a selection effect,
not a measurement — so the cluster is dropped and the denominator is stated as **56 measured ligands over
8 series**, not 63 over 9. This is the same discipline the C-1 repair imposed on §9.1: say what was
measured, not what was assumed.

| accounting | arm D | blind, same 56 | published (pre-fix, 63) |
|---|---|---|---|
| **strict** — `skipped_unresolved` counted as failure | **34/56 = 60.7 %** | 48/56 = 85.7 % | 21/63 = 33.3 % |
| **fallback** — unresolved falls back to the untethered run | **45/56 = 80.4 %** | 48/56 = 85.7 % | 40/63 = 63.5 % |

| comparison | b / c | molecule p | **cluster p** (8 series) |
|---|---|---|---|
| D strict vs blind | 4 / 18 | 0.00434 | **0.2812** |
| D fallback vs blind | 4 / 7 | 0.549 | **1.0000** |

Ledger: `w4.armD-cdk8-disla` (PASS). For reference, including `cdk8` on its single seed gives
34/63 · 47/63 and cluster p 0.2188 · 1.0000 — the conclusion does not depend on the choice, which is why
the exclusion is safe to make.

**91 of arm D's runs are `skipped_unresolved`, and they are not spread out.** Cluster nets under strict
accounting: `pde2 −7, tnks2 −7, pfkfb3 −4` against `shp2 +2, mcl1 +1, p38 +1`. In `pde2` and `tnks2` the
rule-selected template's own blind pose never resolves against the scaffold reference at all, so the arm
scores 0/7 there by refusal, not by docking badly. Under fallback accounting those clusters neutralise
and p goes to 1.0000.

So the correct statement is **not** "automatic template selection is significantly harmful". It is:
**automatic template selection fails to produce a usable reference in 3 of the 8 measured series, and
where it does produce one the tether is indistinguishable from blind docking** (fallback cluster
p = 1.0000). A fourth series, `cdk8`, cannot be measured at the canonical box at all. That is a narrower and more actionable
finding — it points at `--tether_resolve_tol` and the template-selection rule, not at tethering.

### 9.3 §4.2 re-measured: three of its four axes were the defect, not the method

§4.2 was described in this file as *"the cleanest thing in this project"* and as a result that *"does not
depend on beating any baseline"*. Both halves of each row have to hold for the claim to mean anything:
arm C insensitive **and** blind sensitive. The blind half is what the fix destroyed.

| axis | published: blind | post-fix: blind | post-fix: arm C | verdict |
|---|---|---|---|---|
| **box size** | 34 % → 59 %, frozen → tight (**+25 pts**) | frozen 55/72 · middle 53/72 · tight 55/72 — **spread 2.8 pts** | **57/63 at all three boxes, spread 0.0 pts**, identical cluster nets, mean RMSD 0.777 / 0.783 / 0.796 Å | blind half **withdrawn**; arm C half **confirmed and strengthened** |
| **seed** | spread up to **25 pts**, unconverged | tight 2.8 · middle 5.6 · frozen 6.9 pts | **1.6 / 0.0 / 0.0 pts** | blind half **withdrawn**; arm C half confirmed |
| **engine** | CPU 76.4 / OpenCL 75.8 / **CUDA 60.0** (19-pt spread, 13 ligands) | CPU 55/72 · CUDA 55/72 · OpenCL 56/72 — **2 divergent ligands** (§9.3.1) | **57/63 on all three, 0 divergent ligands** (§9.3.1) | blind half **withdrawn**; arm C half **earned** |
| **search budget** | 75 % → 88 % from exhaustiveness 8 → 16 on `syk` | flat at ligand level at every budget (below; §9.3.2) | 105/105 **runs** at exh 8 and 16, CPU, 3 clusters (unchanged — CPU rows were never affected) | blind half **withdrawn at ligand level**, survives only as a run-level effect in 1 of 3 clusters |

Ledger: `w4.armC-kutu-seed`, `w4.kor-kutu-seed` (both PASS).

**Arm C is box-insensitive to a degree the published ±1 pt understated: the per-ligand verdict is
identical on all 63 ligands at 17 Å, 25 Å and 32 Å box sides** — checked ligand by ligand, not just
rate against rate. The six failures are the same six
(`cdk8/lig_21`, `eg5/lig_CHEMBL1082249`, `eg5/lig_CHEMBL1084143`, `mcl1/lig_31`, `pfkfb3/lig_26`,
`pfkfb3/lig_29`), and the 15 `skipped_unresolved` runs are the same 15 — three ligands
(`cdk8/lig_21`, `pfkfb3/lig_26`, `pfkfb3/lig_29`) refusing at **every** box and **every** seed. Only the
mean RMSD moves at all, by 0.019 Å across a box side that nearly doubles.

Two things follow. First, that is the signature of a constrained local refinement: the box stops being a
search parameter once the starting point is pinned. Second, **half of arm C's remaining failures are
refusals, not bad poses** — 3 of the 6, and they are box- and seed-independent, i.e. a reference-geometry
limit (`--tether_resolve_tol` / scaffold matching), not a docking limit. That is where the next real
improvement to this feature is, and no amount of search budget or box tuning will reach it.

**The blind arm, post-fix, is not box-sensitive either.** A 37 Å box costing blind docking 25 points was
the most-cited number in this project's box discipline (criterion 1). Post-fix it costs **2.8 points**,
and the frozen box — the *large* one — scores the same as the tight one. The discipline is still correct
(an oversized box is still a worse experiment, and the containment gate still has to pass), but the
*evidence* offered for it was a CUDA race.

> ⚠️ **This row needs one qualification, from §9.5.1, and it is not the one I first wrote.** On
> `thrombin lig_1a` the untethered arm goes 5/5 at a 16.5 Å box side to **2/5 at 32.9 Å** on CUDA and
> **1/5** on OpenCL — but **5/5 at every side on CPU**. So the large-box collapse is not a property of
> blind docking or of the ligand: it is **specific to the two GPU engines**, whose `search_depth`
> heuristic is computed from the ligand and **ignores box volume entirely** (measured: `search_depth: 15`
> at both 16.535 Å and 32.872 Å, i.e. the same number of Monte-Carlo steps for a 7.8× larger search
> space). The row above stands for the PLB aggregate; the operational warning is in §9.5.1.

**The budget axis, re-read from the existing `b6_convergence.csv` CPU rows** — which need no re-measuring,
because the defect was CUDA-only and CPU rows were never affected. On the 3 clusters measured at all four
budgets, with the project's own ligand-level majority-vote criterion:

| budget (CPU `--exhaustiveness`) | 8 | 16 | 32 | 64 |
|---|---|---|---|---|
| blind, ligand level, 3 clusters | 23/24 | 23/24 | 23/24 | 23/24 |
| `syk` only, ligand level | 7/8 | 7/8 | 7/8 | 7/8 |
| `syk` only, **run** level (5 seeds × 8) | 30/40 = 75.0 % | 35/40 = 87.5 % | 21/24 = 87.5 % | 21/24 = 87.5 % |

The published "blind is sensitive to search budget: 75 % → 88 %" is the **third row**, one cluster, at run
level. At the ligand level that this file uses for every other success rate, the blind arm does not move
at any budget on any of the three clusters. The claim is not false — `syk` really does gain 5 successful
runs out of 40 — but it is a run-level effect in 1 of 3 clusters reported as if it were the same kind of
number as the 25-point box claim. **Mixing the two units is how a 0.5-ligand effect ended up in a
four-axis robustness table beside a (spurious) 18-ligand one.**

So §4.2's structure does not survive. What survives is one side of it: **arm C is insensitive to box,
seed and budget** — measured, strongly. The contrast that gave the section its title does not exist once
the engine works.

#### 9.3.1 The engine row: arm C agrees on all three engines, exactly; blind agrees to 2 ligands

Same protocol on all three engines — tight box, 5 seeds, ligand-level majority vote. CPU runs at
`--exhaustiveness 16`; the two GPU engines have no `--exhaustiveness` and run at their heuristic search
depth with `--thread 8000` (`--rilc_bfgs 0` on CUDA). Arm C uses `--tether_k 5 --tether_tol 0.5` with the
crystal-pose reference, through a per-engine harness (`benchmark/blind_engine.sh`,
`benchmark/armC_engine.sh`) so that no measurement reuses another engine's inputs.

| arm | CPU `exh 16` | CUDA post-fix | OpenCL | max pairwise divergence |
|---|---|---|---|---|
| **arm C** | 57/63 = 90.5 % | 57/63 = 90.5 % | 57/63 = 90.5 % | **0 ligands of 63** |
| **blind** | 55/72 = 76.4 % | 55/72 = 76.4 % | 56/72 = 77.8 % | **2 ligands of 72** |

| arm | mean RMSD over successful runs |
|---|---|
| arm C | CPU 0.803 Å · CUDA 0.777 Å · OpenCL 0.779 Å (median 0.593 / 0.563 / 0.562, n = 300 each) |

Ledger: `w4.armC-motor` (0 divergence), `w4.kor-motor` (2 divergence), both PASS.

**Arm C is identical on all 63 ligands across three independent implementations** — not "within a point",
identical, ligand by ligand, including the same three ligands refusing on all three engines. That is
criterion 5 satisfied in its strongest form, and it is what §4.3 and §4.4 were missing.

**The blind arm's 19-point engine spread is gone.** Published: CPU 76.4 / OpenCL 75.8 / **CUDA 60.0**,
i.e. 13 ligands of 72. Post-fix: a 1.4-point spread and **2 divergent ligands, both in `mcl1`, in
opposite directions** (`mcl1/lig_30` succeeds on CPU and OpenCL but not CUDA; `mcl1/lig_32` succeeds on
CPU and CUDA but not OpenCL). Two borderline ligands disagreeing between three stochastic searches is
not an engine defect; it is what agreement looks like. **The engine row of §4.2 is withdrawn for the
blind arm and earned for arm C.**

Note the asymmetry in what this costs and buys. It costs §4.2 its fourth axis. It buys the engine tick
for §4.1, §4.3, §4.4 and §4.7 — every claim that rests on arm C — because arm C's engine-independence is
now measured at 5 seeds on 3 engines instead of assumed from 1 seed on 1 engine
(`AUDIT_CHECKLIST.md`, W2-A10a).

#### 9.3.2 The budget row is already answered by the CPU rows and does not need a CUDA re-run

W2-A7 proposed post-fix CUDA at `--search_depth` 8 vs 16 as *"the sharpest single test of §5.8"*. It is
not, and it should not be run as one. `--search_depth` (Monte-Carlo steps per GPU lane) and
`--exhaustiveness` (number of independent CPU runs) are different quantities; a CUDA 8→16 ladder is not
comparable to the CPU ladder the published claim came from, so it could not confirm or refute it. The
question W2-A7 actually asks — *does post-fix CUDA still fail to respond to more search?* — is answered
more directly and at zero cost by §9.3.1: post-fix CUDA lands on CPU's result to within 2 borderline
ligands, which a search that ignored its budget could not do. The pre-fix 58.9 % → 60.0 % non-response is
**retired, not corrected**, exactly as W2-A7 predicted.

### 9.4 A defect in the test harness itself: `flag_parity.sh` was testing the wrong tree

`test/flag_parity.sh` exists because the tether feature is implemented three times and *"a flag that
exists on one engine and not another means a measurement can silently run in a condition other than the
one recorded"* — its own header. Its two engine paths defaulted to **absolute** paths
(`$HOME/Vina-CUDA/…`, `$HOME/Vina-GPU-2.1/…`), so run from the merged tree it compared the
merged **CPU** front-end against the **older, unmerged GPU** front-ends. It therefore reported:

```
dihedral_tether_dir    yes   -     -       UNEXPECTED divergence
tether_ambiguity_tol   CPU=0.5     CUDA=        OpenCL=        MISMATCH
scaffold_min_frac      CPU=0.7     CUDA=        OpenCL=        MISMATCH
PARITY: FAIL
```

All three rows were false. The flags are present with matching defaults on all three engines of the
merged tree; the test was looking at a different tree. With the defaults made relative to the repo the
script lives in:

```
dihedral_tether_dir    yes   yes   yes
tether_ambiguity_tol   CPU=0.5     CUDA=0.5     OpenCL=0.5     same
scaffold_min_frac      CPU=0.7     CUDA=0.7     OpenCL=0.7     same
PARITY: PASS -- all three engines agree on flags and defaults
```

`test/engine_checks.sh` had the same two absolute defaults and the same fix. Ledger: `w4.parite-yol`
(PASS) — the fixture runs the script both ways and asserts PASS on this tree **and** FAIL when forced at
the old trees, so it cannot pass vacuously.

This is the same error class as audit finding R-3 (every benchmark script's data root pointed at a
deleted scratchpad): **a verification tool whose default target is outside the thing it verifies.** All
nine benchmark scripts and both test scripts now resolve their targets relative to the repo, and the
`$SP`/`$B`/`$W`/`$R` overrides used for every W4 measurement in this section are the same mechanism.

**The claim ledger had the same defect, and it is the clearest instance of the three.** `forum/bin/claim`
pinned every claim to `treehash <dir>`, which hashes a directory's `*.cpp *.h *.cu *.cuh *.cl *.py *.sh
*.md` files. **CSVs are not in that list.** So a measurement claim could have its backing data rewritten
byte for byte and the ledger would keep saying PASS — while adding an unrelated `README.md` to the same
directory marked thirteen sound claims STALE, which is what happened on 22 November. Fixed with
`forum/bin/datahash` and `CLAIM_FILES="a.csv b.csv" claim …`, which pins a claim to the exact files it
reads (the ledger's `tree` field then carries a `data:` prefix). Tested in both directions: appending one
blank line to a backing CSV turns the claim STALE, reverting it returns PASS. The thirteen claims were
re-registered as `w4d.*` and all PASS.

**Three tools, one error class, all found in a single session:** a flag-parity test pointing at another
tree, nine benchmark scripts pointing at a deleted scratchpad, and a claim ledger hashing everything
except the data. The class is worth naming because it is invisible by construction — each tool reported
success about something it was not looking at.

**A fourth instance, in the measurement harness itself.** The C-4 box-containment gate was wired as
`check_box.sh … || exit 1` inside the per-seed loop of `armcd.sh` and `sweep.sh`. A refusal therefore
killed the run and left that (cluster, seed) cell **absent from the CSV** rather than recorded — which is
exactly how arm D `cdk8` lost 28 rows (§9.2) without anything reporting a failure. All four in-loop gates
now write a `box_gate_refused` row and continue, and the rate scripts exclude that status from the
denominator instead of counting it as a failed dock. Criterion 7 in `AUDIT_CHECKLIST.md` is this lesson.

### 9.5 §4.3 and §5.2 re-measured: the tethered arm got *tighter*, and my prediction was wrong (resolves W2-A4)

Same VS13 design as §4.3 — 3 pilot clusters (`cdk8`, `eg5`, `p38`), members 2–8, blind vs crystal-template
tether, seeds 1–5, metric = per-ligand **mean pairwise in-place core RMSD** over the 10 seed pairs (not
the standard deviation of a scalar distance, which is the M8 error criterion 3 catches). Re-run on the
fixed CUDA build. Ledger `w4d.poz-dagilimi`, `w4d.poz-tethered`, both PASS;
`results/w4_vs13_dispersion.csv`.

| arm | N | median | mean | max | < 0.20 Å | < 0.35 Å |
|---|---|---|---|---|---|---|
| **tethered** | 20 | **0.0510 Å** | **0.0562 Å** | **0.1574 Å** | **20/20** | **20/20** |
| blind | 21 | 0.1179 Å | 0.3172 Å | 2.6629 Å | 13/21 | 16/21 |

> **These rows are the 3 pilot clusters.** §9.5.3 extends the same measurement to all 9 (60 paired ligands): tethered **0.0633 Å**, blind **0.2660 Å**, **4.21×**, under 0.20 Å **59/60**, cluster-level **p = 0.0117**. The broader set is the one to quote.

| | published (pre-fix) | post-fix |
|---|---|---|
| tethered pooled mean | 0.128 Å | **0.0562 Å** |
| tethered < 0.20 Å | 16/20 | **20/20** |
| tethered max | 0.320 Å | **0.157 Å** |
| pooled ratio blind/tethered | 15.6× | **5.65×** |
| per-cluster ratio range | 6.0–40.5× | **1.9–7.4×** (`eg5` 1.9 · `p38` 5.9 · `cdk8` 7.4) |

**The W2-A4 prediction was half right and the wrong half matters.** It said: *"the **tethered** arm is a
constrained local search and should be unchanged (pooled ≈ 0.128 Å, 16/20 under 0.20 Å). The **blind** arm
should get tighter … So the pooled ratio should fall below 15.6×."* The ratio did fall, as predicted. But
the tethered arm was **not** unchanged — it more than halved, from 0.128 Å to 0.0562 Å, and went from
16/20 to **20/20** under 0.20 Å. The reasoning behind the prediction was wrong: the shared-memory race
was in `bfgs_optimized`, which the tethered search runs too. A tether constrains *where* the search may
go; it does not make a racing optimiser deterministic.

So §4.3's headline is not corrected downward — it is **strengthened**: *every one of 20 tethered ligands
reproduces its pose to better than 0.16 Å mean pairwise spread across 5 seeds, on 3 protein series.* That
is an absolute statement, needs no baseline and no independence assumption, and it is now also
engine-verified for the arm it describes (§9.3.1).

The ratio, by contrast, is the weaker half and should be quoted as a range or not at all: 1.9× on `eg5`
against 7.4× on `cdk8` is a four-fold spread over three clusters, and the blind arm's mean (0.3172 Å) is
dragged by a single outlier at 2.66 Å while its median is 0.1179 Å. **A pooled "15.6× more reproducible"
was never a sound summary and 5.65× is not either.** What survives is the absolute tethered number and
the direction.

#### 9.5.1 The thrombin box ladder: the tethered arm is flat, the untethered arm is not (resolves W2-A6b)

`thrombin lig_1a`, box **centre held fixed** at the union-box centre and only the **side** grown, so box
volume is the only variable. 5 seeds per cell. This is the direct test of §5.5's *"box-coupled sampling
deficiency"* hypothesis. The published ladder had **no machine-readable backing file at all** (audit
finding R-4) — it was typed from logs; `benchmark/box_ladder.sh` now writes a CSV with a `box_size`
column (`results/w4_box_ladder.csv`, ledger `w4d.merdiven-capali` PASS).

| arm | engine | 16.535 Å | 17.872 Å | 21.000 Å | 26.000 Å | 32.872 Å |
|---|---|---|---|---|---|---|
| **tethered** | CPU | 5/5 · 0.38 Å | 5/5 · 0.42 | 5/5 · 0.41 | 5/5 · 0.41 | 5/5 · 0.43 |
| **tethered** | CUDA | 5/5 · 0.39 | 5/5 · 0.38 | 5/5 · 0.38 | 5/5 · 0.39 | 5/5 · 0.39 |
| **tethered** | OpenCL | 5/5 · 0.44 | 5/5 · 0.38 | 5/5 · 0.39 | 5/5 · 0.40 | 5/5 · 0.41 |
| untethered | **CPU** | 5/5 · 0.42 | 5/5 · 0.37 | 5/5 · 0.41 | 5/5 · 0.41 | **5/5 · 0.37** |
| untethered | CUDA | 5/5 · 0.40 | 5/5 · 0.60 | 5/5 · 0.42 | 5/5 · 0.66 | **2/5 · 5.84** |
| untethered | OpenCL | 5/5 · 0.43 | 3/5 · 1.46 | 3/5 · 1.47 | 4/5 · 0.42 | **1/5 · 5.98** |

(cells are successes/5 and median RMSD; tethered affinity is −8.8 to −8.9 kcal/mol at every side.
150 runs, all `ok` — no missing outputs, so every cell is a measured pose, not a failed allocation.)

**The "box-coupled sampling deficiency" hypothesis is withdrawn.** It was proposed because pre-fix CUDA
returned **3.59 Å** on this ligand at the smallest box side while doing fine at larger ones, with
identical `search_depth` and `bfgs_steps` — which looked like a box-dependent sampling bug. Post-fix the
same cell returns **0.39 Å**. It was the shared-memory race, and §5.5's verdict (b) *"the blind arm is
contaminated … the largest outstanding threat to the headline"* is now past tense.

**The CPU row is the one that matters, and it rules out the interpretation I reached first.** Seeing only
the two GPU rows, the obvious reading is *"blind box sensitivity is ligand-dependent and averages out
across a 9-target set"* — the ladder collapses on this ligand while the 72-ligand PLB aggregate moved
2.8 points. **CPU refutes that.** CPU is **5/5 at every box side on both arms**, median 0.37–0.42 Å,
including the 32.872 Å cell where CUDA scores 2/5 and OpenCL 1/5. The ligand is not the problem and
neither is the box as such.

What differs is the **search budget per unit of search volume.** The GPU heuristic is computed from the
ligand and ignores the box: the logs show `search_depth: 15 || bfgs_steps: 18` at **both** 16.535 Å and
32.872 Å — identical Monte-Carlo effort for a search space 7.8× larger. CPU's `--exhaustiveness 16` buys
16 independent restarts, which evidently still covers the large box. So:

> **Operational warning.** On `Vina-GPU-2-1-CUDA` and `AutoDock-Vina-GPU-2-1`, growing the box does
> **not** grow the search. `--search_depth` is left at a ligand-derived default that is blind to box
> volume, so a generous box silently under-samples. The untethered arm pays for this; **the tethered arm
> does not, because the restraint removes the volume from the problem** — which is, concretely, what a
> position tether buys you on a GPU engine.

This is a **hypothesis about the mechanism**, consistent with the numbers but not yet isolated: a direct
test (CUDA untethered at 32.872 Å with `--search_depth` raised to 30 / 60 / 120) was attempted and
**discarded as confounded** — it ran while another GPU job held 3.7 GB of the card's 6.1 GB and most runs
produced no output at all, which is an allocation failure, not a search result. It is listed as open in
§10 and must be re-run on an idle GPU before the mechanism is asserted.

What is *measured* and does not depend on the mechanism: the published **3.59 Å** cell is now **0.39 Å**,
the tethered arm is 5/5 in all 15 cells across three engines, and the untethered large-box failure is
**GPU-only**.

#### 9.5.2 The budget test: §9.5.1's mechanism is no longer a hypothesis

§9.5.1 reported that the **untethered** GPU arm collapses at the largest box side (32.872 Å) while the
tethered arm is flat, and offered a mechanism: `--search_depth` does not scale with box volume, so the
engine spends the same 15 steps on a 16.5 Å box and a 32.9 Å one. That was labelled a hypothesis because
the direct test had to be discarded — I had run it while another GPU job held 3.7 of 6.1 GB, and most
runs produced no output (allocation failure, not a search result).

Re-run on an idle card under `forum/bin/gpulock`: thrombin/`lig_1a`, untethered, CUDA, box 32.872 Å,
5 seeds per depth (`forum/data/wave4/b3/searchdepth/searchdepth.csv`, `bin/searchdepth_table.py`).

| `--search_depth` | success / 5 | median RMSD | worst |
|---|---|---|---|
| **15** (what the collapse was measured at) | **2/5** | **5.84 Å** | 6.02 Å |
| 30 | **5/5** | 0.68 Å | 1.47 Å |
| 60 | 5/5 | 0.43 Å | 1.47 Å |
| 120 | 5/5 | 0.43 Å | 0.52 Å |
| 240 | 5/5 | 0.42 Å | 0.43 Å |

**Doubling the budget once removes the collapse entirely, and it saturates at 60.** The mechanism is
confirmed: the GPU untethered arm's failure at a large box is a **search-budget** failure, not a
box-size failure, and `search_depth` not scaling with box volume is the cause. The tethered arm is 5/5
at every box side in §9.3's ladder without any budget change, because the tether shrinks the space being
searched — which is the feature working as designed, measured from the other direction.

Ledger `w5.butce-kurtarir`, `w5.butce-doyum`, `w5.butce-15-cokus`, all PASS. §10 item 1 is closed.

#### 9.5.3 Dispersion on all nine clusters: the project's only cluster-level significant result (closes §10 item 5)

§9.5 re-measured pose dispersion and it got *stronger*, but on the same **3 pilot clusters** the original
VS13 used. §10 item 5 called that "breadth, not correctness". The remaining six clusters were measured
(`disp.sh`, now under `gpulock` and with a non-fatal box gate), giving **9 clusters**.

Metric unchanged: per ligand, the **mean pairwise in-place core RMSD** over the 10 pairs from 5 seeds —
a continuous quantity, never thresholded. Paired per ligand across arms. The paired set is **60 of 63
ligands**: the three missing are exactly arm C's three refusals (`cdk8/lig_21`, `pfkfb3/lig_26`,
`pfkfb3/lig_29`, §9.6.2), which have no tethered pose to measure.

| | tethered | blind | ratio |
|---|---|---|---|
| mean pairwise core RMSD | **0.0633 Å** | **0.2660 Å** | **4.21×** |
| under 0.20 Å | **59/60** | 36/60 | |

**Cluster-level sign-flip p = 0.0117** (9 clusters, design floor 0.0039), **8 of 9 clusters favouring
the tether.** This is the **only claim in this project that is significant at the correct unit of
analysis.** Every accuracy comparison — §4.1, §4.7, §9.1, §9.2, §11.2 — fails at the cluster level.

**It is robust to every exclusion worth making** (`bin/disp_sensitivity.py`) — *and, since
25 November, to every exclusion whether or not I thought it worth making* (`bin/birak_k_out.py`,
ledger `w7d.birak3-kirilganlik`; the external audit's objection was that **I chose the five variants
below**):

| exhaustive leave-k-out | combinations | break p < 0.05 | worst p |
|---|---|---|---|
| drop any **1** cluster | 9 | **0 of 9** | 0.0234 |
| drop any **2** clusters | 36 | **0 of 36** | 0.0469 |
| drop any **3** clusters | 84 | **56 of 84** | 0.0938 |

**The drop-3 row is the honest limit of this result, and it needs its floor read with it.** Six clusters
admit only p ∈ {0.0312, 0.0625, 0.0938} — there is no attainable value between 0.031 and 0.063 — so
"fails at six clusters" is in part a resolution limit rather than an instability, which is also why the
hand-picked `− all three` variant below lands exactly on 0.0312. But it is a real limit: **this result
needs 8 or 9 clusters, and on an arbitrary 6 of them it would not have been significant.** That is now
on the record instead of resting on five exclusions I selected.

The five variants I did pick:

| variant | clusters | ligands | ratio | p | floor |
|---|---|---|---|---|---|
| all 9 | 9 | 60 | 4.21× | **0.0117** | 0.0039 |
| − `pfkfb3` (the weakest cluster, 1.2×) | 8 | 55 | 4.42× | **0.0156** | 0.0078 |
| − `pfkfb3` − `cdk8` (the two with arm C refusals) | 7 | 49 | 3.93× | **0.0312** | 0.0156 |
| − `shp2` (the one cluster that inverts) | 8 | 53 | 4.36× | **0.0078** | 0.0078 |
| − all three | 6 | 42 | 4.11× | **0.0312** | 0.0312 |

Worst p across variants **0.0312**; the ratio stays in **3.93–4.42×**. In the last two variants p equals
its own design floor, i.e. every remaining cluster agrees.

**Three things must be said with it.**

1. **This is reproducibility, not accuracy.** It says the tethered search returns the *same* pose run to
   run; it says nothing about whether that pose is *right*. The accuracy claims remain non-significant,
   and §11.6 shows the pose can be consistently wrong when the template is wrong. A method that
   reproduces an error precisely is still reproducing an error.
2. **One cluster inverts, and it is not a problem being hidden.** `shp2` gives 0.5× — blind is *more*
   reproducible there. But the values are tethered 0.0019–0.0563 Å and blind 0.0023–0.0230 Å: both arms
   are **10–20× below** the 0.20 Å threshold, so the inversion is between two values that are equally
   and extremely good. `shp2` is a tight, constrained pocket where blind docking is already
   deterministic; the restraint's own force contributes a little motion where none was needed.
3. **The pooled ratio is still a range, not a number.** Per cluster it spans **0.5× to 15.2×**
   (`shp2` 0.5, `pfkfb3` 1.2, `eg5` 1.9, `tnks2` 15.2). §9.5's instruction to quote it as a range or not
   at all stands, and the published **15.6×** remains withdrawn.

**Why this claim survives when the accuracy claims did not**, which is the most transferable lesson here:
the effect is large (4.2×), consistent in direction across 8 of 9 clusters, and measured on a
**continuous** quantity. Every accuracy comparison in this project binarises a continuous measurement at
2.0 Å and throws away most of the information in doing so — and §11 then showed how much the answer
depends on exactly where that cut is placed. The dispersion metric never binarises, and it is the one
that holds up. That is an argument for reporting distributions rather than pass rates, the same
conclusion §11.4 reached from the other direction.

> **A limitation of the metric was found, fixed, and it weakened this result.** The core coordinates were
> originally extracted from each docked pose by re-running `--prepare_tether` on it, which needs the
> scaffold query to match the pose's mol2 — round-tripped from PDBQT by Open Babel, so bond and
> aromaticity perception can change. On `pfkfb3`, whose rigid core is **26 atoms** (the largest; `eg5`'s
> is 7), the match failed on most members (`scaffold not found in reference; partial 20/26`), leaving
> **1 of 7** ligands in the tethered arm. The conversion fails on the *input* file too, so this was never
> about the docked pose.
>
> `forum/bin/disp_cores_byindex.py` replaces the re-match with an **atom-index** extraction: the output
> PDBQT preserves the input's atom order (verified: identical atom counts), so the core atoms' indices
> are determined once in the input and read directly from every seed's output. No conversion at all.
> It recovers 615 cells against 575, and the paired set goes from 56 to **60 — every ligand that has a
> tethered pose.**
>
> **Validating it caught my own bad test first.** I compared the two extractions' raw coordinate lists
> element-wise and 185 of 575 cells differed by ~2.44 Å. The cause is not an error: the old re-match
> sometimes picks a **symmetry-equivalent** labelling (on `eg5/lig_CHEMBL1082248` the map is
> `(0,1,6,5,4,3,2)` — a ring reversal). Same atom set, different order. The right test is whether the
> labelling is **consistent across the 5 seeds** of a ligand, because a consistent relabelling leaves
> pairwise RMSD unchanged. It is: of 115 compared ligands, 37 are relabelled and **0 are inconsistent**,
> and the per-ligand mean pairwise RMSD agrees for **all 115** (`ETIKETLEME-TUTARSIZ: 0`,
> `OLCU-UYUSMAZLIGI: 0`). **So the old numbers were not wrong — the old denominator was.**
>
> And the fix **weakened the headline**: 4.42× → 4.21×, p 0.0078 → 0.0117, because the single `pfkfb3`
> ligand that happened to survive the old extraction was a favourable one (3.7×) and the cluster with all
> five is 1.2×. That is a **selection effect removed**, which is the point of fixing it. Ledger
> `w6.dagilim60-p`, `w6.dagilim60-saglam`, `w6.dagilim60-oran`, `w6.dagilim60-sub020`,
> `w6.dagilim60-esli-60`, `w6.cekirdek-cikarim-esdeger`, `w6.cekirdek-cikarim-olcu`,
> `w6.cekirdek-kurtarma`.

#### 9.5.4 The same comparison on the CPU configuration: the significance does not transfer

§9.5.3's result was measured on the **CUDA** configuration (`disp.sh`: `--thread 8000`, heuristic
`search_depth`, seeds 1–5). When the GPU became unavailable (§10 item 10) the same metric was recomputed
from the **CPU** poses that already existed for all 14 series (`--exhaustiveness 16`, seeds
42/7/99/1234/2718) by index-based core extraction — no new docking
(`bin/disp_cores_byindex.py … cpu`, `bin/disp_engine_diff.py`).

| measurement | series | ratio | cluster p | worst exclusion variant | inverted series |
|---|---|---|---|---|---|
| **CUDA** (§9.5.3, published) | 9 | **4.21×** | **0.0117** ✓ | 0.0312 | 1 (`shp2`) |
| **CPU** | 9 | **2.50×** | **0.0508** ✗ | 0.0938 | 3 (`eg5`, `pfkfb3`, `shp2`) |
| **CPU** | 14 | **4.50×** | **0.0094** ✓ | 0.0186 | 4 (+`hif2a`) |

**On the same 9 series the significance does not transfer: p = 0.0117 on CUDA, p = 0.0508 on CPU.** The
cause is in the baseline, measured on the same 63 ligands: the **blind** arm is **2.19× more
reproducible on CPU** (0.1166 Å against 0.2559 Å) while the tethered arm moves only 1.32× (0.0480 against
0.0633). A more exhaustive CPU search converges more consistently, so the blind baseline it is compared
against is tighter and the ratio halves — 4.05× on CUDA, 2.43× on CPU over the common ligands
(ledger `w7.dagilim-motor-farki`, `w7.dagilim-oran-motor-2`).

At **14 series on CPU** the comparison is significant again (4.50×, p = 0.0094, worst variant 0.0186,
floor 0.0001) — but §13 shows why, and it is not reassuring: the five added series include `thrombin`
(blind dispersion 0.94 Å) and `tyk2` (0.87 Å), i.e. series where the blind search is very irreproducible,
and §13.1's ρ = +0.974 for the dispersion *ratio* against blind dispersion ~~shows this is
predicted~~ **is itself a coupling artifact** (the ratio is `blind / arm C`, so it was correlated
against its own numerator; expected +0.944 under the correct null, p = 0.100 — see the retraction box at
the head of §13). **The concern in this paragraph survives the retraction without it:** `thrombin` and
`tyk2` have blind dispersions of 0.94 Å and 0.87 Å against a nine-series median near 0.06 Å, and adding
two such series to a ratio-based comparison is a selection fact that needs no correlation to state.

> **So §9.5.3's status has to be stated more carefully than "the project's only significant result".**
> The *direction* is consistent everywhere — the tethered search is more reproducible than blind in 10 of
> 14 series and in every pooled configuration measured. The *significance* is configuration-dependent:
> it holds on CUDA/9, fails on CPU/9, and holds on CPU/14. Quote it as **a 2.4–4.5× reproducibility
> advantage whose significance depends on the baseline configuration and on which series are in the set**,
> never as a single p-value. Ledger `w7.dagilim-cpu14-p`, `w7.dagilim-cpu14-saglam`,
> `w7.dagilim-cpu9-anlamsiz`, `w7.dagilim-cpu9-varyant-dusuyor`, `w7.dagilim-cpu14-oran`.

### 9.6 §4.7's actionable finding, actioned: the resolve tolerance (resolves W2-A2)

§9.2 established that arm D's apparent harm is not a tethering effect but a **reference-production
failure**: the rule-selected template's own blind pose does not resolve against the analog in 3 of the
8 measured series, and a cell with no reference is not a method failure. The `--tether_resolve_tol`
sweep is the one measurement that acts on this. Arm D, 9 clusters × 7 analogs × 5 seeds × **5 tolerance
values = 1575 rows** on the fixed engine (`forum/data/wave4/vs12/sweep.csv`, `bin/sweep_tol_table.py`).
70 `cdk8` rows are dropped as `box_gate_refused` (the C-4 gate, §9.2) leaving **301 cells per tolerance**.

| `--tether_resolve_tol` | attempted | refused | refused % | strict success | attempted-only success *(mislabelled "fallback success" until 25 Nov — it is not a fallback rate; the real fallback-to-blind figures are in the withdrawal box in §9.6.1)* |
|---|---|---|---|---|---|
| **0.3 (the default)** | 301 | **105** | **34.9 %** | 175/301 | 175/196 |
| 0.5 | 301 | 38 | 12.6 % | 224/301 | 224/263 |
| 39 | **ON THE NON-CIRCULAR SET THE ATOM-INDEX FIX NEARLY TRIPLES THE SHIPPED ARM, AND THE BINDING CONSTRAINT WAS THE GATE, NOT THE RESTRAINT (29 November, W14/Q1+Q4-b).** Four arms, same recipe as the published measurement (5 seeds, per-ligand majority, obrms on the top pose, 2.0 A), 140 cells each, on the CDK2 crystal set of row 36: **blind 1/28 · arm C shipped 7/28 · arm C with the recommended knobs 10/28 · atom-index path 20/28**. The shipped arm measured only 40 of its 140 cells (85 refused by the resolution gate); the atom-index path -- same restraint, same k, same anchors, only the anchor carried as an atom index instead of a coordinate -- measured 125 and took series `cdk2x_c3` from **0/7 to 6/7**. Three separate conclusions: (a) the restraint beats blind on a non-circular set too (+21.4 points), which is this project's first non-circular accuracy evidence, but BOTH arms have collapsed in absolute terms and blind collapsed more, so the honest sentence is "absolute performance collapses, blind collapses further" -- pre-registered prediction Q1-a ("the advantage shrinks") therefore FAILED, in the other direction; (b) what limited the shipped feature was the gate, not the restraint; (c) a small symmetric core cannot be rescued by any arm (`cdk2x_c0` is 0/7 four times over, 9-atom symmetric core needing a 32 A box). NOT claimed: this replaces the published 14-series numbers. One protein, 28 analogs, one receptor, `thrombinx_c0` not docked, and with 4 series the design floor is 2*(1/2)^4 = 0.125, so cluster-level significance is arithmetically impossible here. `forum/bin/w14_q1_kos.sh`, `forum/bin/w14_q4b_kos.sh`, `forum/bin/w14_q1_karsilastir.py`, RAPOR Sect. 3.14. |
| 40 | **MAKING THE RESTRAINT A HARD CLAMP CHANGES NOTHING, ACROSS A 200x RANGE OF FORCE CONSTANT (29 November, W14/Q5-b).** Sect. 3.8 concluded that restraint HARDNESS explains almost nothing, but that whole sweep ran at `tol = 0.5` -- the flat bottom never changed. This run zeroed the flat bottom and swept the force constant instead: six series, 5 seeds, 210 cells per arm, internal control reproducing the published `k=5, tol=0.5` arm (38/42). Result: soft `k=5 tol=0.5` **38/42**, hard `k=5 tol=0` **40/42**, hard `k=100 tol=0` **40/42**, hard `k=1000 tol=0` **40/42** -- identical to the ligand across two orders of magnitude of k. Pre-registered prediction Q5-b ("stays within +/-2 ligands") held. So rDock's hard-clamp design and this project's soft flat-bottom penalty give the SAME answer on this set: the design choice was right for gradient continuity (Sect. 1.1) but is not discriminating for accuracy. `forum/bin/w14_q5_q3b.sh`, `forum/bin/w14_q5_karsilastir.py`. |
| 41 | **THE SIGN FLIPS WITH BOX SIZE, AND THAT IS THE ONLY MEASURED JUSTIFICATION FOR EMBEDDING THE RESTRAINT IN THE SEARCH (29 November, W14/Q3-b).** The project's hardest criticism (rows 27-28, RAPOR Sect. 4) is that post-hoc re-ranking of stock Vina's existing poses gives the same gain with ZERO engine changes. Q3-b adds a third axis: box size. Same 6 series, same 5 seeds, 32 A edge against the published tight boxes (15-22 A), and the tight-box baseline RECOMPUTED for those same 6 series rather than quoted: tight box -- blind 28/42, post-hoc **40/42**, in-search 38/42 (in-search **behind by 2**); 32 A box -- blind 22/42, post-hoc 33/42, in-search **37/42** (in-search **ahead by 4**). The mechanism is visible in the numbers: as the box grows, blind's 9-pose pool degrades and **you cannot re-rank a pose that was never generated**, so post-hoc falls 40 -> 33, while the in-search arm steers the search itself and falls only 38 -> 37. Pre-registered prediction Q3-b held, as a sign change. The defensible statement is therefore conditional: in-search restraint beats post-hoc **where the search problem is hard**; in the easy regime it does not, and there the zero-change post-hoc route should be preferred. Limits: 6 series, no significance test. **Both bugs in this run were the author's and both were caught by evidence lines**: the staging helper never copied `ligs/`, so the blind arm had no inputs and 12 arms died with `satir=0/40`; and the repair script wrote `W=$W/q3b CSV=$W/q3b_blind.csv`, and because bash applies command-prefix assignments left to right the CSV path shifted -- the engine was writing data while the driver printed `BASARISIZ satir=0/40`, i.e. **the evidence line itself lied**. `forum/bin/w14_q3b_kor.sh`, `forum/bin/w14_q3b_karsilastir.py`. |
| 42 | **A CLEAN CLONE OF BOTH GPU FORKS DID NOT COMPILE, AND THE DEFECT WAS INTRODUCED BY THE COMMENT TRANSLATION ITSELF (1 December).** An external review ran the three public repositories from a fresh clone and found that `lib/prepare_tether.cpp` in both GPU forks was missing six member declarations of `struct pt_match_choice` (`rmsd_idx`, `rmsd_best`, `band`, `ctx_best`, `ctx_second`, `gate_used`, `changed`) while the constructor still initialised them. Cause: the script that translated the Turkish comments into English walked forward from an anchor line while the line contained `//`, and the field declarations carry trailing comments, so it replaced the declarations with a single comment line. The three copies of `prepare_tether.cpp` had been byte-identical before (`a9b9e0ef`), which is the invariant the project asserts, and the edit broke it without being noticed because **only the CPU engine was rebuilt after the edit**. The GPU forks also still lacked the `_match.txt` block, so `CHANGES.md` claimed a feature they did not have. Fixed by copying the CPU file over both, which restores byte-identity (`5070e681`), the struct, and the atom-index output; all three engines now compile (CPU, CUDA 7,029,680 bytes, OpenCL 1,382,616 bytes). Second defect from the same session: the absolute home-directory path was replaced by `$HOME` across the tree, and in a Makefile `$HOME` reads as `$(H)` followed by `OME`, so Vina-CUDA's `NVCC_COMPILER` expanded to `OME/cuda126/bin/nvcc`. Replaced with an overridable `CUDA_HOME ?= $(HOME)/cuda126`. **The lesson is the one this project already has on its list: a change that "only touches comments" is still a change, and the only evidence that it is harmless is a build.** |
| 43 | **AN EXTERNAL REVIEW RE-FOUND THE `--tether_file` INDEX TRAP, WHICH THIS REPOSITORY HAD ALREADY DOCUMENTED AND THEN FAILED TO SURFACE (1 December).** `--tether_file` indexes the engine's MOVABLE ATOM array, and PDBQT ATOM line order is a permutation of it (`parse_pdbqt.cpp::postprocess_branch`). A file built from line numbers restrains the wrong atoms with no warning. **This was known**: the 1t46 pilot recorded it months ago, and `validation/1t46/` carries `vina_atoms.txt` (the index-to-coordinate map harvested from a `--tether_k 0` all-atom pass), `scaffold_fixed.tether`, and `scaffold_auto_FILEORDER_BUGGY.tether` kept as a cautionary example; its README states that 27 of 39 atoms differ between the two orderings. The failure was one of surfacing, not of discovery: the knowledge sat in a pilot directory nobody opens, the top-level README said nothing, no tool reused it, and no test asserted it, so an outside reader hit the trap. Three things changed. `benchmark/make_tether_file.py` writes a correct file by asking the engine for its own numbering and refuses rather than guess (it refuses on macrocycle ligands, where Meeko's ring-closure pseudo-atoms sit exactly on real atoms and the match is not unique). The README documents the trap. And `test/engine_checks.sh` E4 asserts it against the committed 1t46 data: a live probe reproduces `vina_atoms.txt` to **0.00000 A** across 39 atoms, `scaffold_fixed.tether` is self-consistent, and the file-order version is not, two of its three anchors landing **5.715 A** and **5.758 A** from the atoms they name. That third assertion is what keeps the check from being vacuous. **A note on the first version of this row:** it presented the probe technique as new. It was a rediscovery of the pilot's own method. |
| **0.75** | 301 | **3** | **1.0 %** | 259/301 | 259/298 |
| 1.0 | 301 | 3 | 1.0 % | 259/301 | 259/298 |
| 1.5 | 301 | 3 | 1.0 % | 259/301 | 259/298 |

**"Fewer refusals" is not by itself an improvement** — a refusal may be protecting the user from a tether
bound to the wrong atom. So the number that decides it is the one below: what do the cells that the
default *refused* actually do once they resolve?

| tolerance | cells recovered (of the 105) | of those, RMSD ≤ 2.0 Å | success | median RMSD |
|---|---|---|---|---|
| 0.5 | 67 | 49 | 73.1 % | 0.58 Å |
| **0.75** | **102** | **84** | **82.4 %** | **0.67 Å** |
| 1.0 / 1.5 | 102 | 84 | 82.4 % | 0.67 Å |

The comparison baseline is **89.3 %** (175/196) — the cells that already resolved at the default. So the
recovered cells succeed at 82.4 % against a 89.3 % baseline: **7 points below, not garbage.**

> ### Correction (25 November): "the default was discarding good work" compared the wrong two sets
>
> The sentence that stood here — *"The default was discarding good work, not filtering bad work"* — is
> **withdrawn.** The external audit found the error and I reproduced it from
> `forum/data/wave4/vs12/sweep.csv` before accepting it.
>
> 82.4 % was compared against the 89.3 % scored by a **different set of cells** (the ones that already
> resolved). The decision-relevant comparison is against what **those same 102 cells** score when the
> resolver refuses them — because a refused cell does not vanish; it gets docked some other way. Blind
> docking on exactly those 102 cells scores **87/102 = 85.7 %** on the *same engine* as this arm D sweep
> (CUDA), against arm D's **84/102 = 82.4 %**. On these cells the refusal was **better** than the
> acceptance.
>
> The verdict therefore depends on a criterion that was never stated, and all three readings belong in
> the record (301 measurable cells, 9 series; 14 `box_gate_refused` cells excluded from both arms):
>
> | criterion — what happens to a refused cell | tol 0.3 | tol 0.5 | tol 0.75 |
> |---|---|---|---|
> | **attempted-only** (what the table above prints) | 175/196 = **89.3 %** | 224/263 = 85.2 % | 259/298 = **86.9 %** |
> | **refusal counts as a failure** | 175/301 = **58.1 %** | 224/301 = 74.4 % | 259/301 = **86.0 %** |
> | **refusal falls back to blind** — same-engine CUDA | 262/301 = **87.0 %** | 259/301 = 86.0 % | 259/301 = **86.0 %** |
> | **refusal falls back to blind** — CPU blind *(cross-engine)* | 264/301 = **87.7 %** | 259/301 = 86.0 % | 259/301 = **86.0 %** |
> | 56-ligand majority vote | **52/56** | 52/56 | **52/56** |
>
> *(Engine correction, 25 November: the first version of this box gave only the CPU-blind row and
> labelled the whole table "CPU", although `sweep.csv` is a CUDA arm D run. Comparing a CUDA arm against
> a CPU blind arm overstates the loss by two cells. The same-engine row is now the primary one; the
> direction is identical either way, and the majority-vote row shows the net gain is **zero**.)*
>
> **Reading them honestly:** raising the tolerance is a large win only if a refused ligand is simply
> abandoned. If a refused ligand is docked blind instead — which is what anyone running a screen would
> do — then raising the tolerance from 0.3 to 0.75 **costs 5 cells, 1.7 points.** It is not a disaster
> and it is not the win this section claimed. What survives unambiguously is the *descriptive* result:
> the default refuses 34.9 % of cells, 0.75 refuses 1.0 %, and the refusals are not concentrated on
> hard ligands — they succeed at 82.4 % once admitted. What does **not** survive is the inference that
> admitting them improves the pipeline.
>
> Ledger: `w7d.c-geri-dusme-olcutu`. This does not touch §13.4.3's arm C result, which is a different
> arm measured against blind rather than against another tolerance.

**And the cost is zero where it counts, but "unchanged" was too strong — and the reason is not what I
first wrote.** No cell changes status at any tolerance — 175/196 and mean RMSD 1.056 Å at 0.3, 0.5, 0.75,
1.0 and 1.5 alike, and `status` is identical in **196 of 196** cells. But **14 of the 196 are not
bit-identical**: their whole-molecule RMSD differs by up to **0.0596 Å** (10 also move
`rigid_core_rmsd`, 3 move affinity by 0.1 kcal/mol).

> **Why those 14 differ: data provenance, not mechanism (corrected twice, 25 November).** The first
> correction said the tolerance "changes which atoms carry a restraint". **That is impossible** and the
> second audit said so: the resolver is a deterministic `argmin` that either resolves *every* reference
> atom or throws and exits (`vina.cpp:867-908`), so a cell already `ok` at 0.3 gets the identical atom
> assignment at 0.5. The forensic evidence settles it: among tol ∈ {0.5, 0.75, 1.0, 1.5} there are
> **0** differing cells, and **14 of 14** of the changed cells' tol = 0.3 rows are identical to six
> decimals with the older `forum/data/wave4/vs11/arms_tight.csv` (arm D) — against **0 of 14** at
> tol = 0.5. The tol = 0.3 rows were **carried over from the earlier vs11 run**; tol ≥ 0.5 was
> regenerated by `sweep.sh` with freshly prepared PDBQTs. So the 14 cells measure a *run boundary*, not
> a tolerance effect, and the correct statement about the tolerance is the stronger one: **above 0.3 it
> changes nothing at all, in any field, in any of the 196 cells.** Ledger `w7d.196-degisen-14`,
> `w7d.14-hucre-koken`.

**Per series, the gain is in precisely the three §9.2 named:**

| cluster | 0.3 | 0.5 | 0.75 | 1.0 | 1.5 |
|---|---|---|---|---|---|
| pde2 | 22.9 % | **100 %** | 100 % | 100 % | 100 % |
| pfkfb3 | 37.1 % | **100 %** | 100 % | 100 % | 100 % |
| tnks2 | 0.0 % | 0.0 % | **100 %** | 100 % | 100 % |
| p38 / shp2 / syk | 100 % | 100 % | 100 % | 100 % | 100 % |
| eg5 | 74.3 % | 74.3 % | 74.3 % | 74.3 % | 74.3 % |
| mcl1 | 65.7 % | 65.7 % | 65.7 % | 65.7 % | 65.7 % |
| cdk8 | 0.0 % | 0.0 % | 0.0 % | 0.0 % | 0.0 % |

§9.2's sentence was *"automatic template selection fails to produce a usable reference in 3 of the 8
measured series"* — **those three series are exactly the three the tolerance fixes**, and they go to
100 %. `eg5` and `mcl1` do not move at any tolerance: those are genuine method failures, not resolution
failures, and the sweep separates the two populations cleanly. `cdk8` does not move either, but for a
third reason: its surviving seed-42 cells all dock at 4.1–4.8 Å, i.e. the blind template pose itself is
wrong there.

Cluster-level paired gain, 0.3 → 0.75: **+26.7 points, sign-flip p = 0.2500** with **3 informative
clusters of 9** (six are exactly zero and contribute no information, correctly). With 3 informative
clusters the smallest obtainable p is 2 × (½)³ = 0.25, so this is the floor, not a weak result — but it
is still not significance, and is not quoted as such.

#### 9.6.1 Why loosening this tolerance is safe: the ambiguity guard is the real protection, and it works

The obvious objection to raising `--tether_resolve_tol` is that a looser match can bind a reference
coordinate to the **wrong** ligand atom. The engine has a separate guard for that,
`--tether_ambiguity_tol` (default 0.5 Å), and the sweep tested it without being asked to.

**All 3 remaining refusals at tolerance 0.75, 1.0 and 1.5 are the same cell, `cdk8/lig_21`**, and the
message changes class as the tolerance rises:

| tolerance | engine's refusal |
|---|---|
| 0.5 | `reference atom 3 … has no movable ligand atom within 0.500 A (nearest is 0.688 A away)` |
| 0.75 / 1.0 / 1.5 | `reference atom 3 … **is ambiguous**: nearest movable atom is 0.688 A away, second-nearest 0.979 A (within 0.500 A of each other)` |

Once the tolerance is loose enough to admit the atom, the ambiguity guard sees that two candidate ligand
atoms are only 0.291 Å apart and refuses rather than picking one. **The engine never silently binds the
wrong atom.** That is the property that makes loosening `resolve_tol` defensible: the distance threshold
is not the safety mechanism — the separation threshold is — and the separation threshold is verified to
fire (ledger `w5.belirsizlik-korumasi`, `w5.belirsizlik-tol05-farkli`).

`cdk8/lig_21` is also the ligand **arm C** refuses at every seed, every box and all three engines
(§10 item 6). Independently of this sweep, `forum/bin/resolve_margin.py` — pure geometry, no docking —
shows why: 5 of its 11 reference atoms exceed the 0.3 Å default, the worst at **0.811 Å**, and two of
them have nearest/second-nearest margins of **0.188 and 0.065 Å**. Two independent routes reach the same
cell, and both say the same thing: this one is not a threshold case.

> ### Recommendation WITHDRAWN (25 November)
>
> This paragraph recommended `--tether_resolve_tol 0.75` as what the benchmark would use if the sweep
> were repeated. **That recommendation is withdrawn.** Two independent audits
> (`forum/audit-w5/out/gemini/BULGULAR.md` §C, `forum/audit-w5/out/codex/BULGULAR.md` §G5) showed the
> recommendation rests on the wrong comparison, and I reproduced both from
> `forum/data/wave4/vs12/sweep.csv` before accepting it.
>
> On the **canonical criterion this document tells the reader to quote** — a refused cell falls back to
> blind docking rather than vanishing — raising the tolerance **lowers** total accuracy:
>
> | | tol 0.3 | tol 0.5 | tol 0.75 |
> |---|---|---|---|
> | fallback-to-blind, **same-engine (CUDA) blind** | **262/301 (87.0 %)** | 259/301 (86.0 %) | 259/301 (86.0 %) |
> | fallback-to-blind, CPU blind *(cross-engine, secondary)* | 264/301 (87.7 %) | 259/301 (86.0 %) | 259/301 (86.0 %) |
> | 56-ligand majority vote | 52/56 | 52/56 | 52/56 |
>
> And on the 102 recovered cells, arm D scores **84/102 (82.4 %)** against the same-engine blind arm's
> **87/102 (85.7 %)** on those very cells. **Forcing a badly-aligned MCS reference to resolve is worse
> than leaving that ligand to a blind search.** The ambiguity-guard argument above is still correct and
> still worth having — the engine never silently binds the wrong atom — but *being safe from
> mis-assignment* is not the same as *being worth doing*, and this paragraph conflated the two.
>
> What stands: the **descriptive** results. The default refuses 34.9 % of arm D cells and 0.75 refuses
> 1.0 %; the refused cells are not junk (82.4 % succeed once admitted); the diagnostic improvements of
> §9.6.3 are independent of all this. What does not stand: that admitting them improves the pipeline, or
> that the default is "too tight". On this evidence the shipped default of 0.3 is **not shown to be
> wrong**, and it is unchanged in the tree. Ledger `w7d.c-geri-dusme-olcutu`, `w7d.tol-tavsiye-geri`.

#### 9.6.2 The same question on arm C, with the answer predicted first (closes §10 item 6)

§9.6.1 reached `cdk8/lig_21` from the arm D sweep on the GPU. The same question was then put to **arm C
on the CPU**, with all four predictions written to `forum/data/wave5/armC_tol_prediction.md` and pinned
in the ledger (`w5.tahmin-armC-tol`) **before any docking ran** — so the predictions could not be
adjusted to the result. 14 ligands (the two affected clusters, refusers *and* controls) × 4 tolerances
× 5 seeds = 280 CPU runs (`benchmark/armC_tol_ladder.sh`, `bin/armC_tol_table.py`).

| tolerance | cells | outcome |
|---|---|---|
| 0.3 (default) | 70 | 55 ok, **15 unresolved** |
| 0.5 | 70 | 65 ok, 5 unresolved |
| 0.85 | 70 | 65 ok, **5 ambiguous** |
| 1.0 | 70 | 65 ok, **5 ambiguous** |

| ligand | 0.3 | 0.5 | 0.85 / 1.0 | RMSD once recovered | contact | polar |
|---|---|---|---|---|---|---|
| `pfkfb3/lig_26` | unresolved ×5 | **ok ×5** | ok ×5 | **0.376 Å** | 1.000 | 1.000 |
| `pfkfb3/lig_29` | unresolved ×5 | **ok ×5** | ok ×5 | **0.695 Å** | 1.000 | 1.000 |
| `cdk8/lig_21` | unresolved ×5 | unresolved ×5 | **ambiguous ×5** | — | — | — |

**All four recorded predictions held.**

1. `pfkfb3/lig_26` and `lig_29` resolve at 0.5 — **held**, 5/5 seeds each.
2. `cdk8/lig_21` still refuses at 0.5 — **held**, 5/5.
3. `cdk8/lig_21` at 1.0 is refused *by the ambiguity guard*, not silently resolved — **held**, 5/5
   `ambiguous`. This was the falsifiable one: the prediction said explicitly that an `ok` here would mean
   the guard does not work and would be **a defect**. It is not a defect. And the refusal changes class
   exactly where predicted — `unresolved` below 0.82 Å, `ambiguous` above it, because the atom's nearest
   distance is 0.811 Å and its nearest/second-nearest margin is 0.065 Å.
4. The recovered poses are good — **held**: worst RMSD 0.697 Å, contact recovery 1.000 on all 10 cells.

**Cost, again exactly zero:** the 55 cells that resolved at the default are unchanged at every tolerance
(mean RMSD 0.451 Å, worst 0.981 Å, 55/55 under 2.0 Å at 0.3, 0.5, 0.85 and 1.0 alike), and no control
ligand was newly refused. Per seed the RMSD is *identical* between tolerances, with a seed spread of
0.016 Å on `lig_26` — `--tether_resolve_tol` touches resolution only, and the tethered search is
deterministic to well under the criterion (§9.5).

**So §10 item 6 resolves into two different things wearing one label:**

- **Two of the three refusals are a default that is too tight.** They recover at 0.5 with 0.38 and 0.69 Å
  poses and full contact and polar recovery, at no cost to anything else. Together with §9.6's arm D
  result this is the same conclusion from two arms, two engines and an independent pure-geometry tool.
- **One is not a tolerance problem at all.** `cdk8/lig_21`'s aligned analog deviates up to **0.811 Å**
  from the reference on the scaffold, 5 of its 11 reference atoms exceed the default, and two sit almost
  equidistant between two candidate ligand atoms (margins 0.188 and 0.065 Å). No tolerance setting
  reaches it safely, and the engine is right to refuse it. **The remaining design item is scaffold
  alignment quality for this one ligand** — not a threshold, not the search, and not a measurement gap.

Ledger `w5.merdiven-T1` … `w5.merdiven-T4`, `w5.merdiven-bedel-sifir`, `w5.merdiven-ret-sinifi`,
`w5.merdiven-kurtarma-tam`, all PASS.

#### 9.6.3 The actual defect was a missing diagnostic, and it is now fixed in the code

§9.6.1 and §9.6.2 between them showed that the engine was behaving correctly in every case: it refused
what it should refuse, by the right mechanism, for the right reason. **The defect was that nobody could
tell which reason.** A single message —

> `Tether reference atom 1 at (…) has no movable ligand atom within 0.300 A (nearest is 0.314 A away)`

covers two situations whose remedies are **opposite**: a tolerance that is merely tight (raise
`--tether_resolve_tol`) and a *wrong atom correspondence* (raising the tolerance makes it worse; use
`--scaffold_strict`). 105 of 301 arm D cells and 15 of 70 arm C cells were refused with that message,
and distinguishing them took a tolerance ladder, a sweep on two engines and a purpose-built geometry
tool. **`prepare_tether` had every number needed to say it at prep time, seven steps earlier.**

Two diagnostics were added to `prepare_tether.cpp` in **all three engines** (parity kept):

1. **Batch alignment outlier.** The scaffold-alignment RMSD is already computed per member. The check is
   *within-batch* — an absolute threshold is useless, since a good batch sits near 0.03 Å and a weak one
   near 0.3 Å — so it flags a member above **5 × the batch median and above 0.20 Å**. On `cdk8` it
   prints `lig_21  RMSD 0.5583 A = 12.8x the batch median` and names `--scaffold_strict`. Across all
   nine clusters it fires on **exactly that one member**: the other eight have maxima of 0.0046–0.1564 Å
   and stay silent. `pfkfb3`, whose refusals are a *tolerance* problem, correctly does **not** trigger
   it — the two failure modes are separated, not merged.
2. **Resolve prediction.** `pt_align_one` now also computes, for each reference coordinate it writes,
   the distance to the nearest heavy atom of the aligned analog (`d1`) and the separation to the
   second-nearest (`d2 − d1`) — the two quantities the docking engine itself uses. It then reports:
   - `TOLERANCE TOO TIGHT … Pass --tether_resolve_tol 0.50 or larger` for `pfkfb3/lig_26`
     (worst 0.446 Å, separation 0.887 Å), and `0.40` for `lig_29` (0.333 Å, 1.010 Å) — both values were
     checked and both work;
   - `AMBIGUOUS MATCH … Raising --tether_resolve_tol will NOT help … Use --scaffold_strict` for
     `cdk8/lig_21` (worst 0.810 Å, separation **0.065 Å**).

**Validation of the new geometry.** This is new numeric code in the deliverable, so it is cross-checked
against an independent implementation: `forum/bin/resolve_margin.py`, which was itself validated against
the engine's own refusal messages. Over all **63 ligands: 0 disagreements, largest difference 0.0010 Å**
(the reference file is written to three decimals, so 0.001 Å is the expected rounding). The C++ note
also fires for exactly the members the Python tool puts above 0.3 Å — no false negatives.
Fixture `forum/fixtures/w5_resolve_crosscheck.sh`, ledger `w6.resolve-caprazi`.

**It changes no docking behaviour**, which is checked rather than asserted: the tethered-output hash
fixture (`w6.capali-bayt`) and the stock-Vina byte-identity fixture (`w6.stock-parite`) both still PASS
after the rebuild, along with the unit suite (8 groups) and flag parity. A second fixture,
`forum/fixtures/w5_prep_diagnostic_check.sh` (ledger `w6.prep-teshis`), asserts the diagnostic gives the
**right class** on `cdk8` and `pfkfb3`, the **wrong class on neither**, stays silent on three clean
clusters, and is silenced on `cdk8` by `--scaffold_strict`.

> **Build state: complete and re-verified.** All three binaries are rebuilt and all three print the
> identical diagnostic with identical numbers — `batch median 0.0436 A`, `lig_21 RMSD 0.5583 A = 12.8x`,
> `AMBIGUOUS MATCH` — asserted by `forum/fixtures/w6_prep_diag_three_engines.sh` (ledger
> `w6.teshis-uc-motor`), which also refuses to pass on an empty signature so it cannot pass vacuously.
> The GPU rebuild was deliberately deferred until the §9.5.3 dispersion job had finished running those
> binaries, because recompiling a binary a measurement is executing is the concurrent-resource class this
> project has been bitten by three times. After the rebuild, **all eight claims that execute the GPU
> binaries were re-registered and re-verified, and all eight PASS** — including `w6.racecheck-0`
> (`compute-sanitizer` still reports 0 hazards) and the CUDA and OpenCL O6 behavioural claims. The CPU
> side is covered by `w6.capali-bayt` (tethered output hash unchanged) and `w6.stock-parite` (untethered
> output still byte-identical to the project's **previous generation** — see the correction
> below, this is a regression check and not upstream equivalence).

#### 9.6.4 The two knobs on all nine series: six predictions, all six held

§9.6.2 showed on **two** clusters that `pfkfb3`'s two refusals are a too-tight default and `cdk8/lig_21`
is a wrong atom correspondence. Recommending a default change needs the **cost** measured on all nine:
does the fix break what already works? Three configurations, 9 series × 7 analogs × 5 seeds = 315 cells
each, CPU, the recipe matched to the existing control `engine_armC_cpu.csv`
(`benchmark/armC_knobs.sh`, `bin/armC_knobs_table.py`). Six predictions were pinned before the
measurement (`forum/data/wave5/armC_knobs_prediction.md`, ledger `w6.tahmin-armC-knobs`).

| configuration | cells | statuses | ligand success |
|---|---|---|---|
| baseline — shipped defaults (tol 0.3, strict off) | 315 | 300 ok, **15 refused** | 57/63 |
| `--tether_resolve_tol 0.5` | 315 | 310 ok, 5 refused | 59/63 |
| `--scaffold_strict` (tol at the default 0.3) | 315 | 305 ok, 10 refused | 58/63 |
| **both** | **315** | **315 ok, 0 refused** | **60/63** |

The three refusals, per configuration:

| ligand | tol 0.5 | strict only | both |
|---|---|---|---|
| `pfkfb3/lig_26` | **ok ×5, RMSD 0.379 Å** | refused ×5 | ok ×5 |
| `pfkfb3/lig_29` | **ok ×5, RMSD 0.695 Å** | refused ×5 | ok ×5 |
| `cdk8/lig_21` | refused ×5 | **ok ×5, RMSD 1.062 Å** | ok ×5 |

**All six predictions held** (ledger `w7.knob-S1` … `w7.knob-S6`):

1. tol 0.5 recovers `pfkfb3`'s two, 5/5 seeds each — **held**.
2. tol 0.5 does not recover `cdk8/lig_21` — **held** (its worst reference atom is 0.811 Å).
3. `--scaffold_strict` recovers `cdk8/lig_21` **at the shipped default tolerance** — **held**.
4. Both together: **60/63 and zero refusals** — **held**.
5. `--scaffold_strict` changes **nothing else**: of 63 comparable ligands **exactly one** alignment
   differs, and it is `cdk8/lig_21` itself (0.5583 Å full match → 0.0338 Å on 10/11 atoms) — **held**.
   This was the falsifiable one: a side effect here would have invalidated "fixes three, breaks nothing".
6. No configuration breaks a baseline success: **57/57 preserved in all three** — **held**.

**Recommendation, with its limits.** `--tether_resolve_tol 0.5 --scaffold_strict` removes all three
refusals, raises arm C from 57/63 to **60/63**, and costs nothing measurable on 9 series × 5 seeds. The
shipped defaults are **not changed in this tree**: one arm, one engine and nine series are not enough to
change a default that other people's results depend on, and §11.3 is a standing reminder of how much a
threshold nobody re-examined can decide. The evidence is here; the decision is the user's.

### 9.7 The external Tier-B grid on all three engines (resolves W2-A8 and W2-A9)

The B4 union-box grid: 4 external targets, 8 analogs each, untethered vs tethered, **5 seeds**, now on
**all three engines** — 960 runs, **all `ok`**. The published version was CUDA-only on the pre-fix build
and the ⚠ box in §5.3 flagged it for a CPU/OpenCL re-measure rather than reporting it.
`results/w4_b4_union.csv`; ledger `w4d.b4-960-ok`, `w4d.b4-cpu`, `w4d.b4-cpu-capasiz`,
`w4d.b4-cuda-capali`, `w4d.b4-opencl`, all PASS.

**The box definition had to be recovered first.** `union_boxes.txt` lived in the deleted scratchpad
(audit finding R-3). The rule is documented — centre = the **docked analogs'** union bounding-box centre,
side = union longest extent + 5 Å — so it was re-applied from the source coordinates and the computed
sides match the published `size` column **4/4 exactly** (15.314 / 16.535 / 16.189 / 17.422 Å). Ledger
`w4.union-kutu` (PASS); this is the Tier-B counterpart of the C-5 45/45 check.

| engine | untethered pooled | seed spread | tethered pooled | seed spread |
|---|---|---|---|---|
| CPU `exh 16` | 97/160 = **60.6 %** | 6.2 pt | 155/160 = **96.9 %** | **0.0 pt** |
| CUDA post-fix | 99/160 = **61.9 %** | 12.5 pt | 154/160 = **96.2 %** | 3.1 pt |
| OpenCL | 99/160 = **61.9 %** | 6.2 pt | 155/160 = **96.9 %** | **0.0 pt** |
| published (pre-fix CUDA) | 61/160 = 38 % | 21.9 pt | 139/160 = 87 % | 9.4 pt |

| target | untethered /8 per seed (CPU) | tethered /8 per seed (CPU) |
|---|---|---|
| cdk2 | 2 2 1 3 1 — 9/40 | 8 8 8 8 8 — **40/40** |
| thrombin | 6 7 6 6 6 — 31/40 | 8 8 8 8 8 — **40/40** |
| tyk2 | 8 7 8 7 7 — 37/40 | 8 8 8 8 8 — **40/40** |
| ptp1b | 4 4 4 4 4 — 20/40 | 7 7 7 7 7 — 35/40 |

**Three predictions were recorded and all three held.**

1. *"The untethered pooled 38 % rises sharply."* It rises to **60.6 / 61.9 / 61.9 %**, a three-engine
   spread of **1.3 points**. The ⚠ box's estimate was *"the true untethered baseline is ~60 %, not 38 %"*
   — right to within half a point. **So the external B1/B2 gap is 36.3 points, not the withdrawn 49.**
2. *"The tethered arm should barely move."* 87 % → 96–97 %. It moved, because the race hit the tethered
   search too (same finding as §9.5), but it moved *up* and its seed spread went to **0.0 pt** on two of
   three engines — five seeds giving the identical per-target count.
3. *"CUDA thrombin 8/8 … no three-engine disagreement anywhere in the grid."* CUDA thrombin tethered is
   **39/40**, the one miss being `lig_2a` at seed 42 (3.04 Å). **§5.4's "three-engine disagreement on
   thrombin — CUDA only" is closed.**

**All 16 tethered misses in the whole grid are two ligands, and that is the most informative cell in this
table.** Fifteen of them are `ptp1b/lig_20669_2qbr` at **2.19–2.25 Å — on every engine and every seed**,
a reproducible near-miss sitting just over the 2.0 Å threshold; the sixteenth is the CUDA `thrombin
lig_2a` outlier. At a 2.5 Å criterion the tethered arm would be 160/160 on CPU and OpenCL and 159/160 on
CUDA. Two things follow: the tethered arm's residual "failure" rate on this external set is **one
threshold artifact**, and the fact that three independent implementations place that ligand within
0.06 Å of each other is itself evidence that the tethered search is deterministic to well under the
success criterion.

> **This reading was argued on RMSD grounds alone, and §11.5 has since confirmed it structurally:** those
> 15 cells have contact recovery 0.933 and polar recovery **1.000** — every crystal polar contact
> reproduced — and pass the structural criterion 15/15. The sixteenth, `thrombin/lig_2a`, is a genuine
> structural miss (contact 0.737). So the tethered arm's real structural failure count on this grid is
> **1 of 480**. §11.3 also shows the reverse: this section's 36.3-point gap is an *RMSD* gap, and it does
> not survive as a structural claim. Read §11 before quoting the gap.

> **A measurement of mine had to be thrown away to get this table.** The first CUDA pass reported 6
> `failed` cells and a pooled 92.5 %. The cause was me: I sent an ad-hoc `--search_depth` test to the
> same 6.1 GB card while the B4 CUDA job was running. The engine did not report an allocation error — it
> exited in **0.46 s** with *"Could not find any conformations completely within the search space"* and
> wrote an empty file, i.e. resource starvation disguised as a box-too-small diagnosis. All six cells
> succeeded on an idle card at 10–12 s and −8.7/−8.8 kcal/mol. Rather than patch six cells, the **whole
> CUDA block was dropped and re-measured** (`forum/data/wave4/b3/contaminated/`). Two guards now exist:
> `forum/bin/gpulock`, a single `flock` that harness runs **and** ad-hoc tests both take, and a
> starvation-signature rule — a sub-2-second GPU run carrying that warning is recorded as
> `gpu_starved`, not `failed`, and the rate scripts drop it from the denominator. This is the third
> instance in one session of the same class: **concurrent access to a resource another process is
> using** (the others being `rsync --delete` on live CSVs and two engines sharing a scratch directory).


### 9.8 What this project should actually claim

Three statements, all measured post-fix. The first two need neither an independence assumption nor a
baseline; the third needs a baseline but **not** an independence assumption — it is computed at the
cluster level, which is the unit the data were sampled at:

1. **The tether does what it says, and it does it identically everywhere.** Arm C reaches 90.5 % top-1
   success at 0.777 Å mean / 0.563 Å median RMSD over 300 successful runs; the **same 57 of 63 ligands**
   succeed on CPU, CUDA and OpenCL (0 divergent ligands, §9.3.1) and at 17 Å, 25 Å and 32 Å box sides
   (0 divergent ligands, §9.3), with a seed spread of 0.0–1.6 points; and across **all 9 clusters**,
   **59 of 60** tethered ligands reproduce their own pose to better than **0.20 Å** mean pairwise spread
   across 5 seeds, and **60 of 60** to better than 0.35 Å (§9.5.3; the single exception is
   `mcl1/lig_32` at 0.227 Å). *(Corrected 25 November: this item previously read "55 of 56" and "56 of
   56" — the superseded denominator, because pairing by member stem silently dropped 4 ligands.
   Recomputed from `w4_vs13_dispersion_byindex.csv`: 60 paired ligands, 0.0633 Å tethered against
   0.2660 Å blind, ratio 4.21×. The exception ligand is the same one.)*
   On an **external** 4-target set it reaches 155/160 = 96.9 % on CPU and OpenCL and 154/160 on CUDA,
   with a **0.0-point seed spread**, and all 16 misses in the whole grid are **two ligands** — fifteen of
   them one ligand sitting reproducibly at 2.19–2.25 Å on every engine and seed (§9.7). This is a
   statement about a restraint doing its job, not about beating anything, and it needs no independence
   assumption, no baseline and no p-value.
2. **The engine was broken and is now fixed, and the fix is worth more than the feature.** Blind CUDA goes
   43/72 → 55/72, `--rilc_bfgs 1` goes from `SIGABRT` to running, `racecheck` goes from hazards to 0.
   Every published number in §§4–5 moved. That is the result with the largest effect size in this
   project, and it was found by reading code, not by docking.

3. **The tethered search is more reproducible than blind — consistently in direction, but its
   *significance* is configuration-dependent (§9.5.3 with §9.5.4).** 9 clusters, **60** ligands paired across arms: mean pairwise
   in-place core RMSD **0.0633 Å tethered against 0.2660 Å blind**, **59/60 under 0.20 Å against 36/60**,
   cluster-level sign-flip **p = 0.0117** with **8 of 9 clusters** in the same direction, and p < 0.05 in
   all five exclusion variants (worst 0.0312) — **on the CUDA configuration.** On the CPU configuration
   the same 9 series give 2.50× at **p = 0.0508**, and 14 series on CPU give 4.50× at p = 0.0094
   (§9.5.4). Quote it with four qualifications: it is **reproducibility, not accuracy**; its
   **significance depends on the baseline configuration**; the ratio is a **range (0.5–19× per series,
   2.4–4.5× pooled)**, not the withdrawn 15.6×; and **4 of 14 series invert** (§13.2).

**And one statement that must be retired:** that tethering gives a statistically significant **accuracy**
improvement over blind docking on this benchmark. At the unit the data were sampled at it does not, in
either direction, in any of the comparisons measured here; §11.2 shows that holds under a structural
criterion as well as under RMSD; and **§12 shows it still holds at 14 series, where the design floor
(0.0020) no longer limits the answer** — arm C reaches 90.8 % against blind's 76.5 %, a 14.3-point gap,
at cluster-level **p = 0.1055**, with 8 of 10 informative series favouring the tether and 2 opposing. **The significant result is about reproducibility
(statement 3), and the two must not be conflated:** a method that reproduces a pose precisely reproduces
it precisely whether or not it is the right pose, and §11.6 shows the automatic pipeline doing exactly
that when its template is wrong.

---

---

## 10. Still open after W4

Short list, so nothing hides. Everything else in §9 is measured and in the ledger.

| # | open item | why it is open |
|---|---|---|
| 1 | ~~GPU search budget vs box volume~~ | ✅ **CLOSED (§9.5.2).** Re-run on an idle card under `gpulock`: `--search_depth` 15 → **2/5**, 30 → **5/5**, saturating at 60. §9.5.1's mechanism is confirmed, not hypothesised. |
| 2 | ~~W2-A2 — the `--tether_resolve_tol` sweep~~ | ✅ **CLOSED (§9.6).** 1575 rows on the fixed engine. Refusals 34.9 % → 1.0 % and saturating at tol 0.75; the recovered cells succeed at 82.4 % against an 89.3 % baseline; zero effect on cells that already resolved; the gain is exactly the 3 series §9.2 named. The recorded prediction (`refused` moves < 5 pt) **failed** — it moved 14.6 pt, because arm D's reference is itself a blind-docked pose. **All ten W2-A\* placeholders are now closed.** |
| 3 | ~~W2-A8 / W2-A9 — the B4 union grid on CUDA and OpenCL~~ | ✅ **CLOSED (§9.7).** All three engines ran: **960 runs, every one `ok`**. Tethered 96.9 / 96.2 / 96.9 %, untethered 60.6 / 61.9 / 61.9 % — a 1.3-point three-engine spread. The ⚠ box's "~60 %, not 38 %" held to half a point. §11.3 then re-scored all 960 structurally and the *gap* does not survive as a structural claim. |
| 4 | **Arm Df** (template identity frozen to VS9's selection) was not re-measured. | Deliberate. It exists for like-for-like comparison with VS10's single-seed arm D, which §9.2 has superseded; arm D measured honestly is the result that matters. Stated rather than silently dropped. |
| 5 | ~~§4.3's dispersion rests on 3 clusters~~ | ✅ **CLOSED (§9.5.3), and it produced the project's only cluster-level significant result.** All 9 clusters, **60 paired ligands** (the 3 missing are arm C's 3 refusals): tethered **0.0633 Å** vs blind **0.2660 Å**, **4.21×**, under 0.20 Å **59/60 vs 36/60**, cluster-level sign-flip **p = 0.0117** with 8 of 9 clusters agreeing — and p < 0.05 in all five exclusion variants (worst 0.0312). It is a **reproducibility** claim, not an accuracy one; `shp2` inverts at 0.5× with both arms far below threshold; the ratio is a range, 0.5–15.2×. A metric limitation found while extending it (core re-matching failing on a 26-atom scaffold) was fixed by index-based extraction, which **weakened** the result from 4.42×/p=0.0078 by removing a selection effect. |
| 6 | ~~Arm C's 3 refusals are the feature's real limit~~ | ✅ **CLOSED (§9.6.2), and it was two different things under one label.** `pfkfb3/lig_26` and `lig_29` are a **too-tight default**: they recover at `--tether_resolve_tol 0.5` with 0.38 and 0.69 Å poses, contact and polar recovery 1.000, 5/5 seeds, at zero cost to the 55 control cells. `cdk8/lig_21` is **not** a tolerance case — 5 of 11 reference atoms exceed the default, worst 0.811 Å, two with 0.188/0.065 Å margins — and the engine's ambiguity guard correctly refuses it at every tolerance ≥ 0.85 on both engines. The remaining item was never the alignment but the **diagnostic**, and §9.6.3 fixes it in all three engines: prep now names the two refusal classes separately and tells the user which flag to use. All four predictions were recorded before the data and all four held. **Nine-series follow-up (§9.6.4):** both knobs together give **60/63 and zero refusals** at no measurable cost; `--scaffold_strict` changes exactly 1 of 63 alignments; all six pre-registered predictions held. |
| 7 | ~~The structural criterion has not been applied to arm D~~ | ✅ **CLOSED (§11.6).** Arm D's 298 resolved cells at tol 0.75 were fingerprinted. Mixed: better than blind on mean recovery and the conjunction rate, **worse** on catastrophic polar loss (26 vs 19 cells; arm C is 3), and indistinguishable at the ligand level (p = 1.0000). The finding: the tether propagates its template's error rather than adding information. |
| 8 | **The 0.80 / 0.75 contact thresholds are mine.** §11.3 shows the external contact gap inverts at ≥ 1.00 and peaks at my 0.80. | Mitigated, not solved: §11.4 reports the threshold-free means and the zero-polar-loss counts, which need no threshold, and those are what §11.6 promotes to the headline. The threshold-based pass rates are reported as a curve, never as a single number. |
| 9 | **The "byte-identical to stock Vina" claim had the wrong reference, and is now a regression check instead.** | **Found and corrected 23 Nov.** `w6.stock-parite` compares the merged tree's untethered output against `$HOME/OldAuto/AutoDock-Vina` — which reports version `93cdc3d-mod`, ships `tether.cpp`/`tether.h`, and exposes **eight** tether flags (`enable_tether`, `tether_atom`, `tether_file`, `tether_ref_x/y/z`, `tether_tolerance`, `tether_weight`). It is an **earlier generation of this project**, not upstream. All four Vina copies on this machine carry `-mod`, so **no pristine upstream reference exists here.** What the test establishes is real and useful — the merge and every W3–W6 change left untethered behaviour byte-identical across 11 scenarios — but it is not upstream equivalence. To claim that, fetch a clean AutoDock Vina 1.2.5 and re-run the same 11 scenarios. **No coverage gap resulted:** of the reference's 8 tether flags only `tether_atom` (CPU-only) and `tether_file` (all three) exist in this tree, and both were already in the parity list. The gate was hardened anyway — its default reference is now `AutoDock-Vina-v0` (same build, exposes no tether flags) plus an explicit `ALWAYS_PROJECT` list, so it no longer depends on the reference being pristine. |
| 10 | **The GPU became unavailable mid-session (23 Nov) and the remaining measurements moved to CPU.** | `nvidia-smi` cannot reach the driver, `/dev/dxg` and `libcuda.so` are absent, and the CUDA engine exits with `cudaErrorNoDevice`. The kernel changed from 7.0.0-43 to 7.0.0-44 between turns, so the machine rebooted into a kernel the NVIDIA module is not built for — a system-level matter, not a project one. **The arm C knob measurements (§9.6.4) therefore run on CPU**, which is legitimate here for two reasons stated rather than assumed: arm C's per-ligand verdict is **identical on all three engines** (§9.3.1, 0 divergent ligands of 63), and the resolution decision the knobs affect is taken **before the search** and is deterministic. A CPU control at the shipped defaults already exists (`forum/data/wave4/vs11/engine_armC_cpu.csv`, 315 cells, `--exhaustiveness 16 --cpu 6`), so the comparison is like-for-like rather than cross-engine. Anything that genuinely needs a GPU — arm Df, a three-engine repeat of the knob result — waits for the driver. |

| 11 | **⚠ K3 WITHDRAWN — see row 25.** The last leg of K3 recorded below (`hif2a` tolerates k <= 0.5, `shp2` needs k >= 5, so the maximising sets are disjoint) was measured before the symmetry gate of row 20. Re-run with corrected anchors, `hif2a` is 7/7 at every k and the six series' maximising sets intersect in {5, 10, 20}. **The regime finding's mechanism is only half tested, and one of its two adverse series was an artifact.** | **Half closed (§13.4).** The `--tether_k` sweep (840 cells, 6 series, k ∈ {1,5,10,20}) **refuted** two of its four pre-registered predictions: weakening the restraint twenty-fold removes none of the +5 ligand benefit in `cdk2`/`cdk8` (K2), and seed spread is non-monotone in k in 6 of 6 series (K4), which falsifies the premise that the restraint mainly suppresses motion. The failure of K2 is explained but not yet decided: k=1 is not a weak restraint (4k kcal/mol at 2 Å of excess, so 4 kcal/mol — about half a binding energy), so either the benefit saturates below k=1 or it does not come from the restraint at all. The deciding run (`--tether_k 0`, which the engine treats as a no-op at `src/lib/tether.cpp:9` while keeping the alignment and the resolution) is pinned as K5–K8 and is running. Separately, §13.4.2 shows `pfkfb3`'s −2 was **two alignment refusals, not two bad dockings**, so the adverse regime is **one series out of fourteen** and the §13.1/§13.2 group label has been corrected. **Now closed (§13.5, §13.6):** at `--tether_k 0` arm C is indistinguishable from blind on all six series (27 vs 28), so explanation (B) is refuted and the effect **is** the restraint's; the benefit saturates by k=0.25, which is 20× below the shipped default, while the harm only begins at k=1. 1 680 cells, all `ok`; K5, K6, K7, K8, K9a–K9c all held, K2's k=1 claim and K4 stay refuted, and K3 — undecidable on the first sweep — holds, though **the "four different optima" wording published with it has been withdrawn**: it came from `max()` returning a plateau's left edge, and the test as written could not have failed. K3 now rests on the maximising **sets** being disjoint (`hif2a` tolerates k ≤ 0.5, `shp2` needs k ≥ 5), checked in both directions — see §13.6. The default was **not** changed in the tree: six series, one arm, one engine. |
| 12 | ✅ **CLOSED (25 November) — the statistics half was handed over, and it refuted this document's §13 headline.** | `forum/audit-w5/01-GEMINI-istatistik-denetimi.md` (A–F) went to **Gemini 4 Neon, xhigh**; report in `forum/audit-w5/out/gemini/BULGULAR.md`. **Six findings were confirmed by independent recomputation from the primary CSVs** (`forum/bin/denetim_w7d.py`, ledger `w7d.*`, 8 claims, all PASS): §13's ρ = −0.886 and ρ = +0.974 are coupling artifacts (retraction box at the head of §13); K3's "four optima" was a `max()` tie artifact in a test that could not fail; K9b was not pre-registered; `armC_tol_table.py` still had two guard holes and KAPANIS item 17's "≥5 seeds" claim was false for it; §9.6's recovery comparison used the wrong control set; and the §9.8 summary still carried the superseded 56-ligand denominators. All six are corrected in place with the correction marked. Full write-up: `forum/KAPANIS-W6-EK.md` item 22. Integrity control: a 15 663-file checksum manifest taken before the handover compared clean afterwards (`forum/audit-w5/.onceki-durum/karsilastir.sh`). |
| 12c | ✅ **CLOSED (25 November) — and the real mechanism was worse than the symptom.** The symptom was that the ledger did not pin its own analysis scripts: of **176** active `PASS` claims pinned to data files *and* calling a Python script, only **37** pinned the script, so editing the analysis code did not make the claim STALE. `bin/claim` now auto-appends every `bin/*.py` named in the command, guarded both ways by `forum/fixtures/w7_betik_otopin_check.sh` (clean PASS → script edited STALE naming the file → reverted PASS), ledger `w7d.betik-otopin`. **The deeper defect, found by the 25 November code audit:** `bin/treehash` hashes only `*.cpp *.h *.cu *.cuh *.cl *.py *.sh *.md` — **no data format at all** — so a claim "pinned" to a data directory was pinned to nothing it reads. Measured: 60 active `PASS` claims read measurement data with `files=null`; **29** of them were pinned to `data/wave4/vs11`, where the hash covers **1 of 627 files** (a `README.md`) and none of the 18 CSVs they read; 3 more were pinned to `data/wave4` (2 code files covered, 502 data files ignored). Those 18 CSVs could have been rewritten byte for byte and the claims would never have gone STALE. The trap was documented in `bin/datahash`'s own header since 22 November; what was missing was enforcement. **Fixed and retro-fitted:** `bin/claim` now refuses a claim that reads measurement data without pinning any of it, auto-pins data files *and* data directories named in the command (`bin/datahash` already accepted directories), resolves paths through a leading `cd`, and scans the interior of every `bin/*.py` it calls, because a script that hardcodes its inputs leaves no trace in the command text. All **91** affected claims were re-registered with real data pins and re-verified — 91/91 PASS. `bin/pin_denetle.py` now reports `veri_okuyup_pinsiz=0`, `vakum_pin=0`, `betik_ici_gizli_veri=0` (`w7e.pin-denetimi-sifir`, `w7e.pin-betik-ici-sifir`). The pattern that decides "does this command read data" lives in **one** file, `bin/_veri_desen.sh`, read by both the gate and the auditor — because the first version kept two copies, the gate gained `pdbqt|mol2|sdf` and the auditor did not, and the auditor then reported `pinsiz=0` while 12 unpinned claims sat in front of it. |
| 12b | ✅ **CLOSED (25 November) — the code/criterion half came back, and it found a defect in shipped C++.** | `02-CODEX-...md` (A–G) went to **Gemini 4 Carbon, high**. Every finding was recomputed from primary sources with my own scripts before being accepted (ledger `w7e.*`, 17 claims, all PASS). Two are in shipped C++ and are recorded as rows 13 and 14 below. The rest were analysis tooling, all fixed and locked by fixtures: the vacuity scanner had four blind spots and could not see `ksweep_table.py` at all (`w7_vakum_tara_check.sh`, 9 scenarios); the visual-vs-CSV guard never looked at the picture and returned `EVET` under five separate sabotages (`w7_gorsel_nobetci_check.sh`, 6 scenarios); the resolve cross-check returned `exit 0` on mismatch and never compared the margin (`w5_resolve_crosscheck.sh`); the prep-diagnostic fixture returned PASS under a segfault (`w5_prep_diagnostic_check.sh`); and K3's test never looked at the regime labels although its claim is about regimes (`w7e.k3-rejim-duyarli`). **The one finding I had not verified is now verified and it stands:** 94.74 % (54/57) of the external set's zero-polar-recovery blind cells come from `cdk2` alone, and those 54 cells are five unique ligands × 3 engines × 5 seeds; on H-bonds it is 95.65 % (66/69); the other three targets together give 3/360 = 0.83 % (`bin/g7d_yogunlasma.py`, `w7e.g7d-cdk2-yogunlasma`). Any sentence of the form "X % of blind cells lose all polar contact" in §11 is therefore a statement about `cdk2`, not about the method. Full write-up: `forum/KAPANIS-W6-EK.md` item 24. Integrity control: the 15 663-file manifest compared clean again. |
| 13 | **A shipped C++ defect: the prep diagnostic and the docking engine were looking at different atoms.** | Found by the 25 November code audit (§A2), confirmed independently here. `prepare_tether.cpp:391` skipped **every** hydrogen when predicting how the engine would resolve a reference atom; `vina.cpp:867-908` loops over `0 .. num_movable_atoms` with **no element filter**, and PDBQT is a united-atom format — apolar H is merged into its heavy atom, but the H-bond donor **polar hydrogen (AutoDock type `HD`) stays in the file as a movable atom**. `forum/bin/resolve_margin.py:44` skipped `HD` and `H` too, so the C++ and the Python cross-validated each other while both disagreed with the engine. **Live proof, constructed and run here:** displace `cdk8/lig_15`'s 4th reference atom 0.28 Å from its N along the N–H bond and the heavy-atom-only computation reports a 1.210 Å margin and calls it clean, while CPU `vina` refuses with `is ambiguous: nearest movable atom is 0.280 A away, second-nearest 0.729 A`. The fixed Python now reports `MIN-PAY 0.449`, matching the engine's 0.729 − 0.280 exactly. **Severity, measured rather than asserted:** across **1246** real staged cells and **18 326** reference atoms the two atom sets never produce a different verdict — 0/1246 at every resolve tolerance from 0.3 to 1.5 Å (`bin/hd_korpayi.py`, `w7e.hd-kor-gercek-veri`, `w7e.hd-kor-merdiven`) — because the trigger window is `d1 > (bond − ambiguity)/2 ≈ 0.26 Å` and the shipped default cuts off at 0.30 Å. But `HD` does narrow the margin for **934 of 18 326** reference atoms (5.1 %), by up to 0.402 Å, and the narrowest escape in the shipped data is a 0.395 Å cushion. So **no published number changes**, and the auditor's "headline-level, proven live" framing overstates it: the mechanism is real and the trigger was synthesised, not observed. The fix is still required, because a diagnostic whose job is to predict the engine is wrong when it looks at a different atom set, whether or not it has been caught yet. **Fixed:** the candidate set now mirrors PDBQT — polar H (bonded to N/O/S/P) in, apolar H out, Tripos pseudo-atoms (`Du`, `LP`, empty type) out, deuterium treated as hydrogen. The polar-H rule was validated against Meeko's real output on **63/63** ligands (mol2 polar-H count == PDBQT `HD` count, zero disagreement), and the shipped cross-check now compares the margin as well as `worst_d1`: largest margin difference between the independent C++ and Python paths **0.0000 Å** (`w7e.caprazlama-pay`). On real data this surfaces the mechanism without changing a verdict: `pfkfb3/lig_29`'s smallest separation moves 1.010 → 0.871 Å (`N vs H`), `lig_26` 0.887 → 0.823 Å. Guarded by `forum/fixtures/w7_hd_pay_check.sh`, which fails on the pre-fix binary and whose apolar-hydrogen control must stay silent — the fix is "mirror PDBQT", not "include every hydrogen". |
| 14 | **A second shipped C++ defect: a sentinel collision silenced the strongest possible ambiguity warning.** | Found by the same audit (§A3). `prepare_tether.cpp` returned `min_margin = 0` for two different states — (a) only one candidate atom exists, so `d2` was never assigned and there is **no** ambiguity, and (b) `d1 == d2`, two atoms exactly equidistant from the reference, which is the **highest possible** ambiguity. The verdict line then read `bool ambig = (r.min_margin > 0 && r.min_margin < DEF_AMBIG)`, so that strict `> 0` guard suppressed case (b) entirely. Reproduced here: duplicate a scaffold heavy atom at identical coordinates in `cdk8/lig_15` and the pre-fix binary prints **no warning at all** and finishes with `[ok] lig_15`. **Fixed:** "d2 was assigned" is now carried in its own flag, so the verdict is `r.margin_valid && r.min_margin < DEF_AMBIG`; the warning also names the two atoms (`smallest separation 0.000 A (N vs CX)`) so the prediction is auditable. A third case was added while fixing it: when the resolved atom is itself a polar hydrogen the engine does **not** refuse — it silently tethers the restraint to the hydrogen — so that now prints its own `RESOLVES ONTO A POLAR HYDROGEN` warning. All four scenarios (clean / polar-H / apolar-H / coincident) are locked in `forum/fixtures/w7_hd_pay_check.sh`; the fixture passes on the fixed binary and fails on the pre-fix one. |
| 15 | **✅ CLOSED (28 November) — the driver is back, both GPU binaries are rebuilt, and the docking path is now verified on all three engines: see row 34.** **The GPU binaries no longer match their own source, and cannot be rebuilt here.** | The rows 13 and 14 fix was applied to all three copies of `prepare_tether.cpp` in `final/` (3/3 byte-identical, `w7e.prep-uc-kopya-ayni`) and all three compile, but only the CPU binary was rebuilt — the GPU driver has been absent since 23 November, so the CUDA and OpenCL binaries still date from 23 November and still carry the pre-fix code. This was **invisible** to `forum/fixtures/w6_prep_diag_three_engines.sh`, whose signature collected only the verdict labels and the median/RMSD, none of which the fix changes; it printed `UC-MOTOR-TESHIS AYNI`. The signature now includes the diagnostic wording and each binary's age against its own source, so the drift is reported by name: CPU says `nearest movable ligand atom`, both GPU binaries still say `nearest heavy ligand atom`, and the fixture exits 1. It will keep exiting 1 until the driver returns and the GPU binaries are rebuilt. Source parity is 3/3; **binary parity is 1/3**, and saying so is the point. |
| 16 | ✅ **CLOSED — the verifier itself violated the project's own ERROR ≠ FAIL rule.** Found while re-verifying after the 25 November document edits, not by either auditor. Seven GPU claims came back **FAIL** with output `no CUDA-capable device is detected` and `Err-1001:CL_PLATFORM_NOT_FOUND_KHR`. That is "I could not check", not "the claim is wrong" — exactly the distinction criterion C-1 exists to enforce — but `bin/verify`'s infrastructure pattern listed only `No such file or directory\|command not found\|Permission denied\|cannot access\|cannot open\|not found`. Device and platform absence were not in it, so the harness recorded seven true-but-uncheckable claims as refuted. The pattern now covers device/driver/platform absence and all seven report **ERROR**. One of them (`racecheck-0`) still came back FAIL after the fix because its command ended `2>&1 \| grep RACECHECK`, which filters the device error away and leaves empty output that matches nothing; it was re-registered to print the tail when the grep finds nothing. Ledger `w7h.aygit-yoklugu-error`. |
| 17 | ✅ **CLOSED — the CRLF guard did not scan the harness or the data tables.** The original defect was a CRLF CSV silently dropping 640 of 960 rows in an `awk` filter. The guard scanned `.csv` but not `.jsonl`, `.json` or `.tsv` — so `LEDGER.jsonl` and `case_map.tsv` carried the same risk unscanned — and it skipped extensionless files entirely, which means `bin/verify`, `bin/claim`, `bin/rebase`, `bin/datahash` and `bin/treehash` were never checked. Coverage went from 8 160 to 8 198 files. It immediately found three dirty files, all of them the external auditor's **deliberately CRLF-corrupted evidence inputs** under `audit-w5/out/codex/sandbox_*/` (literally `line1\r\n line2\r\n`, written to show the overlay guard passing vacuously); fixing those would destroy the evidence, so they are allow-listed with the reason stated. Two-direction tested: a CR planted in a `.tsv`, a `.jsonl` and an extensionless script is caught in all three, and the tree is clean again once removed. Ledger `w7h.crlf-kapsam`. |
| 19 | ✅ **CLOSED — the remaining six audit findings, two of them in shipped C++ and two with a measured impact of exactly zero.** **(§A4)** The prep diagnostic hard-coded 0.3/0.5 while the same CLI accepted `--tether_resolve_tol`, so a user who had already passed `--tether_resolve_tol 0.50` was still told *"will not resolve at the default 0.3 — pass 0.50"*. The thresholds now come from the options, all three front ends pass them, and the header names the value in use. Measured: on `pfkfb3/c0` the warning count is now 2 at 0.30, **1** at 0.40, **0** at 0.50; it used to be 2 at all three. **(§A5)** `0.05 * ceil(w/0.05) + 0.05` jumped a step at the IEEE-754 boundary — `w = 0.1 + 0.2` suggested **0.40** instead of 0.35 — fixed with an epsilon before the division; 9 of 11 probe values unchanged, so the fix is surgical. **(§F3)** `armC_knobs.sh`'s `flock` guarded only the prep step: the header write, four `>> "$CSV"` appends and the `awk > "$CSV.tmp" && mv` rewrite were unlocked, and `$CSV.tmp` was a **shared** path. All CSV mutations are now under one lock with a per-process temp file. Proven rather than asserted — `forum/fixtures/w7_csv_yaris_check.sh` extracts the script's own helpers and races them: expected 60 rows, locked **60**, unlocked **0** (the rewrite erased every append). **(§E1)** `--tether_k 0` is a no-op for energy and forces but **not** for pose ranking (`has_tethers()` stays true, so `--tether_rank deviation` reorders), and the Kabsch pre-alignment means the same RNG draw gives the two arms different global orientations — so a single-cell k=0-vs-blind comparison is not a fixed-start A/B. Both are written into §13.5; neither changes its totals. **(§B1, §B5)** Real but never triggered here, and measured rather than waved away: across 31 receptors the only atom types are `C HD OA N A NA S SA`, so no type is mismapped; adding receptor `S` to the polar set changes **0 of 960** cells; and 6 278 residue keys produce **0** collisions. The formats were deliberately **not** changed — a separator would rewrite every published residue string for no measured gain — but `read_receptor` now **raises** if two different residues ever collide on one key, two-direction tested with a synthetic `A:MG12`. **(§B4)** The numerator-excludes-NA / denominator-includes-NA mismatch I had fixed by hand in §11.8 was still live in `fp_threshold_curve.py` and `hbond_table.py`; both now report their own eligible denominator, so the tool prints `32/470` and `82/485` directly instead of the document carrying a hand correction. Ledger `w7i.*`. A by-product: the published `b4_fp.csv` was recomputed from the raw poses and matches on **960/960 rows, 0 differences** — independent provenance for the fingerprint table after item 23.3. |
| 18 | **`bin/treehash` does not hash the harness that decides PASS/FAIL.** Deliberately left open. The hash covers `*.cpp *.h *.cu *.cuh *.cl *.py *.sh *.md`; the extensionless tools `bin/verify`, `bin/claim`, `bin/rebase`, `bin/datahash`, `bin/treehash` match none of those patterns, so editing the file that decides a claim's status does not make any claim STALE. Closing it the obvious way — adding them to the hash basis — would invalidate all 454 active claims on every harness change, which is churn rather than evidence. The honest statement is that the harness is version-controlled by this document and by the ledger's append-only chain, not by the hash; a proper fix would pin the harness separately from the data, and that is a design decision rather than a patch. **A second sharp edge in the same tool, found 25 November while auditing the sweep:** `bin/treehash` hashes the `sha256sum` lines, which contain the *paths as spelled*, so the same directory named two ways — `.` versus its absolute path — produces two **different** hashes. This is harmless in operation, because `bin/verify` recomputes with the `dir` string the claim itself stored, so every claim is self-consistent. It is a trap for anything that compares across claims: an audit script of mine reported 23 claims as having no fresh successor, and 18 of those were an artifact of it resolving `dir: "."` to the absolute path. The residual after using each claim's stored spelling verbatim is **5**, and all five are superseded claims whose replacements carry a different suffix (the 56-ligand dispersion denominator, the withdrawn "four optima" wording, the pre-correction one-sided p, and the weaker seed gate). Normalising the spelling would change every hash and stale all 728 records at once, so it is recorded here rather than patched. |
| 20 | ✅ **CLOSED (26 November) — a symmetric scaffold made the alignment choice arbitrary, and it decided this document's §13 headline.** `hif2a`'s `cluster_0_rigidcore.mol2` is six carbons of a bare aromatic ring (planarity 0.0059), which the matcher maps onto each analog **24** ways; all 24 superpose to within 1e-4 Å, and `pt_align_one`'s `if (r < best)` therefore picked on bond-length noise. Measured from the primary files with my own mol2 reader, subgraph matcher and Kabsch (`forum/bin/w6_simetri_dogrula.py`): `lig_156` published alignment **9.8449 Å** from its crystal pose vs **0.2181 Å** for an alternative whose scaffold RMSD is worse by **0.00008 Å**; `lig_167` **10.0465 Å** vs 0.1115 Å at 0.00112 Å; the other five analogs 0.10–0.21 Å. The anchors were 2.78–2.85 Å from those atoms' crystal positions, so the restraint pushed the ligand **away** from the answer — visible in the shipped logs as `nviol 6` and penalty 47–72 kcal/mol. **Fix:** when the candidates' scaffold RMSDs lie within `PT_SYM_EPS` = 0.1 Å the choice is broken on **substituent context** — the analog's non-core heavy atoms must fit the *reference* ligand's heavy atoms (a symmetric chamfer distance). The analog's own crystal pose is never consulted; at prep time it is unknown, and using it would be copying the answer. Single and batch mode now call **one** shared `pt_pick_scaffold_match`, because duplicated logic is this project's most repeated defect class, and the gate reports itself with a `[sym]` line instead of printing `[ok]` over an arbitrary pick. **Safety measured before shipping it:** across 14 series / 94 analogs the rule changes exactly those two choices and leaves 92 untouched, breaking none (`forum/bin/w6_simetri_kural.py`); the discrimination is not marginal (context score 5.01 → 0.77 and 4.72 → 0.63). **Two-direction fixture** `forum/fixtures/w6_simetri_prep_check.sh`: of 98 alignments regenerated with the new binary, **96 are byte-identical to the published prep output** and the two that differ are the expected ones. **Empirical recheck** (`benchmark/w6_sym_recheck.sh` → `forum/data/wave6/w6_sym_recheck.csv`): the control arm reproduces the published cells exactly (3.30198/−2.411, 4.26445/−4.408, …), and the fixed alignment gives 0.374–0.481 Å with 0 violations on 10/10 cells in both configurations. Consequences: §13.4.2's "one series genuinely loses" → **zero**; §13.6's K3 loses its basis; §12 → 91/98; §13.4.3 → 94/98 at p = 0.0078 = the floor. Found by **Gemini 4 Neon** (W6, finding B1). |
| 21 | **⚠ PRESCRIPTION WITHDRAWN — see row 24; but the fact has a prospective consequence after all — see row 28.** The finding below stands; its prescription ("re-derive all 14 cores, which would invalidate the whole measured tree") was never measured, has since been measured on all 98 analogs with the engine's own anchor lists, and is wrong: the restraint needs the anchor coordinates to transfer to the analog's bound pose, not a rigid core, and re-deriving the cores would have prevented zero failures in this study. Read row 21 and row 24 together. **CONCEDED (26 November) — 9 of the 14 shipped "rigid cores" are not rigid.** `cluster.cpp` defines `core_is_rigid` over **bonds** (a single, non-aromatic, non-ring bond with both ends non-terminal makes a core flexible — biphenyl's central bond is the stated example), but `rigid_subcore` 30 lines below deletes only sp3 **atoms** and never cuts a rotatable bond. Verified with my own bridge-test implementation of the same definition (`forum/bin/w6_rijit_cekirdek.py`): `cdk8` 1 rotatable bond, `pde2` 1, `pfkfb3` 3, `shp2` 1, `syk` 3, `tnks2` 1, `cdk2` 2, `ptp1b` 1, `tyk2` 3 — only `eg5`, `mcl1`, `p38`, `hif2a`, `thrombin` are genuinely rigid, and `fell_back` never fired on any of the 29 clusters because the function had nothing to fall back from. No published number is withdrawn by this: every arm C/D measurement used these files as they are, and the measurement is of what was actually done. What is withdrawn is the **word**: a 16–26 atom scaffold carrying free biaryl, diaryl-amine and amide torsions is not a rigid sub-core, and §9.2's unexplained arm-D result (`pde2` and `tnks2` at 0/7 resolution on the default tolerance) now has a candidate mechanism rather than none. Fixing it means cutting rotatable bonds and re-deriving all 14 cores, which changes the data set and would invalidate the whole measured tree — out of scope for this round and recorded as the first thing a successor should do. *(My own first script disagreed with the auditor on `tyk2` until I took `order_from_bond_type`'s table from the engine verbatim; the amide bond counts as order 1. Two implementations of one definition over different sets — the same failure class as row 13, this time mine.)* Found by **Gemini 4 Carbon** (W6, finding C5.1). |
| 22 | **CONCEDED (26 November) — the data set is defined by an arbitrary file ordering, and the series count is not stable under it.** `stage_plb.sh` builds `db.mol2` with `cat */mol2/*.mol2` (shell glob order, no `LC_ALL=C`), takes `head -8` of Cluster 0, and uses `cores[mem[0]]` — the **first** member's scaffold — as the cluster's core. Nothing in that chain is a sampling rule. Verified by re-running the shipped binary on block-reordered copies of the real `db.mol2` files (`forum/bin/w6_girdi_sirasi.sh`, 5 shuffles + reversal): the cluster **partition itself** changes in **4/14** series (`mcl1` [25]→[20,4,1], `pde2` [13,8]→[21], `tnks2` [27]→[26,1], `ptp1b` [11,5,4,1,1]→[7,5,4,4,1,1]), and in **3 of 5 shuffles `ptp1b`'s Cluster 0 falls from 11 members to 7** — below the ≥8 rule this document used to exclude `cmet`, which would drop the study to **13 series**. Recomputed with my own script after reproducing the published rows (`forum/bin/w6_manset_yeniden.py`): without `ptp1b`, §13.4.3 becomes **86/91, p = 0.0625 — nominal significance gone**; with the row-20 fix as well, **88/91, p = 0.0156 at a floor of 0.0156**. Separately, `--sim 0.7` is the threshold that defines a "congeneric series" here and the word `--sim` appears **0 times** in this document's 2 933 lines; at `--sim 1.0` the largest cluster is 6 (`cdk8`), 5 (`ptp1b`) and 6 (`tyk2`), so three more series would fail the ≥8 rule and the study would be **11 series**. The published numbers stand as measurements of the shipped ordering; what is conceded is that the ordering is a free parameter nobody registered, pushing the headline p between 0.0156 and 0.0625. Found by **Gemini 4 Carbon** (W6, findings C1.1, C3.1, C3.3). |
| 23 | **RECORDED, impact measured at exactly zero (26 November).** The remaining W6 findings are real in the code and fire on no cell of this study, so they are written down rather than fixed: SMARTS charge predicates `[N+]`/`[O-]` are documented, parsed and **always** match zero atoms (`p.charge` is hard-coded to 0 and never filled) while 29.9 % of the project's 418 mol2 files carry `N.4`/`O.co2` — but no benchmark script ever passes `--scaffold_smarts`; `[Os]` parses as aromatic sulfur, `[#4294967302]` overflows a 32-bit int into carbon, and `C11`, `CC-`, `C=1CC-1` are accepted silently; `find_subgraph_matches` returns an **empty vector** when it hits `node_cap`, which the caller reads as "no scaffold" (ERROR ≠ FAIL inside the matcher), and `result_cap` truncates 40 320 matches to 4 096 with no flag; `read_multi_mol2` throws `length_error` on a large atom id and takes the whole batch down, merges two molecules on a corrupt header, and accepts a truncated file; `point_set_rmsd({}, {})` returns **0** rather than throwing (vacuity, and a sentinel collision with a perfect fit); `--prepare_batch` drops unparsable blocks from both the numerator and the denominator and still returns `exit 0`; `cluster.cpp`'s `shared_core_fraction` measures a BFS **prefix** from atom 0 rather than a connected MCS, is asymmetric in 455 real pairs (151 of them crossing the 0.7 threshold) and leaves 414 pairs with a true MCS of 0.80–0.96 in separate clusters; single-linkage chaining puts 289 pairs with a true MCS **below** 0.7 in the same series; and `--core_dir` swallows a write failure as a `WARNING`, prints "wrote", and exits 0. Full reports: `forum/audit-w6/out/neon/BULGULAR.md` (B2–B8) and `out/carbon/BULGULAR.md` (C2, C4, C-EK); verification record and what each one would take: `forum/audit-w6/SONUC.md`. |
| 24 | **⚠ ITS CENTRAL MEASUREMENT IS WITHDRAWN AS EVIDENCE ABOUT CHEMISTRY — see row 28.** **CORRECTION TO ROW 21 (26 November, later the same day) — row 21's finding stands, its prescription is withdrawn.** Row 21 said fixing the 9 non-rigid cores "means re-deriving all 14 cores, which would invalidate the whole measured tree" and named it "the first thing a successor should do." That prescription was never measured. It has now been measured and it is wrong. **The restraint's validity does not require a rigid core; it requires that the reference's anchor coordinates transfer to the analog's bound pose** (binding-mode conservation) — rigidity is neither necessary nor sufficient for that, and this study's own data proves both halves. Measured with the engine's **own** anchor lists (`engC_ref_cpu/*_ref.txt`, no subgraph matching of mine: each anchor's atom is the one it sits on in the published alignment, then that same atom's distance to the anchor in the **crystal** pose), over all **98** analogs, flat bottom `tether_tol = 0.5`, `tether_k = 5.0` — `forum/bin/w9_capa_kristal.py`: `d_max > tol` in **3/98**; restraint penalty written onto the true crystal pose `> 1 kcal/mol` in **2/98**, and those two are `hif2a/lig_156` (d=2.85 A, E=160.8) and `hif2a/lig_167` (d=2.90 A, E=160.1) — the ring-flip of row 20, **already fixed**, in a core that is perfectly *rigid* (`core_is_rigid` approves it; its fitted internal residual is 0.017 A). Split by row 21's own classification: **flexible cores, 63 analogs -> 1 violation** (`pfkfb3/lig_26`, d=0.600 A, E=0.05 kcal/mol); **rigid cores, 35 analogs -> 2 violations**. Re-deriving the cores would not have prevented a single failure in this study. **What is real, and is the actual finding — stated at the width the data supports:** the flexibility effect is confined to **one series**. Tolerance sweep on the same anchors gives flexible-core violations `1/63 -> 3/63 -> 6/63 -> 8/63` at `tol = 0.5 / 0.4 / 0.3 / 0.2`, but decomposing it: **`pfkfb3` alone is `1/7 -> 3/7 -> 6/7 -> 6/7`, and the other 8 flexible targets are `0/56` at every tolerance down to 0.3** (and only `2/56` at 0.3's limit, `tol = 0.2`, from one `pde2` and one `cdk2` analog). So this is not a general effect that `tether_tol = 0.5` hides; it is **one target, `pfkfb3`, sitting just inside the flat bottom** — n = 1 at the level at which observations are independent, and therefore an observation, not a rate. `pfkfb3` is also the largest core (26 atoms, 3 rotatable bonds) and the series whose d_max median (0.389 A) is triple every other, so it is the right place to look next; it is not evidence about the other eight. Rigid-core violations, by contrast, stay at **2/35 at every tolerance from 0.6 down to 0.3**, because a 2.9 A flip is tolerance-insensitive. `tether_tol = 0.5` is still undeclared as load-bearing for `pfkfb3`, which is the same failure class as row 22's glob order — but for one series, not for the study. *(My first draft of this row said "the default tolerance masks the effect" over all 63 flexible-core analogs; **Gemini 4 Neon** decomposed the sweep by target and showed the entire sensitivity is `pfkfb3`. Corrected before the row was published.)* **Row 21's speculated mechanism is also refuted:** it offered core flexibility as "a candidate mechanism rather than none" for §9.2's arm-D result on `pde2` and `tnks2`; their anchors transfer at d_max 0.244 A and 0.138 A with **zero** violations down to `tol = 0.3`, so that mechanism is excluded, and §9.2 again has none. **Two errors of my own, both caught by Gemini 4 Neon:** (a) my first measurement forced the whole 26-atom core onto every ligand and produced a phantom 1.473 A / 14.73 kcal/mol violation for `cdk8/lig_21`; the engine never does this — it anchors a **per-ligand partial match of 22-26 atoms**, and `lig_21`'s real d_max is 0.154 A at zero penalty, so the shipped "rigid core" is a template and not the anchor set, which is itself undocumented; (b) I folded torsion differences into [0,90] and so reported a 158 degree ring flip as "22 degrees". **Statistical honesty:** 1 violation in 63 flexible-core analogs is a Clopper-Pearson 95% CI of [0.04%, 9.1%], and 7 analogs sharing one pocket are not independent — at the target level 1 of 9 flexible targets gives [0.3%, 48.2%]. This study cannot reject a true violation rate of 5%. The defensible claim is **"no effect measured at the shipped tolerance"**, never "no effect". Restricting to Cluster 0 members is not selection bias: `shared_core_fraction` uses only `query_graph_from_mol2` + `max_partial_match` and `cluster.cpp` touches `coord` only when printing, so the clustering never saw a crystal pose. **And `pfkfb3`'s elevated d_max costs nothing either:** its 7 analogs sit at d_max 0.37-0.60 A but their tethered-vs-untethered score gap is 0.01-0.11 kcal/mol, so the deviation is geometric and not energetic. **What replaces row 21's withdrawn prescription.** Row 21 asked for the cores to be re-derived; what the study actually lacks is a check that is computable **prospectively**, i.e. without the analog's bound pose, which no d_max test can be (that was my second wrong prescription and **Gemini 4 Neon** pointed it out: at prep time the crystal pose does not exist). The check that is both prospective and effective is the **tethered-vs-untethered score gap**, and the `knob` sweep already contains the untethered arm (`k = 0`), so it needed no new docking: `forum/bin/w9_fark_detektor.py`. The `k = 0` arm existed for only 6 of the 14 series, so the 8 missing ones were run (`forum/bin/w9_eksik_kollar.sh`, 13 arms, 35 logs each) and the detector now covers **all 98 analogs**. **The threshold was pre-registered before that data existed** (`forum/data/wave9/ONKAYIT.md`): the rule `\|mean(k=5) - mean(k=0)\|` over 5 seeds at **1.5 kcal/mol**, the held-out set the 56 analogs of the 8 new series, the ground truth (d_max) already measured and ledger-PASSed beforehand so it could not be contaminated, and the registered prediction **0 of 56 exceed the threshold** — with an explicit refusal, written in advance, to raise the threshold if it failed. **It did not fail: 0 of 56.** Over all 98 analogs the rule flags exactly **2**, and both are real — `hif2a/lig_167` (\|gap\| 6.898, d_max 2.905 A) and `hif2a/lig_156` (\|gap\| 4.703, d_max 2.845 A) — for **2/2 of the energetically significant violations and 0 false alarms in 95 clean analogs**. It does not flag `pfkfb3/lig_26`, whose restraint penalty is 0.05 kcal/mol, so there is nothing there to detect. **The held-out set did tighten the margin, and the threshold is reported as an interval for that reason:** the largest clean \|gap\| was 1.287 on the discovery 42 and is **1.314** (`thrombin/lig_1d`) on all 98, leaving only 0.186 kcal/mol below 1.5 — inside Vina's own 0.1-0.3 kcal/mol score reproducibility. So quoting "1.5" claims more precision than the data holds; what the data supports is that **every threshold in (1.314, 4.703] gives 2/2 and 0/95**. **Sensitivity remains untested:** the held-out 56 contained no ground-truth violations, so this round tested specificity only, and both true positives come from one series and one mechanism (ring flip) — whether the detector catches a violation arising from rigid-body shift or induced fit is unknown. A `--cpu` audit was necessary first: Vina's `--cpu` repartitions the search, so the same seed under a different thread count gives a different result, and `armC_knobs.sh` defaults to `NCPU=6` while every published arm used `CPU: 8`; the first run produced `k0 = 6` against `k5 = 8` on `ptp1b/thrombin/tyk2` and was discarded and redone at 8. The 6 originally validated series were 8/8 in both arms, so the 42-analog result was never affected — but that was checked, not assumed. That is a zero-cost prospective detector for the exact defect this project has been chasing since row 20, and the signal was sitting unread in the shipped `knob_*_k0` arm the whole time. Proposed by **Gemini 4 Neon** (W9/U2), which expected it might fail if the flips were caused by induced fit rather than steric clash; the 42-analog measurement says steric clash, so it fires. Extending it to the remaining 8 series needed their `k = 0` arm, which is why those 13 arms were run above; all 14 series now have both arms, 35 logs each, all at `--cpu 8`. Methodology corrections and the chemistry (of the 16 bonds only `tyk2`'s `C.2-N.am` amide is genuinely rigid at 15-22 kcal/mol; `C.ar-C.ar` biaryl is softer than ethane's C-C) from **Gemini 4 Neon** (W9). |
| 25 | **CORRECTION TO §13.6 AND ROW 11 (26 November, evening) — K3 is withdrawn: `hif2a`'s dose-response to `--tether_k` was two wrong anchors, not physics.** §13.6 published "there is no single best `--tether_k`" and row 11 recorded that, after the "four different optima" wording was withdrawn, K3 rested on the maximising **sets** being disjoint (`hif2a` tolerates k <= 0.5, `shp2` needs k >= 5). The `hif2a` half of that was docked on 25 November 04:16-05:00; the symmetry gate went into `prepare_tether.cpp` at 23:47 the same day (row 20) and it changes exactly **two** alignments in this entire study, both `hif2a` (`lig_156`, `lig_167`, anchors ~2.8 A from their own atoms). Those two ligands sit in all eight k arms of the published sweep, and a wrong anchor's penalty grows with k. Re-run with the corrected prep — 8 arms x 7 analogs x 5 seeds = **280 runs, every one at `--cpu 8`**, inputs copied to `forum/data/wave10` so the published sweep was neither deleted nor its stale prep silently reused (`armC_knobs.sh` keeps prep and output dirs **in the series directory** and `rm -rf`s them; driver `forum/bin/w10_hif2a_ksweep.sh`, analysis `forum/bin/w10_ksweep_karsilastir.py`): **`hif2a` is 7/7 at every k from 0 to 20.** The published curve 7/7 -> 6/7 -> 5/7 was entirely those two ligands (`lig_156` 0/5 -> **5/5** at k >= 1; `lig_167` 0/5 -> **5/5** at k >= 5). **Internal control, computed before the comparison: the five ligands the gate does not touch reproduce the published cells exactly, 40 of 40** — so the recipe is byte-identical and the only difference is the two corrected anchors; had any of the 40 differed, the script refuses to give a verdict. Three consequences. **(a)** The six series' maximising sets now intersect in **{5, 10, 20}** where the published data gave **the empty set**, and that intersection contains the shipped default `--tether_k 5`: K3's test as written FAILS. **(b)** "The harm begins at k >~ 1" falls with it — with corrected anchors no series in the sweep loses accuracy at any k, which is where the B1 re-measurement already arrived by another route ("0 losing series", row 20), so the two agree. **(c)** §13.6.1's second honesty note — that `hif2a`'s seed spread moves the wrong way, 0.019 A at k=0 against 0.274 A at k=1 — is an artifact too: corrected, `hif2a`'s spread is 0.011-0.020 A at **every** k. K4 stays refuted, but on the other five series (chiefly `eg5`, 0.308 -> 0.087 -> 0.315), not on `hif2a`. **What this does not license.** Still six series, one arm, one engine, accuracy by majority vote at RMSD <= 2.0 A; and two of the six (`eg5`, `pfkfb3`) are flat in k, so they belong to every maximising set vacuously and carry no information — the informative series are `cdk2`, `cdk8`, `shp2` and `hif2a`, whose intersection is the same {5, 10, 20}. The defensible statement is **"on these six series with corrected anchors the data no longer supports the claim that no common optimum exists, and the shipped default lies inside the common set"** — not "k = 5 is optimal". The default was not changed in the tree; this result removes a reason to change it rather than supplying one. |
| 26 | **CLOSED (26 November) — the two audited files with no unit test now have one.** `src/lib/` carried seven `*_test.cpp` and neither of the files the W6 audit actually read was among them: `cluster.cpp` (549 lines; it decides which ligands form a series and which rigid core ships as the tether template) and `prepare_tether.cpp` (it decides what the restraint anchors). Added `cluster_test.cpp` (30 assertions) and `prepare_tether_test.cpp` (20 assertions), both registered in `test/run_tests.sh` layer 1 and built against the real library sources; suite **PASS** — 9 unit tests, flag parity, and with `--engines` D1/D2/R1/E1/E2/E3. Their inputs are **synthesized inside the tests** (benzene, biphenyl, diphenylmethane, naphthalene topologies) instead of read from the data set, so the expectation cannot drift with the data, which is the quietest form of the "the tool looks outside what it verifies" class this project has hit nine times. Now pinned: `core_is_rigid`'s bond-based definition (a biaryl core reports `rigid 0` — row 21's property, under test at last), that `rigid_subcore` drops an sp3 bridge but **not** a biaryl bond (which is why emitting a "rigid core" does not make one), `shared_core_fraction`'s denominator (benzene inside naphthalene = 6/10: merges at `--sim 0.6`, not at 0.7), the min/max core gates with their stated reasons, determinism, the **symmetry gate** of row 20 (on a bare benzene scaffold all 12 matches tie at ~0 A RMSD, the old rule picks match #5, the gate picks a correct one and the substituent lands within 0.0000 A of its partner — and the test asserts the scenario is adversarial, so removing the gate makes it fail rather than pass by luck), **per-ligand partial anchoring** (row 24: the complete analog anchors 6 atoms, the incomplete one 5, and at `--scaffold_min_frac 1.0` the incomplete one is refused rather than partly anchored), that `--tether_resolve_tol` / `--tether_ambiguity_tol` leave the written `_ref.txt` and aligned ligand **byte-identical** (the invariant `benchmark/sweep.sh`'s shared prep directory depends on), and that a refusal writes no half-outputs. One property is pinned as **OPEN** instead of fixed: reordering the database changes the cluster **representative** and therefore the core file that ships (row 22). It prints as `OPEN`, so the suite neither passes vacuously nor fails on a known finding. |
| 27 | **THE BASELINE WAS WRONG, AND A CHEAPER ONE BEATS THE SHIPPED FEATURE (27 November, W7 external audit).** Every accuracy headline in this project compares against **blind Vina top-1**. Blind Vina already writes **`MODEL 1..9`** (median 9 poses) and those files have been on disk the whole time. Re-ranking that existing pose pool with nothing but the template's anchor coordinates and the project's own flat-bottom penalty — `Vina score + Σᵢ k·max(0, dᵢ − 0.5)²`, `k = 5`, **never looking at the analog's ground-truth pose, and with zero lines changed in any of the three engines** — gives, by the published success rule (top pose by the re-ranked score, `obrms ≤ 2.0 Å`, per-ligand majority over 5 seeds, 14 series / 98 analogs): blind top-1 **75/98** → post-hoc **93/98, cluster sign-flip p = 0.0195**. The shipped arm C gives **89/98 (p = 0.1055)** and the recommended-knobs arm C **92/98 (p = 0.0430)**. So the in-search restraint, written three times into three code bases, buys **nothing measurable over re-ranking stock Vina's own output** on this data set — the post-hoc arm is one ligand better and has the smaller p. The oracle (best of the 9 blind poses) is **97/98** by Neon's count and **96/98** when recomputed here independently — the one-ligand difference is exactly `ptp1b/lig_23476`, the macrocycle whose `obrms` returns `inf` (row 30), so both numbers are the same measurement. Either way blind docking **samples** a correct pose for 96–97 of 98 ligands and **ranks** it first for only 75: the 76.5% is a **ranking** failure, not a sampling failure (§4.6 noticed the fact and never drew this consequence). The two ligands with no correct pose anywhere in the pool are `mcl1/lig_28` and `ptp1b/lig_23476`. Found by **Gemini 4 Neon (W7/N1)** and then reproduced from scratch by a second, independent implementation (`forum/bin/w11_posthoc_taban.py`, 490 cells, 0 skipped, ledger `w11.posthoc-taban-93-98` PASS). Neon also measured it on the external B4 grid (480 cells, 3 engines): blind 295/480 → post-hoc **433/480** vs in-search 464/480, and total-polar-contact loss 57/480 → **5/480** vs 0/480, i.e. **91%** of that gain needs no engine change. **What this does not say:** the restraint does nothing (it still beats blind top-1, and arm C remains ahead on sub-0.5 Å refinement, on an unconverged `exhaustiveness = 8` budget, and in very large boxes). **What it does say:** the mandatory baseline from now on is post-hoc re-ranking, not blind top-1, and `RAPOR.md` §6 claim 2 is withdrawn. |
| 28 | **THE GROUND TRUTH IS NOT CRYSTALLOGRAPHY — IT IS ANOTHER PROGRAM'S CORE-RESTRAINED DOCKING (27 November, W7).** Every "crystal pose" in this project is a row of `$PLB/<target>/02_ligands/ligands.sdf`, staged by `stage_plb.sh:48`. Those files are **Glide SP output**, and the docking that produced them was itself core-restrained: `plb/preparation/docking/glide-dock_SP_*/*.in` carries `CORE_DEFINITION mcssmarts`, `CORE_RESTRAIN True`, `CORE_POS_MAX_RMSD 0.25`, `USE_REF_LIGAND True`, `PRECISION SP` — the same operation this project implemented, at a tighter tolerance, by another program, in all sixteen targets. The only experimental pose per target is the PDB entry's own ligand; `00_data/ligands.yml` carries a per-ligand `pdb:` field for **0 of 98** analogs. Three measured consequences. **(a)** The anchor target coincides with the analog's ground-truth core by construction: mean anchor deviation is **0.035–0.149 Å** in 13 of 14 series (`pfkfb3` 0.389), i.e. inside Glide's own 0.25 Å constraint — so row 24's "anchor coordinates transfer, 3/98 violations" measures the data set's build rule, not chemistry, and binding-mode conservation **cannot be measured on this set at all**. **(b)** Doing no docking beats every docking arm: the aligned starting pose, scored with the published success command (`obrms -f`, single pose), is **96/98** (shipped defaults) and **98/98** (recommended knobs) at a median RMSD of **0.0845 Å**, against arm C 89–92/98 and blind 75/98 (`forum/bin/w11_sifir_docking_tabani.py`, ledger `w11.sifir-docking-tabani` PASS). That is a leakage probe, not a proposed method — prospectively you do not have the analog's bound conformer — but a data set on which "do nothing" outscores the method cannot carry an accuracy claim for it. **(c)** The template (`head -1 c0_members.txt`) is the compound of the deposited ligand in only **5 of 14** series (`cdk2` 0.097 Å, `cdk8` 0.045, `eg5` 0.076, `p38` 0.093, `thrombin` 0.089); in 6 series a *different* member is the crystal ligand (`hif2a` → `lig_163`, `shp2` → `lig_11`, `pde2`, `syk`, `ptp1b` → `lig_20670_2qbs`, `tyk2`) and in 3 no member matches it (`pfkfb3`, `mcl1`, `tnks2`) — so in 9 of 14 series arm C's "crystal template" is another program's restrained prediction, and the arm C / arm D distinction is softer than claimed (`forum/bin/w11_kristal_izi.py`, ledger `w11.sablon-kristal-cdk8`, `w11.sablon-kristal-degil-hif2a`). The word "glide" appeared **zero** times in this repository before today. **And the leak is load-bearing for the pipeline, not just for the metric:** regenerating all 98 analogs from SMILES with `obabel --gen3d` and aligning them with the shipped `--prepare_tether` refuses **60 of the 63** flexible-core analogs at `tether_resolve_tol 0.3` (3/63 pass; 11/63 at 0.5), while the 5 rigid-core series pass 34/35 — four live CPU spot checks died before docking with `has no movable ligand atom within 0.300 A` (**Gemini 4 Neon, W7/N2**). Row 21's fact therefore has a prospective consequence after all, and the fix is not re-deriving cores but writing anchors as **graph-matched atom indices** (`--tether_file`) instead of coordinate proximity. |
| 29 | **A GUARD THAT PASSES WHEN SABOTAGED, AND THE LAYER THAT PRODUCES THE NUMBERS IS STILL UNTESTED (27 November, W7).** `test/flag_parity.sh` is the evidence behind §3.2's "33 of 38 flags identical across three engines". **Gemini 4 Neon (W7/N10)** patched a `/tmp` copy of the CUDA front-end to declare `tether_k` with `default_value(999.0)` and commented the `tether_rank` registration out entirely; `flag_parity.sh` printed `PARITY: PASS` and exited 0. Causes: `has_flag()` greps for the quoted flag name anywhere in the file (comments and log strings match), `default_of()` reads the C++ local initialiser (`double tether_k = 5.0;`) rather than `->default_value(...)`, only 7 of 33 shared flags have their default checked at all, and a flag missing from two engines is silently PASSed. Separately: `forum/bin/` holds **65** Python analysis tools; `run_tests.sh` runs **0** of them, `forum/fixtures/` touches 10, and the **25 scripts that produce the published statistics** (`signflip.py`, `struct_vs_blind.py`, `disp_*`, `armC_*`, `w9_*`, `hbond_*`, …) are under no test whatsoever — while most of the 24 numbered entries in `KAPANIS.md` + `KAPANIS-W6-EK.md`, and three of this round's findings (rows 29–30 and the `struct_vs_blind.py` bug), live in exactly that layer. Also: no layer of `run_tests.sh` performs a single end-to-end **tethered** docking run (`D1/D2/R1` are untethered, `E1` copies one mol2 twice, `E2` aligns a molecule to itself), and `cluster_test.cpp`'s reordering assertion passes at `sim = 1.0` while the real pipeline at `sim = 0.7` changes the partition in 4 of 14 series (row 22). |
| 30 | **TWO PUBLISHED NUMBERS WERE WRONG, BOTH IN THE UNTESTED ANALYSIS LAYER, AND BOTH ARE NOW CORRECTED (27 November, W7).** **(a) `obrms` returned `inf` and it was counted as a docking failure.** `ptp1b/lig_23476` is a macrocycle; Meeko writes two virtual ring-closure atoms (`G0`), `obabel` turns them into `Du`, and `obrms` fails graph matching and prints **`inf` with exit code 0**. The shell harnesses wrote `status = ok, whole_molecule_rmsd = inf` into four published CSVs (20 cells) and every analysis tool read `inf <= 2.0 → False`, i.e. scored a format error as a failed dock — a direct violation of this project's own criterion C-1 (ERROR ≠ FAIL). On the 28 real heavy atoms: arm C **5/5** seeds at 0.81–1.13 Å, blind **3/5** — both pass by majority. Corrected counts: `ptp1b` 6/7 → **7/7**, blind 5/7 → **6/7**; 14-series defaults arm C 89/98 → **90/98** and blind 75/98 → **76/98**; recommended 92/98 → **93/98**. Both arms gain one ligand, so **every series net, both gaps (+14.3 / +17.3 pt) and every cluster p-value are unchanged.** The published CSVs were **not** rewritten. **The harness is fixed and the fix was proven on the live trigger:** all five scripts that call `obrms` (`armC_engine.sh`, `armC_knobs.sh`, `blind_engine.sh`, `armcd.sh`, `sweep.sh`) now classify `inf`/`nan`/empty as `rmsd_error` instead of `ok`, identically in all five (divergent classification across scripts is this repository's fifth error class); re-running the one real cell wrote `ptp1b,lig_23476,42,inf,-7.211,yes,rmsd_error` — the affinity matching the published value, so the recipe is otherwise untouched. The analysis tools' `DROP` sets were deliberately **not** extended, so those cells still count as failures; the change makes the defect visible rather than silently mislabelled, and whether to drop them from the denominator is a separate, deliberate decision. `forum/fixtures/w7_analiz_katmani_check.sh` now asserts both the live trigger and that the classification has not drifted between the five scripts. **(b) A duplicated statistic ran the wrong test.** `forum/bin/struct_vs_blind.py:84-96` reimplements the cluster test instead of calling the shared `signflip.py`, and discards the magnitudes of the series nets, running an unweighted binomial sign test (12/32 = **0.3750**) while labelling the output "işaret-çevirme p". The project's own magnitude-weighted test on the same nets `[4,0,0,2,0,-2,2,0,1]` gives **0.3125** — the same value as the RMSD row it is tabulated next to. The verdict (not significant) does not change. `signflip.py`'s own header had recorded the reason the old copies were left alone (pinned claims would go STALE); a documented hazard that is not acted on stays a hazard — the **eleventh** instance of this repository's duplicated-logic class. Both found by **Gemini 4 Neon** (W7/N5, W7/N6) and both independently recomputed here before the documents were edited. |
| 31 | **ARM D IS NOT BEHIND BLIND — THE FALLBACK RULE COUNTED UNMEASURED CELLS AS FAILURES (27 November, W7).** `forum/bin/armD_vs_blind.py:43` implements the canonical fallback ("a refused cell falls back to blind search") as `BL[k] if all(v == 'skipped_unresolved' for v in ds[k].values()) else D[k]` — a ligand falls back **only if all five seeds were refused**. Arm D's reference is the template's *blind-docked* pose, which differs per seed, so refusal is a **per-cell** event: a ligand with 4 of 5 cells refused kept arm D's verdict, and those four unmeasured cells were scored as failures. This is this repository's own "unmeasured cell counted as failure" class, in the one measurement whose published headline is a direction. Per-cell fallback on the same primary CSVs: arm D **47/63 → 54/63**, blind 50/63, cluster sign-flip p **1.0000 → 0.2500**. The whole difference is `pde2` (series net −7 → 0); all 8 ligands carrying partial refusals are in `pde2` and `pfkfb3`. So the honest statement is **arm D is numerically ahead of blind and not significantly different**, not "indistinguishable at p = 1.0000" and not "worse". The cell-level polar-contact number (arm D 26/298 vs blind 19/298) is unaffected — it counts only cells that produced poses. Found by **Gemini 4 Carbon (W7/B4)**, which measured 45/56 → 52/56 on the `EXCLUDE=cdk8` 8-series set; independently recomputed here on the 9-series set before the documents were edited. |
| 32 | **A PRE-REGISTERED PREDICTION OF MINE FAILED, AND THE FEATURE CAME OUT AHEAD (27 November, W11).** Row 28 showed the anchor target coincides with the analog's ground-truth core to ~0.1 A because the data set was built that way, which raises the obvious question: is the arm C advantage an artifact of that precision? Testable — displace the template's pose and change nothing else. The template ligand (`--ref`, whose own coordinates are the anchor source, `prepare_tether.cpp:405`) was rigidly translated by δ ∈ {0, 0.5, 1.0, 2.0} A along a per-series direction derived deterministically from `sha256(series)`; the displacement was **measured** with `obrms`, not assumed (1.99995–1.99996 A at δ = 2.0). Everything else is byte-identical to the published knobs recipe (`tol 0.5`, `--scaffold_strict`, `k = 5`, `exh 16`, `--cpu 8`, same five seeds). 6 series × 7 analogs × 5 seeds × 4 arms = **840 cells, all completed** (`forum/bin/w11_kaydirma_merdiveni.sh`). **Two gating internal controls, both passed:** the δ = 0 arm reproduced the 210 published cells **byte for byte** (0 deviations; `hif2a` against wave10's corrected arm), and the blind column reproduced the published one exactly. Result, per-ligand majority: blind **28/42**, δ=0 **40/42**, δ=0.5 **40/42**, δ=1.0 **40/42**, δ=2.0 **36/42** (`cdk8` 7/7 → 4/7, `cdk2` 7/7 → 6/7, `shp2` and `hif2a` unmoved). Of five pre-registered predictions, T1, T2 and T5 held and **T3 and T4 failed** — I had predicted that a 2 A template error would erase the benefit, and it does not. The pre-registration also fixed in advance what I would say if they failed, so: **the leak inflates the absolute numbers but does not manufacture the between-arm difference.** What survives from row 28 is that the ground truth is not experimental, that doing no docking scores 96–98/98, and that row 24's transferability measurement is circular; what is withdrawn is the inference "the +14.3 points is an artifact of the 0.1 A coincidence". **The practitioner's number, which no one had:** a template core may be wrong by up to **1 A at zero cost** (the flat bottom accounts for the first 0.5 A), and the cost at 2 A is series-dependent. **Limit:** a rigid translation is the mildest template error — the core moves as a unit and the restraint stays satisfiable. Rotation, a ring flip or a different binding mode is costlier, and that is already measured elsewhere: `hif2a`'s two 2.8 A flipped anchors cost two ligands at k ≥ 5 (row 20). This bounds the shift mechanism, not the mode-change mechanism. Ledger `w11.merdiven-icsel-kontrol-210`, `w11.merdiven-dayanikli-2A`, both PASS. |
| 33 | **CLOSED (27 November, W11-B) — the detector's SENSITIVITY is now shown on a second mechanism, and the published threshold interval survives unchanged.** Row 24 ended with an explicit gap: the prospective detector (`\|mean(k=5) − mean(k=0)\|`) had been tested for **specificity only** — the held-out 56 analogs contained no ground-truth violations, and both true positives came from one series and one mechanism (the `hif2a` ring flip), so whether it catches a violation from a rigid-body shift or induced fit was unknown, and `RAPOR.md` §5 item 6 recorded that testing it needs "a case this data set does not contain". **Row 32's displacement ladder manufactured exactly that case:** at δ = 2.0 the anchors sit 2 A from where they belong in the analog's ground-truth pose, by rigid translation rather than a flip. The missing `k = 0` arm was run for δ ∈ {0, 2.0} (6 series × 7 analogs × 5 seeds × 2 = **420 cells, 420/420 logs, all `--cpu 8`**), and the predictions were **appended** to `forum/data/wave11/ONKAYIT.md` before those logs existed, leaving the original text untouched. **Gating internal control:** an independently written anchor→atom mapping reproduced the published measurement exactly at δ = 0 — 42 analogs, median `d_max` 0.1056 A, and the single violation is `pfkfb3/lig_26` at **0.600 A**, the published value (the other two of the published 3/98 were `hif2a`'s pre-gate flips, corrected here). **Result:** ground-truth violations 1/42 at δ=0 versus **42/42** at δ=2.0 (median 2.041 A); detector fired **0/42** versus **42/42**; mean gap 0.223 versus **9.307** kcal/mol. All four pre-registered predictions held, including that none of the 6 ligands that actually failed at δ=2.0 escaped the detector. **And the threshold did not move:** this run alone supports **(1.287, 4.913]**, whose intersection with the published **(1.314, 4.703]** is the published interval itself — 42 violations from an entirely independent mechanism all sit **above** its upper bound (smallest 4.913 > 4.703) and 42 clean analogs **below** its lower bound (largest 1.287 < 1.314). The interval was not narrowed; it was tested and held. **Remaining limit, now narrower:** the third mechanism, induced fit, is still untested and cannot be tested here because the receptor is rigid in every run. Ledger `w11.detektor-duyarlilik-42-42`, `w11.detektor-ozgulluk-0-42`, `w11.detektor-icsel-kontrol-pfkfb3`, all PASS. |
| 34 | **THE GPU PATH IS BACK AND THE DOCKING PATH AGREES ACROSS ALL THREE ENGINES — FIRST TIME WITH CURRENT BINARIES (28 November, W13).** Row 15 recorded that the CUDA and OpenCL binaries predated their own source: the driver had been gone since 23 November (kernel moved 7.0.0-43 → -44 and the matching NVIDIA kernel module was never installed), so only the CPU binary carried the 25 November fixes. The driver was restored by installing `nvidia-dkms-595-open` and enrolling the DKMS signing key in Secure Boot (`mokutil --import`, one reboot through the MOK Manager); `nvidia-smi` now reports driver 595.99.02 on an RTX 4050. Both GPU binaries were rebuilt in the documented environment (nvcc 12.6, isolated `boost_inc`, conda `libstdc++`), and **the 23 November binaries were copied aside first** as `*.23kasim-yayimlanan` with their sha256 recorded in `final/IKILI-YEDEK-NOTU.md`, because they are the artifacts that produced every published GPU number. **Why this round was needed at all:** `engine_checks.sh` E1/E2 are explicitly *non-docking* parity checks (`--cluster_ligands`, `--prepare_tether`), so the suite has never contained a GPU **docking** check; "three engines behave the same" rested entirely on benchmark runs from before 23 November. Five predictions were pre-registered in `forum/data/wave13/ONKAYIT.md` with 0 logs on disk, and **all five held.** **M1** `compute-sanitizer --tool racecheck` on the freshly built CUDA binary in `--rilc_bfgs 0` (the mode the race lived in): **0 hazards displayed (0 errors, 0 warnings)** — §3.1's fix survives in the current source. **M2** `--rilc_bfgs 1`, the CLI default that used to `SIGABRT`: exit 0, 9 poses, best −12.5. **M3** two series × three engines × 7 analogs × 5 seeds = **210 cells, 0 failures**, and **0 ligands diverge** between engines on either series (`cdk8` 6/7 on all three with the same 5 `skipped_unresolved` cells — the refusal is a prep-time decision and is engine-independent too; `hif2a` 7/7 on all three). **M4** the new `cdk8` decisions match the **published** three-engine decisions ligand for ligand (6/7, 0 different verdicts on cpu, cuda and opencl), so the 25 November source change really did touch nothing outside `hif2a`. **M5** — the one that mattered most — `hif2a/lig_156` and `lig_167`, the two ligands the symmetry gate rescued, now succeed on **all three engines at every seed**: RMSD 0.46–0.48 Å and 0.37–0.42 Å, against **9.84 Å and 10.05 Å** before the gate. The gate lives in host-side `prepare_tether.cpp`, and this confirms it reaches the GPU binaries. So the corrections in §3.4 and §3.8.3 are **not** CPU-only, and row 15's binary-parity gap is closed. **A process note, because it nearly went the other way:** the first two GPU claims were filed as one-line shell commands, and the ledger stored them with the single quotes stripped — `bash -c` then received only `T=$(mktemp -d)`, the rest ran in the outer shell with an empty `$T`, and `--out /o.pdbqt` was never written. The `--rilc_bfgs 1` claim FAILed (an ERROR misrecorded as a FAIL) and, worse, the racecheck claim **PASSed vacuously**, because `compute-sanitizer` prints its summary line whether or not the docking output was ever written. Both were refiled against `forum/bin/w13_gpu_kontrol.sh`, which asserts the output file exists and carries 9 models *before* accepting the summary line. Superseded ids `w13.racecheck-0-tehlike` (vacuous PASS) and `w13.rilc-bfgs1-cokmuyor` (FAIL-as-ERROR) are left in the ledger; the live ones are `w13b.racecheck-0-tehlike`, `w13b.rilc-bfgs1-cokmuyor`, `w13.motor-ayrisma-0`, `w13.yayinla-uyumlu`, `w13.hif2a-uc-motor`, all PASS. That is the **seventh** instance of this repository's proxy-evidence family, and the first one that was mine rather than inherited. |
| 35 | **THE ZERO-DOCKING BASELINE COLLAPSES FROM 98% TO 20% WHEN THE INPUT CONFORMER IS NO LONGER THE GROUND-TRUTH CONFORMER (28 November, W14/Q2).** Row 27 reported that "return the input unchanged" scores 96/98 on the published set. That number was a leakage probe, not a method. This row changes the input and nothing else: all 98 analogs were regenerated from PLBenchmark's own SMILES with RDKit ETKDGv3 + MMFF94 (`forum/bin/w14_q2_konformer_uret.py`, seed 0xC0FFEE), templates left at their ground-truth pose. The fresh conformers differ internally from the bound conformation by a median of 1.678 A (81/98 above 1.0 A, obrms -m). Same metric, same code, same threshold: the published tree still reproduces **96/98 (98.0%), median 0.085 A** -- the gating internal control -- while the fresh conformers give **31.6%, median 2.889 A** (31 of 98). **The pre-registered prediction FAILED and is reported as such**: `forum/data/wave14/ONKAYIT.md` Q2-a said "below 25%", and 31.6% is not below 25%. The collapse is real but shallower than predicted, for the same reason row 36 identifies: in series whose tethered core is small and rigid, an ETKDG conformer reproduces the bound core geometry almost exactly, so core-alignment alone already lands inside 2 A. An earlier draft of this row quoted **20.0%** and called the prediction held -- that number came from a partial campaign (35 of 98 analogs). Judging from partial data is itself on this project's error list, and it happened here to the author. `forum/bin/w14_q2_sifir_taban.py`. |
| 36 | **ON A NON-CIRCULAR SET BUILT FROM INDEPENDENT CRYSTAL STRUCTURES, THE SHIPPED RESOLUTION GATE REFUSES 20 OF 28 ANALOGS BEFORE DOCKING BEGINS (28 November, W14/Q1).** 131 CDK2 crystal ligands (127 distinct compounds) were pulled from the RCSB, each in its OWN crystal pose, superposed by CA Kabsch onto one reference entry (alignment residual median 0.777 A, max 2.736 A -- variation the published set does not contain), then clustered with the project's own `--cluster_ligands --rigid_core --sim 0.7` into four congeneric series of 8. Template-vs-analog core RMSD is **0.124-0.727 A median, 1.833 A worst**, against **0.0209 A** for the published set under the SAME code (98 analogs, `forum/bin/w14_q1_kapi.py`) -- i.e. 5.9-34.8x on medians and 88x on the worst analog. (The first write-up compared against 0.0898 A, which is Glide's OWN reported `r_i_glide_rmsd`: the same phenomenon but not the same measurement; the baseline was corrected the same day and both numbers are now in the report.) The published poses were produced by Glide core-snap (matched core atoms placed ON the reference's coordinates). The gate's tolerance (0.30 A, 0.50 A with the recommended knobs) is therefore NARROWER than the real variation between independent crystals of the same core: dockable 8/28 with shipped defaults, 11/28 with knobs; series cdk2x_c3 aligns 7/7 and is refused 7/7. **A SECOND TARGET NARROWS THIS CLAIM, AND THE NARROWED VERSION IS THE ONE THAT HOLDS.** The same pipeline on thrombin (P00734, 123 ligands aligned) yields one usable series whose tethered rigid core is only **7 atoms**: core RMSD median **0.034 A** -- the same order as the published set's 0.0209 A -- and **6/7** dockable (7/7 with the knobs). So "the gate closes on real crystal data" is NOT a general statement. The variable that unifies both experiments is not crystal-vs-Glide but **how many atoms are tethered, and whether the core is symmetric**: 7 atoms -> 1/7 refused, 16 -> 2/7, 19 -> 5/7, 22 -> 7/7, and in the fresh-conformer run (row 38) 7-10 atoms -> 0%, 26 atoms -> 100%. `cdk2x_c0`'s 9-atom purine-like core is refused for AMBIGUITY instead, where tolerance provably cannot help. The surviving claim is therefore narrower and sharper: the resolution gate becomes the binding constraint exactly in the regime where tethering is supposed to help most -- a large or symmetric core. **A trap caught while building this:** the staging script took the first 8 cluster members, and thrombin's second-largest cluster is 24 COPIES OF THE SAME COMPOUND (TYS, a hirudin sulfotyrosine the largest-het-group filter picks over the inhibitor). That "series" would have been silently fake-easy -- template and analog the same molecule, success for free, no error message. The script now requires >=6 distinct compounds among the 8; `thrombinx_c1` fails it, and CDK2's four series pass (c1-c3 8/8, c0 7/8), so the measured numbers above are unaffected. `forum/bin/w14_q1_pdb_topla.py`, `forum/bin/w14_q1_sahnele.sh`, RAPOR Sect. 3.11. |
| 37 | **THE FIX IS TO CARRY THE ANCHOR AS AN ATOM INDEX, WHICH IS WHAT rDOCK ALREADY DOES -- AND IT TURNS "NO OUTPUT" INTO AN ANSWER (28 November, W14/Q4-b).** The engine always had `--tether_file` (`atom x y z tol`, no proximity search), but nothing emitted the indices, and `prepare_tether` cannot know them because Vina's movable-atom numbering comes from the PDBQT torsion tree, not mol2 order (measured: mol2 indices 4 and 7 sit elsewhere in pdbqt line order). Both halves are now closed: `prepare_tether` emits `<id>_match.txt` (purely additive -- all 14 files the old binary wrote are byte-identical under the new one, test suite PASS), and the engine is asked for its own mapping with a probe run (`--score_only --autobox` + a dummy tether file listing every index -> 27/27 lines, exit 0, instant). Head to head on `cdk2x_c3/1urw_I1P`, same box and seed: atom-index path **21 anchors, 0 refusals, RMSD 2.824 A**; shipped coordinate path **no output at all**; blind 8.490 A. 2.824 A is still a FAILURE by the project's own 2.0 A criterion -- the claim is that the gate is bypassed and the match is carried correctly, NOT that accuracy improved. `fixtures/w14_match_tutarlilik.sh` pins the correctness: deviation RMS must equal `prep.log`'s own scaffold RMSD to 0.01 A (29/29 clean; shifting the indices by one gives RMS 3.74 vs 0.057 -> broken). RAPOR Sect. 3.12. |
| 38 | **THE PROSPECTIVE PROTOCOL HAS A SECOND GATE NOBODY HAD COUNTED, AND IT REFUSES A WHOLE SERIES AT ONCE (28 November, W14/Q4-a).** Running the shipped arm C on the freshly generated conformers, only **52.4%** of cells produce a measurement. Lumping the rest together as "refused" would be the project's own denominator-mismatch error, because there are two distinct gates: **35.7%** hit the resolution gate (`skipped_unresolved` -- anchor does not sit on an atom, or is ambiguous) and **11.9%** hit a BOX gate (`box_gate_refused`), where `check_box.sh` rejects the ENTIRE series when one aligned ligand does not fit the search box (`syk`: 35/35 cells). The box gate is itself a leakage artifact: in the published protocol the box is the union bounding box of the GROUND-TRUTH poses plus 5 A (channel L0), so a fresh conformer's flexible substituents fall outside a box that was drawn around their own crystal poses. Prospectively the box must come from the POCKET, not from the ligand -- a protocol change that was NOT made in this wave. The resolution gate's mechanism is the core's own flexibility, not the 1.678 A whole-molecule conformer difference: cores of 7-10 atoms are refused 0% of the time (fused aromatics reproduce in ETKDG), while cdk8 (11) 71%, shp2 (13) 43%, pde2 (19) 57% and pfkfb3 (26 atoms, 3 single bonds) **100%** -- worst anchor landing a median 1.11 A (max 2.44 A) from the nearest atom against a 0.30 A gate, with 20 ligands refused for AMBIGUITY where raising the tolerance provably does not help. `forum/bin/w14_q4a_red_orani.py`, RAPOR Sect. 3.13. |

## 11. The success criterion itself: RMSD, or what the pose actually touches

**Why this section exists.** Every success number in §4, §5 and §9 is the same number: whole-molecule
heavy-atom RMSD ≤ 2.0 Å against the crystal pose. That is a field convention, not a structural
statement. A 2.2 Å pose can reproduce the binding mode exactly; a 1.8 Å pose can flip a ring and lose
the key hydrogen bond. The objection came from outside this project, and it was the right objection:
someone reading a docked pose does not read an RMSD table, they look at what the ligand touches. So the
question is not rhetorical. **Does the conclusion survive a structural criterion?** This section answers
it on both datasets, and the answer is partly yes, partly no, and the "no" part is specific.

### 11.1 What is measured, and what this measure cannot see

`forum/bin/contact_fp.py`, all heavy-atom:

| quantity | definition |
|---|---|
| contact | a receptor residue has **any** heavy atom within **4.0 Å** of **any** ligand heavy atom |
| polar contact | ligand **N/O/S** ↔ receptor **N/O** within **3.5 Å** — a *position* proxy for a hydrogen bond |
| recovery | \|docked ∩ crystal\| / \|crystal\| — the number that matters |
| extra | \|docked \ crystal\| — contacts the crystal pose does not make |

AutoDock types are mapped to elements (`A→C`, `NA/NS→N`, `OA/OS→O`, `SA→S`, `HD/H` skipped); only the
**first model** of a multi-model output is read, matching the pose the RMSD was measured on. RMSD itself
is **never recomputed here** — the benchmark's own `obrms` (graph matching + symmetry correction) is
called, because pairing atoms by file order gave `cdk8/lig_15` 5.476 Å against its true 0.765 Å.

**What this measure does not capture, stated before the results:** hydrogen-bond *geometry* (the 3.5 Å
cut is a distance, no angle is tested — **§11.4.1 now measures this and the finding strengthens**),
water-mediated contacts, protonation and tautomer state, desolvation, and induced fit — the receptor is
rigid in every run here. It is a better proxy than RMSD
for "is this the same binding mode", not a measure of truth. Two of the five lost polar contacts shown
in the pose viewer are 0.4 Å threshold effects, i.e. artifacts of my own cut.

### 11.2 The internal set: arm C vs blind, criterion-robust

| | N | mean contact | mean polar | contact ≥ 0.80 |
|---|---|---|---|---|
| arm C (crystal template) | 300 | **0.959** (worst 0.824) | **0.948** | **300/300** |
| blind | 315 | 0.926 (worst 0.647) | 0.815 | 297/315 |

Paired per-ligand verdict, structural criterion (contact ≥ 0.75 **and** polar ≥ 0.75):
**arm C 56/63 (88.9 %) vs blind 49/63 (77.8 %)**, b = 9, c = 2, molecule-level McNemar p = 0.0654,
**cluster-level sign-flip p = 0.3750** (5 informative clusters, design floor 0.0625).
Under RMSD the same comparison is 57/63 vs 50/63, cluster p = 0.3125.

**The arm comparison does not depend on the criterion:** an 11.1-point gap either way, not significant at
the cluster level either way. Ledger `w4d.yapi-vs-kor`, `w4d.temas-armC`, `w4d.temas-kor`.

### 11.3 The external grid: the gap is *not* criterion-robust

B4, 4 external targets × 8 analogs × 2 arms × 3 engines × 5 seeds = **960 runs, all `ok`**, fingerprinted
in full (`forum/data/wave4/b3/b4_fp.csv`, `bin/b4_struct_table.py`).

| criterion | tethered | untethered | gap |
|---|---|---|---|
| **RMSD ≤ 2.0 Å** | 96.7 % | 61.5 % | **35.2 pt** |
| contact ≥ 0.60 | 100.0 % | 96.5 % | 3.5 pt |
| contact ≥ 0.70 | 100.0 % | 91.9 % | 8.1 pt |
| contact ≥ 0.80 | 92.1 % | 72.7 % | 19.4 pt |
| contact ≥ 0.90 | 61.9 % | 58.1 % | 3.8 pt |
| contact ≥ 1.00 | 32.1 % | 35.4 % | **−3.3 pt** |

At the strictest reading — reproduce *every* crystal contact — **the untethered arm is ahead.** And
0.80, the threshold I had already fixed in the arm C analysis, is the interior threshold where the gap is
largest. Both facts are stated because the alternative is criticising RMSD's arbitrariness and then
quietly installing an arbitrariness of my own. Ledger `w5.esik-temas-donuyor`, `w5.esik-temas-elverisli`.

**Per target, the two criteria disagree in opposite directions, and both errors inflate the RMSD gap:**

| target | RMSD teth | RMSD untet | contact teth | contact untet | mean polar teth | mean polar untet |
|---|---|---|---|---|---|---|
| cdk2 | 100.0 % | 27.5 % | **75.8 %** | 27.5 % | 0.968 | 0.352 |
| ptp1b | 87.5 % | **50.0 %** | **100.0 %** | **100.0 %** | 1.000 | 0.939 |
| thrombin | 99.2 % | 70.8 % | 92.5 % | 65.8 % | 0.881 | 0.878 |
| tyk2 | 100.0 % | 97.5 % | 100.0 % | 97.5 % | 0.938 | 0.925 |

- **cdk2:** RMSD says the tethered arm is perfect; the contacts say 75.8 %. RMSD *overstates* the tether
  by 24 points on this target.
- **ptp1b:** RMSD reports 87.5 % vs 50.0 %; structurally **both arms are at 100 %** and mean polar
  recovery is 1.000 vs 0.939. RMSD *invents* a 37.5-point difference where the contacts are the same —
  these are flipped or shifted poses that keep the binding mode (ledger `w5.b4-ptp1b-ters`).
- **thrombin:** the tether improves total contacts (92.5 vs 65.8) but **not** polar contacts (0.881 vs
  0.878).
- **tyk2:** both criteria agree, both arms at the ceiling.

So on this external set, the structural benefit is **essentially one target (cdk2) plus part of
thrombin**, not a uniform 35-point effect across four targets. With **4 targets the cluster-level
sign-flip design floor is 2 × (½)⁴ = 0.125** — no result on this set can reach p < 0.05. Observed:
p = 0.1250 under RMSD (the floor, i.e. all four targets favour the tether) and p = 0.2500 under the
structural criterion. The *direction* and *size* are readable here; significance is not obtainable.

### 11.4 The one measure that is threshold-robust: polar contacts

| | threshold-free mean difference | gap across thresholds 0.60→1.00 | sign |
|---|---|---|---|
| internal, contact | +0.033 | 0.0 → 15.0 pt | changes (0.0 at the loosest) |
| internal, **polar** | **+0.133** | **+16.0 → +20.4 pt** | **same at every threshold** |
| external, contact | +0.031 | −3.3 → +19.4 pt | **flips** |
| external, **polar** | **+0.173** | **+16.7 → +25.8 pt** | **same at every threshold** |

And the sharpest form of it, which needs no threshold at all:

> **Poses that lose *every* crystal polar contact: tethered 0/480 and 3/300; untethered 57/480 (11.9 %)
> and 29/315 (9.2 %).**

This is the claim this project should make structurally. It holds on two independent ligand sets, three
engine implementations, five seeds, and at every threshold tried; it is about hydrogen-bond *positions*,
which is what a reader of a docked pose actually checks; and it does not depend on a 2.0 Å convention or
on my 0.80 one. Ledger `w5.polar-kaybi-harici`, `w5.polar-kaybi-ic`, `w5.esik-polar-saglam-harici`,
`w5.esik-polar-saglam-ic`, `w5.esiksiz-polar-ic`, `w5f.b4-esiksiz-polar`.

> **Qualification (25 November): the external denominator's 57 cells are almost one target.** The
> external audit asked where the untethered losses sit, and the answer changes how the number should be
> read. Of the **57** external cells that lose every crystal polar contact, **54 (94.74 %) are `cdk2`**,
> and those 54 are **five unique ligands** (`lig_17`, `lig_1h1r`, `lig_1oi9`, `lig_21`, `lig_22`)
> repeated across 3 engines × 5 seeds. The other three targets together contribute **3 of 360 cells
> (0.83 %)** — all `tyk2`, all one ligand. On the H-bond criterion the same concentration appears:
> **66/69 (95.65 %)** from `cdk2`. Verified independently from `b4_fp.csv` and `b4_hbond.csv`
> (`forum/bin/g7d_yogunlasma.py`, ledger `w7e.g7d-cdk2-yogunlasma`).
>
> **What this does and does not change.** The *contrast* stands as measured: the tethered arm is
> **0/480** on the same cells, so whatever makes those five ligands catastrophic for a blind search, the
> tether removes it — that is not a denominator artifact, because the numerator on the tethered side is
> zero. What is **not** supported is reading "11.9 % of blind poses lose all polar contact" as a property
> of blind docking in general: on this external set it is a property of five `cdk2` ligands, and the
> effective sample behind it is **6 ligands, not 57 cells** (the engine×seed repeats are not independent
> observations of different chemistry). The internal 9-series set (29/315, spread across `cdk8`, `mcl1`,
> `p38`, `shp2`, `hif2a`, `cdk2`, `tyk2` — see the per-series breakdown in `cpu14_hbond_kor.csv`) is the
> set that carries the claim's breadth; the external set carries its replication on different targets,
> not its breadth. Both sentences above have been rewritten to say "on these ligand sets" rather than
> implying a population rate.

**Caveat on my own measure, from my own tool:** 210 of the 960 external cells have a *single* crystal
polar contact, so for those cells polar recovery is binary (0 or 1) and the mean is coarser than three
decimals suggest. `contact_fp.py` prints the denominator distribution for exactly this reason.

#### 11.4.1 The angle condition: §11.1's own stated limitation, measured

§11.1 listed what the contact fingerprint cannot see, and the first item was **hydrogen-bond geometry**:
"the 3.5 Å cut is a distance, no angle is tested". A polar contact at 3.5 Å is a *position* proxy; two
poses can sit at the same distance and only one of them make the bond. That limitation is now measured
rather than conceded (`forum/bin/hbond_fp.py`, `bin/hbond_table.py`, `bin/hbond_angle_sweep.py`).

**Criterion.** A donor heavy atom D (N/O/S) and an acceptor heavy atom A count as a hydrogen bond when
D···A ≤ 3.5 Å **and** some polar hydrogen H bonded to D gives **∠(D–H···A) ≥ 120°**. Both directions are
tried (receptor donor / ligand acceptor and the reverse), and a pair with no hydrogen on either side is
**not** a hydrogen bond — the distance-only criterion counted it. Hydrogens come from the files
themselves: `receptor.pdbqt` carries 569 AutoDock `HD` atoms, the crystal `.sdf` carries explicit H with
a bond block, and the docked PDBQT carries `HD` (donor assigned by the nearest polar heavy atom within
1.3 Å where no bond block exists).

**It strengthens the §11.4 result on both datasets.**

| | distance-only polar | **angle ≥ 120°** |
|---|---|---|
| external, threshold-free difference | +0.173 | **+0.187** |
| external, loses *all* crystal interactions — tethered / untethered | 0 / 57 of 480 | **0 / 69** of 480 |
| internal, threshold-free difference | +0.133 | **+0.159** |
| internal, loses all — arm C / blind | 3 / 29 | **6 / 47** |
| internal, gap across recovery thresholds 0.60→1.00 | 16.0–20.4 pt | **18.7–19.0 pt** |

On the internal set the angle version is not only larger but **flatter** across recovery thresholds —
18.7 to 19.0 points against 16.0 to 20.4 — i.e. *less* threshold-dependent, which is the opposite of
what §11.3 found for the contact-count criterion.

**And it is robust to the angle threshold itself**, which has to be checked because 120° is a choice of
mine exactly as 2.0 Å and 0.80 were (`bin/hbond_angle_sweep.py`, ledger `w6.hbagi-aci-saglam`):

| ∠ ≥ | tethered | untethered | difference | mean denominator | loses all (teth / untet) |
|---|---|---|---|---|---|
| 90° | 0.901 | 0.751 | **+0.150** | 2.97 | 0 / 69 |
| **120°** | 0.954 | 0.767 | **+0.187** | 2.62 | **0 / 69** |
| 150° | 0.706 | 0.514 | **+0.193** | 2.41 | **38** / 133 |

The difference keeps its sign at every angle and in fact grows. **But the absolute "0 of 480" statement
is specific to ≤ 120°:** at 150° the tethered arm loses all its interactions in 38 cells. A 150° cut is
not a sensible operating point here anyway — see the caveat below — so 120° is used and 150° is reported
rather than hidden.

**Two costs, both reported rather than buried.**

1. **The denominator shrinks and the measure coarsens.** Mean crystal interactions per cell falls from
   3.09 to 2.62 (external) and from 2.57 to 1.62 (internal) — the angle test rejects roughly 15 % of
   external and 37 % of internal distance-only polar contacts as non-bonds. Worse, **49 % of internal
   cells and 25 % of external cells end up with a single crystal hydrogen bond**, where recovery is
   binary (0 or 1). No cell has a zero denominator. The internal set is therefore the weaker of the two
   for this criterion, and the external numbers are the ones to lean on.
2. **Crystal hydrogen positions are computed, not observed.** X-ray structures at these resolutions do
   not place hydrogens; whatever added them chose those angles. So the angle test adds geometric realism
   **and inherits the hydrogen-placement method's assumptions.** That is why 150° — a cut that would be
   defensible on neutron-quality geometry — is not the operating point, and why this section reports a
   sweep instead of one number.

**It changes individual verdicts, including one of my own examples.** `thrombin/lig_2c` is §11.5's
illustration of the dangerous direction, and the distance criterion scored it polar 0.667 with `A:TRP227`
"lost". Under the angle test that pair is **not a hydrogen bond in the crystal pose either**, so the
pose's hydrogen-bond recovery is **1.000** on a denominator of 2. The case remains a real
RMSD-pass/structure-fail cell — its *total contact* recovery is 0.765, which is the loss that matters
there — but the polar half of that story was an artifact of measuring distance without angle. §11.5 is
corrected accordingly. Ledger `w6.hbagi-harici-esiksiz`, `w6.hbagi-harici-tamkayip`,
`w6.hbagi-harici-capali-sifir`, `w6.hbagi-ic-esiksiz`, `w6.hbagi-ic-tamkayip`, `w6.hbagi-aci-120`,
`w6.hbagi-aci-150-bedel`.

### 11.5 Where the criteria disagree, and which direction is dangerous

| set / arm | RMSD pass, structure **fail** | RMSD fail, structure pass |
|---|---|---|
| internal arm C (300) | **15** | 5 |
| internal blind (315) | **21** | 13 |
| external tethered (480) | **37** | 15 |
| external untethered (480) | 19 | 73 |

The first column is the dangerous one: a pose the benchmark scored as a success that does not reproduce
the binding mode. It is the **larger** disagreement class on three of the four rows. The external
tethered 37 are concentrated — `cdk2` 29 cells and `thrombin/lig_2c` 8.

> **One correction to this table's own illustration.** `thrombin/lig_2c` is the clearest teaching case
> here — RMSD **1.39 Å**, comfortably a "success", against contact recovery 0.765 — and the
> distance-only criterion also scored it polar 0.667, naming `A:TRP227` as a lost polar contact. §11.4.1
> adds the hydrogen-bond angle and that pair **is not a hydrogen bond in the crystal pose either**:
> under ∠ ≥ 120° the pose's hydrogen-bond recovery is **1.000**. The cell is still a genuine
> RMSD-pass / structure-fail — the loss is in *total contacts*, 0.765 — but the polar half of the story
> was measuring distance without angle. The classification counts in the table above use the
> contact-plus-polar conjunction and are unchanged; what changes is which *explanation* is correct for
> this one cell.

The second column settles a question §9.7 could only argue: **the 16 tethered RMSD misses on the external
grid.** Fifteen of them are `ptp1b/lig_20669_2qbr` at 2.19–2.25 Å on every engine and every seed, and
structurally they are **contact recovery 0.933 and polar recovery 1.000, 15/15 passing** — every crystal
polar contact reproduced. §9.7 called this a threshold artifact on RMSD grounds alone; the structural
criterion confirms it. The sixteenth, `thrombin/lig_2a` (RMSD 3.04 Å, contact 0.737), is a genuine
structural miss. **So the tethered arm's real structural failure count on the external grid is one cell
out of 480, not sixteen** (ledger `w5.b4-20669-yapi-gecer`).

### 11.6 Arm D under the structural criterion: the tether inherits its template's error

§10 item 7 noted that §11 had scored arm C, the blind arm and the external grid, but not arm D — the
honest full-pipeline arm, where the template is chosen automatically and its pose comes from a blind
dock. With §9.6's sweep finished, arm D's 298 resolved cells at the recommended tolerance 0.75 were
fingerprinted (`forum/data/wave4/vs12/armD_fp_075.csv`, `bin/armD_struct_vs_blind.py`).

**Matched cells, all three arms:**

| arm | template | N | mean contact | mean polar | contact ≥ 0.80 | conj ≥ 0.75 | **loses *all* crystal polar contacts** |
|---|---|---|---|---|---|---|---|
| arm C | the crystal pose | 300 | **0.959** | **0.948** | 300/300 | 277/300 (92.3 %) | **3** |
| arm D (tol 0.75) | auto-selected, blind-docked | 298 | 0.941 | 0.860 | 292/298 | 250/298 (83.9 %) | **26** |
| blind | none | 298 | 0.928 | 0.845 | 283/298 | 233/298 (78.2 %) | **19** |

**This is a mixed result and is reported as mixed.** On mean recovery and on the conjunction rate, arm D
beats the blind arm (0.941/0.860 vs 0.928/0.845; 83.9 % vs 78.2 %). But on the single measure §11.4
promoted as the most robust — poses that lose *every* crystal polar contact — **arm D is worse than
blind: 26 cells against 19**, while arm C is 3. Picking the favourable half of that would be exactly the
selection §11.3 criticises, so both halves are stated.

At the **ligand** level the two arms are indistinguishable: arm D 50/63 vs blind 49/63, b = 3, c = 2,
molecule-level McNemar **p = 1.0000**, cluster-level sign-flip **p = 1.0000** (3 informative clusters).
Strict and resolved-only readings agree (50/63 and 50/62). Ledger `w5.armD-yapi-esit`,
`w5.armD-hucre-polar-kaybi`, `w5.armD-hucre-birlesik`.

**What it means, and it is the most practically useful sentence in this section.** The tether's benefit
is not a property of tethering; it is a property of *the template being right*. With a crystal template
the catastrophic-polar-loss rate is **3/300 — eight times better than blind**. With an automatically
selected, blind-docked template it is **26/298 — no better than blind, marginally worse.** A tether does
not add information; it *propagates* whatever information the reference carries, including its errors,
and a restraint that holds a ligand in the template's wrong orientation is worse than no restraint at
all. **§4.7's withdrawn "significantly harmful" (p = 4.18 × 10⁻⁷) is dead under this criterion too — but
so is any claim of benefit for the automatic pipeline.** The benefit claim requires a verified reference.

### 11.7 What this section changes

| | |
|---|---|
| **Retired** | "the external gap is 36.3 points" as a *structural* claim. It is an RMSD gap (35.2 pt on the full 960, §11.3). The structural gap is 19.4 pt at my threshold and **is not threshold-robust** — it inverts at contact ≥ 1.00. |
| **Kept** | arm C vs blind: 11.1 pt under both criteria, cluster p 0.3125 / 0.3750, not significant either way. Criterion-robust (§11.2). |
| **Promoted** | **polar contact recovery** as the project's primary structural statement (§11.4), replacing the RMSD pass rate as the headline — and §11.4.1 adds the hydrogen-bond **angle** condition, which strengthens it on both datasets (+0.173 → +0.187 external, +0.133 → +0.159 internal) and keeps its sign at 90°, 120° and 150°. **§11.8 then re-measures it on 14 series and one engine: it survives at +0.112 (angle: +0.124), so quote it as a range of +0.11 to +0.19, not one number.** |
| **Unchanged** | everything criterion-independent: the CUDA shared-memory race (§5.8), untethered output byte-identical **to the project's previous generation** across 11 scenarios (a regression check — the reference binary is not pristine upstream; §10 item 9), flag parity, and the code-correctness findings. The project's largest-effect result was found by reading code, not by docking, and no criterion touches it. |
| **Qualified** | the promoted polar-recovery claim is **template-dependent, not tether-dependent** (§11.6). Crystal template: 3/300 catastrophic polar loss, 8× better than blind. Auto-selected blind template: 26/298, no better than blind. A tether propagates its reference's information *and its errors*; the benefit claim requires a verified reference. |
| **Weakened, under both criteria** | the **per-pose** verdict. 15–37 cells per arm change verdict between criteria. "This ligand succeeded" is the least reliable statement this project can make; "90 % of ligands succeeded" is sound. Pointing at one or two outputs *is* a per-pose judgement — which is exactly why the structural view, not the RMSD table, is the right instrument for it. |


### 11.8 The structural criterion on 14 series, one engine: it survives, smaller

§11.2–11.5 measured 9 series on the CUDA poses and the external grid on all three engines. §12 raised the
series count to 14 and §9.5.4 established that mixing engines in one comparison is a confound. So the
structural criterion was recomputed for **all 14 series on the CPU poses** — which already existed, so no
further docking (`data/wave4/vs15/cpu14_fp_*.csv`, `cpu14_hbond_*.csv`; 475 arm C and 490 blind cells,
template excluded from both).

| | 9 series (CUDA) | **14 series (CPU)** |
|---|---|---|
| threshold-free **contact** difference | +0.033 | +0.026 |
| threshold-free **polar** difference | +0.133 | **+0.112** |
| loses *all* crystal polar contacts — arm C / blind | 3/300 · 29/315 | **3/475 · 44/490** |
| threshold-free difference with the **angle** condition | +0.159 | **+0.124** |
| loses all H-bonds (angle ≥ 120°) — arm C / blind | 6/300 · 47/315 | **32/470 · 82/485** *(corrected 25 Nov)* |

**The finding survives and its character is unchanged, but it is smaller.** Polar recovery keeps the
same sign at **every** threshold (gap 12.6–14.0 points across 0.60→1.00), while the contact-count
criterion again peaks at an interior threshold — the same split §11.3 and §11.4 found, reproduced on a
different engine and a larger series set. > **Correction (25 November): the H-bond row's denominators were wrong, and the brief's own question
> answered it.** `01-GEMINI-...md` asked (B4) whether cells whose crystal pose has **no** polar contact
> at all were dropped from the denominator, and which would be right. The audit checked: they were
> **not** dropped. In `cpu14_hbond_armC.csv` and `cpu14_hbond_kor.csv`, **5 cells per arm** have
> `n_crystal_hbonds = 0` and `hbond_recovery = NA` — a pose with no crystal H-bond cannot lose all of
> them, so those cells belong outside the denominator. Corrected: **32/470 (6.81 %)** and
> **82/485 (16.91 %)**, against the published 32/475 (6.74 %) and 82/490 (16.73 %). The numerators are
> unchanged and the contrast moves by less than two tenths of a point, so nothing downstream changes —
> but a denominator that includes cells where the event is impossible is wrong whatever it does to the
> number. The **polar** row above needs no correction: no cell has zero crystal polar contacts, so
> 3/475 and 44/490 stand. Ledger `w7d.hbond-payda`.

The catastrophic-loss contrast is still large: **3 of 475
against 44 of 490 — 0.6 % against 9.0 %**, a 14× ratio.

**Under the angle condition the contrast narrows to 2.5×** (6.7 % against 16.7 %), not the 0-against-69
of the external grid (§11.4.1). Two reasons, both reported: the denominator falls to **1.87** crystal
hydrogen bonds per cell on this set (against 2.62 externally), so recovery is near-binary for many cells;
and the five added series include the two where §13 shows the tether *loses*, which contribute
catastrophic losses to the tethered arm that the 9-series set did not have.

So the §11.4 promotion stands with one number revised: **polar contact recovery is the threshold-robust
structural measure, and the difference is +0.11 to +0.19 depending on series set, engine and whether the
angle condition is applied** — a range, not the single +0.173 the external grid gave. Ledger
`w7.yapi14-polar`, `w7.yapi14-tumkayip`, `w7.yapi14-polar-saglam`, `w7.yapi14-aci`,
`w7.yapi14-aci-payda`.

## 12. Sample size: 9 series → 14, and what that settles

**Why this was the binding limitation.** §5's audit row 1 says it plainly: 63 analogs come from **9
protein series**, the unit of analysis is the series, and with 9 series the sign-flip test's design floor
is 2 × (½)⁹ = **0.0039**. Worse, only **5 of the 9** were informative (four were exact ties), so the
*effective* floor was 2 × (½)⁵ = **0.0625**. At that floor a non-significant result is uninterpretable:
you cannot tell "no effect" from "not enough series". **More ligands do not fix this. More series do.**

**What was available.** The local PLBenchmark copy holds **15 targets**. Nine were measured as internal
clusters; four (`cdk2`, `ptp1b`, `thrombin`, `tyk2`) were measured as an "external" set under a
*different* protocol (union box, `ls | head -8` ligand selection); `cmet` carries only **5 ligands** and
cannot support the protocol (cluster 0 needs 8 members) — it is excluded by capacity, not by choice; and
`hif2a` had never been used. Re-staging the four external targets and adding `hif2a` under the **internal**
protocol gives **14 series**.

**Engine consistency, not assumed but shown.** The GPU is unavailable (§10 item 10), so the new series ran
on CPU. To keep the comparison clean the *whole* analysis uses CPU: `engine_armC_cpu.csv` and
`engine_blind_cpu.csv` for the 9, and the same files for the 5. The CPU measurement reproduces the
canonical CUDA result on the 9 series **exactly** — 57/63 vs 50/63, b = 9, c = 2, cluster p = 0.3125, and
the identical per-series nets (ledger `w6.cpu-cuda-ayni-sonuc`). All **375** new cells are `ok`: no
refusals, no engine errors.

### 12.1 The result

| | series | ligands | arm C | blind | gap | molecule p | **cluster p** | design floor |
|---|---|---|---|---|---|---|---|---|
| **9 (pre-registered)** | 9 | 63 | 57/63 | 50/63 | 11.1 pt | 0.0654 | **0.3125** | 0.0625 |
| 5 new | 5 | 35 | 32/35 | 25/35 | 20.0 pt | 0.0654 | 0.3750 | 0.0625 |
| **combined** | **14** | **98** | **89/98 (90.8 %)** | **75/98 (76.5 %)** | **14.3 pt** | **0.0043** | **0.1055** | **0.0020** |

Per-series nets (arm C wins minus blind wins): `cdk8` +4, `eg5` 0, `mcl1` +2, `p38` +1, `pde2` 0,
**`pfkfb3` −2**, `shp2` +2, `syk` 0, `tnks2` 0, **`hif2a` −2**, `cdk2` +5, `ptp1b` +1, `thrombin` +2,
`tyk2` +1. **10 of 14 informative, 8 of those 10 favouring the tether.**

**The prediction recorded before the measurement held.** `forum/data/wave5/seri14_prediction.md`
(ledger `w6.tahmin-seri14`) predicted S2: *"the combined 14 series will NOT reach p < 0.05"*, reasoning
that the tie rate was high and ~8 informative series with 7 favouring would land near 0.070. The observed
value is **0.1055**. The prediction was right for roughly the right reason — the tie rate fell (10 of 14
informative, not 8) but two series oppose with magnitudes comparable to the small positives.

### 12.2 What this settles, and it is the useful part

**The floor is no longer the limitation.** At 9 series the attainable floor was 0.0625 and the observed
0.3125; non-significance could have meant either "no effect" or "not enough series". At 14 series the
floor is **0.0020** — a factor of 31 below the observed 0.1055. So:

> **There are now enough series, and the comparison still is not significant at the unit the data were
> sampled at.** That is a statement about the effect, not about the sample size.

The reason is visible in the nets: `pfkfb3` (−2) and `hif2a` (−2) oppose with magnitudes as large as most
of the positives. The tether helps on most series and clearly hurts on two; averaged over series that
leaves a 14.3-point gap that a sign-flip test cannot separate from chance.

> **Read §13.4.2 before using these two nets as evidence about the tether.** `pfkfb3`'s −2 is two
> *alignment refusals* — no docking was attempted — and it disappears under
> `--tether_resolve_tol 0.5 --scaffold_strict`, where the series ties the blind arm at 7/7. `hif2a`'s −2
> is two converged, `ok`, wrong poses. Under the recommended configuration the adverse side of this
> comparison is **one series, not two**, which raises the gap to +16.9 pt. ~~and *worsens* the p-value,
> because a sign-flip test counts only informative series.~~ **Corrected 25 November:** the p-value does
> **not** worsen — held at the same 11 series it improves from 0.2656 to 0.1562, and on all 14 from
> 0.1055 to 0.0430. The apparent worsening came from comparing an 11-series row against a 14-series row.
> See the correction box in §13.4.3.

**And the molecule-level p is now the trap it always was.** It falls to **0.0043** — comfortably
"significant" — purely because the ligand count rose from 63 to 98. It treats 98 analogs from 14 series
as 98 independent trials. **Quoting 0.0043 would be the exact error §5's audit row 1 and criterion 6
exist to prevent**, and it is reported here only so that nobody quotes it.

**What to claim.** The honest statement is the one §9.8 already makes, now on 14 series instead of 9:
tethering with a crystal template reaches **90.8 % against a blind baseline's 76.5 %**, a **14.3-point**
gap that is **consistent in direction on 8 of the 10 informative series and reversed on 2**, and **not
statistically significant at the series level (p = 0.1055)** with a design floor that no longer limits it.

### 12.3 Two things that must travel with these numbers

1. **The four re-staged targets were measured twice, under different protocols, and the two measurements
   are not interchangeable.** §9.7's external grid used a union box, per-ligand docking and `ls | head -8`
   selection; §12 uses the tight box and cluster-0 membership. The ligand sets overlap **22 of 28** in
   total but very unevenly: `thrombin` and `tyk2` **7/7**, `cdk2` 6/7, and **`ptp1b` only 2/7** — on
   ptp1b the two measurements share two ligands out of seven (ledger `w6.ligand-ortusme`,
   `w6.ptp1b-ortusme-az`). §9.7's numbers are **not withdrawn**; they measure a different configuration
   of a partly different ligand set, and §12's numbers do not supersede them.
2. **The 9-series analysis stays the primary one.** It was the pre-registered analysis; §12 is an
   extension that folds in targets previously held out, and that is stated rather than quietly absorbed.
   The 9-series numbers are unchanged by the extension (57/63 vs 50/63, p = 0.3125).

Ledger `w6.seri14-birlesik`, `w6.seri14-yeni5`, `w6.seri14-9-degismedi`, `w6.seri14-ters-iki`,
`w6.seri14-taban-artik-baglayici-degil`, `w6.cpu-cuda-ayni-sonuc`, `w6.tahmin-seri14` — all PASS.
## 13. The effect is not one number: it varies by series, and most of that variation is headroom

> ### Retraction (25 November): §13.1's two headline correlations are coupling artifacts
>
> **An external audit (Gemini 4 Neon, xhigh; brief and report in `forum/audit-w5/`) refuted the
> central inference of this section, and I reproduced the refutation from the primary data before
> accepting it.** The numbers below are arithmetically correct. The inference drawn from them is not.
>
> The tool correlated **blind accuracy** `B` against the tether's **net** gain, where
> `net = C − B` by construction (`why_inverted.py:95`: `#(C∧¬B) − #(B∧¬C)` reduces exactly to
> `C − B`). Correlating `X` against `Y − X` is negative by construction, and the permutation test
> shuffled `net` against `B` as if the two were independent — which they cannot be, because `net`
> is built from `B`.
>
> | | published | correct null (permute `C`, recompute `net`) |
> |---|---|---|
> | ρ(blind accuracy, net) | **−0.886**, p = **0.0001** | expected ρ = **−0.875**, two-sided p = **0.874** |
> | ρ(blind dispersion, dispersion ratio) | **+0.974**, p = **0.0000** | expected ρ = **+0.944**, p = **0.100** |
> | ρ(blind accuracy, arm C accuracy) — *direct, uncoupled* | not published | **+0.047** |
> | ρ(blind dispersion, arm C dispersion) — *direct, uncoupled* | not published | **+0.090** |
>
> **The observed correlation is what coupling alone predicts.** There is no relationship between the
> two arms across series once the shared term is removed.
>
> **The simplest way to see it is a ceiling.** Five of the fourteen series score 7/7 in the blind arm,
> so a positive net is *arithmetically impossible* for them; the largest net a series can have is
> `7 − B`, and ρ(B, 7 − B) = **−1.000 by construction, with no data involved**. Normalising the net by
> the headroom actually available leaves nothing: ρ(blind accuracy, net/(7 − B)) = **+0.250** over the
> nine series with headroom, against a coupled-null expectation of **−0.154** and two-sided
> **p = 0.318**.
>
> **What this retracts:** the claim that the tether's benefit is *explained or predicted* by blind
> difficulty, and both p-values. Hypothesis (a) did not "survive a contest" — it was guaranteed to win
> it, and the comparison against (b) and (c) was not a fair test.
>
> **What survives:** §13.2's per-series table, which is description, not inference; and §13.3's
> operating rule, in the restated form given there.
>
> ### Second correction, same day: the first version of this box was also wrong, twice
>
> A second audit (**Gemini 4 Carbon, high**, `forum/audit-w5/out/codex/BULGULAR.md` §G1) was asked to
> check these corrections, and found two defects in them. Both are confirmed by independent
> recomputation (`forum/bin/denetim_w7d.py`, ledger `w7d.e1-tavan-artifakti-d`).
>
> **(i) Two of the p-values in the first version were computed wrongly, one of them by repeating the
> exact error this box diagnoses.** The first version printed p = 0.447 for the main test, from
> `|r| ≥ |obs|` — a criterion centred on zero, while the entire null distribution lies in
> [−0.98, −0.72]. That is a **one-sided** tail, not a two-sided p; the two-sided value around the null's
> own centre is **0.874**. And the headroom test shuffled `net/(7 − B)` directly against `B` — but that
> ratio *contains* `B` in its denominator, so it is coupled in exactly the way the box is about. The
> correct null permutes `C` and recomputes the ratio, giving expectation **−0.154** and two-sided
> **p = 0.318** in place of the published 0.526. **Neither correction changes a verdict** — every
> version says "no signal" — but the ninth instance of this project's commonest bug class occurred
> inside the script written to verify the diagnosis of that class.
>
> **(ii) "(b) and (c) are null results that coupling cannot manufacture" is wrong, and (c) is not
> refuted.** Coupling does not only manufacture correlations; it also **suppresses** them. Correlating
> an external predictor `Z` against `C − B` instead of `C` adds a high-variance independent term
> (`−B`, whose variance is 4.2× that of `C`) to the target, which drags any real association toward
> zero — attenuation bias. Looked at directly:
>
> | predictor | ρ vs net *(as published)* | ρ vs **arm C dispersion** *(direct)* |
> |---|---|---|
> | worst alignment RMSD | −0.052 (p = 0.86) | **−0.776, p < 0.01** |
> | core fraction | −0.128 (p = 0.66) | −0.486, p = 0.080 |
>
> So **alignment quality does relate to the outcome** — strongly, to how reproducible the tethered pose
> is — and the series-level net hid it. At ligand level it was never hidden: `cdk8/lig_21` carries the
> worst alignment residual in the set (0.5583 Å) and is refused on 5 of 5 seeds until
> `--scaffold_strict` is given (§9.6.2). **Corrected statement:** the coupled analysis supports
> *none* of the three hypotheses, in either direction. It cannot establish (a) and it cannot refute
> (b) or (c). What §13.1 is entitled to say is that **its chosen target variable was the wrong one**,
> and that on the right target one of the rejected predictors comes back.
>
> **(iii) The paired dispersion result is §9.5.3/§9.5.4, not §12.** The first version of this box said
> "§12's paired dispersion result is not affected"; §12 contains no dispersion result — it is the
> 14-series accuracy comparison at p = 0.1055. The paired dispersion result lives in §9.5.3 (9 series,
> CUDA, p = 0.0117) and §9.5.4 (14 series, CPU, 4.10×, p = 0.0090). **Both are genuinely unaffected:**
> a sign-flip test on within-series differences `d_blind − d_armC` tests symmetry under
> `H₀: blind ≝ armC` and involves no `X`-against-`Y − X` correlation at all.
>
> Reproduction: `forum/audit-w5/out/gemini/BULGULAR.md` §E1 and
> `forum/audit-w5/out/codex/BULGULAR.md` §G1, with my own independent checks in ledger
> `w7d.e1-tavan-artifakti` and `w7d.e1-tavan-artifakti-d`.


§12 ended with a 14.3-point gap at cluster-level p = 0.1055 and the observation that **8 of 10
informative series favour the tether and 2 oppose**. §12.3 said the most informative next question was
no longer "is the average significant?" but **"which series does it help, and why do `pfkfb3` and
`hif2a` go the other way?"** That question is answerable from data already on disk, with no further
docking (`forum/bin/why_inverted.py`).

### 13.1 The three candidate explanations, and which one survives

Three mechanisms could make the tether useless or harmful on a series: **(a)** blind docking already
solves it, so the restraint can only add noise; **(b)** the rigid core is a small fraction of the ligand,
so the tether holds too little; **(c)** the template's scaffold aligns badly, so the reference is in the
wrong place. All three are measurable per series.

The grouping below is the tool's own criterion — **net < 0 *or* dispersion ratio < 1**, i.e. worse on
accuracy *or* worse on reproducibility. It is **not** "series where the tether loses ligands": only
`pfkfb3` and `hif2a` have a negative net. `shp2` gains two ligands and is in the group solely because its
dispersion ratio is 0.90×, and `eg5` is flat on accuracy at 0.82×. An earlier version of this table
labelled the row "series where the tether loses", which overstated the adverse group by a factor of two.

| | n | core fraction | blind accuracy | **blind dispersion** | worst alignment RMSD |
|---|---|---|---|---|---|
| series where the tether is worse on **either** axis (`eg5`, `hif2a`, `pfkfb3`, `shp2`) | 4 | 0.48 | 85.7 % | **0.0380 Å** | 0.0593 Å |
| series where it **wins** | 10 | 0.50 | 72.9 % | **0.3239 Å** | 0.0846 Å |

Core fraction is **identical** (0.48 against 0.50) and alignment quality is comparable, while blind
dispersion differs by **8.5×**. Rank correlations across all 14 series, with permutation p-values at the
**series** level (fixed seed, 20 000 shuffles) rather than a parametric test:

| explanatory variable | ρ vs the tether's per-series net | permutation p |
|---|---|---|
| **blind accuracy rate** | **−0.886** | **0.0001** |
| blind dispersion | +0.651 | 0.0120 |
| core fraction | −0.128 | 0.6618 |
| worst alignment RMSD | −0.052 | 0.8590 |

> **This whole table is withdrawn** (see the retraction box above). `net = C − B`, so the first row is
> `X` against `Y − X`: under a null that permutes `C` instead of `net`, the *expected* ρ is −0.875 and
> the observed −0.886 gives a two-sided p of **0.874**. The two apparently-null rows (core fraction,
> alignment) are **not** safe either: the same coupling attenuates real associations toward zero, and
> alignment quality turns out to predict arm C's *dispersion* at ρ = −0.776, p < 0.01. No row here
> supports a conclusion in either direction.


| explanatory variable | ρ vs the dispersion ratio (blind / tethered) | permutation p |
|---|---|---|
| **blind dispersion** | **+0.974** | **0.0000** |
| blind accuracy rate | −0.508 | 0.0618 |
| core fraction | +0.011 | 0.9754 |

> **Withdrawn for the same reason.** The dispersion ratio is `d_blind / d_armC`, so the first row is
> `X` against `X / Y`: expected ρ = +0.944 under the correct null, observed +0.974, p = 0.100. Direct
> ρ(d_blind, d_armC) = **+0.090**.


**Corrected reading (revised twice on 25 November — see the second-correction section of the box
above).** **None of the three hypotheses is settled by this table.** (a) could not lose: the target
variable `net = C − B` is coupled to the predictor. (b) and (c) could not fairly win: the same coupling
adds a high-variance `−B` term that drags any real association toward zero, and when (c) is tested
against the right target it comes back — ρ(worst alignment RMSD, arm C dispersion) = **−0.776, p < 0.01**
— while at ligand level it was never in doubt (`cdk8/lig_21`, the worst alignment residual in the set,
is refused on 5/5 seeds until `--scaffold_strict`, §9.6.2).

What the data do show is that a series at 7/7 blind has no room to gain and can only lose, which is
arithmetic, not a mechanism; and once the available headroom is divided out, nothing is left
(ρ = +0.250 against a coupled-null expectation of −0.154, two-sided p = 0.318). The honest statement is
**"the tether helps where there is room to help"**, which is useful operationally and empty as an
explanation. Ledger: **`w7.neden-kor-dogruluk`, `w7.neden-dagilim-orani`, `w7.neden-cekirdek-degil` and
`w7.neden-hizalama-degil` are all withdrawn** — the first two for claiming an effect that is coupling,
the last two for claiming a refutation the same coupling could not support. Superseded by
`w7d.e1-tavan-artifakti` and `w7d.e1-tavan-artifakti-d`.

### 13.2 The two regimes, by series

| series | core frac | arm C | blind | net | dispersion ratio |
|---|---|---|---|---|---|
| `cdk2` | 0.62 | 100.0 % | **28.6 %** | **+5** | 6.9× |
| `cdk8` | 0.46 | 85.7 % | **28.6 %** | **+4** | 7.8× |
| `mcl1` | 0.39 | 85.7 % | 57.1 % | +2 | 3.4× |
| `shp2` | 0.54 | 100.0 % | 71.4 % | +2 | 0.90× |
| `thrombin` | 0.22 | 100.0 % | 71.4 % | +2 | 9.4× |
| `p38` · `ptp1b` · `tyk2` | 0.36–0.61 | 85.7–100 % | 71.4–85.7 % | +1 | 2.3–18.7× |
| `pde2` · `syk` · `tnks2` · `eg5` | 0.27–0.73 | 71.4–100 % | 71.4–100 % | 0 | 0.82–2.2× |
| **`pfkfb3`** † | 0.90 | 71.4 % | **100.0 %** | **−2** | 1.1× |
| **`hif2a`** | 0.23 | 71.4 % | **100.0 %** | **−2** | **0.24×** |

† `pfkfb3`'s −2 is two alignment refusals, not two bad dockings, and it vanishes under the recommended
knobs — see §13.4.2.

The pattern reads straight off the table. **Where blind docking fails (`cdk2`, `cdk8` at 28.6 %) the
tether rescues the series.** Where blind already succeeds on every ligand (`pfkfb3`, `hif2a` at 100 %)
the tether has nothing to add and **loses two ligands**. `hif2a` is the clearest case of a pure cost: its
blind arm is accurate (100 %) *and* the most reproducible in the whole set (0.0288 Å), and the tethered
arm is **4× less reproducible** there (0.1227 Å, ratio 0.24×). `pfkfb3` has the *largest* core fraction in
the set (0.90) and still loses — which is the clearest single refutation of hypothesis (b).

### 13.3 What this changes about what the project claims

**The question "does tethering improve docking accuracy?" has no single answer, and §12's
non-significance is explained rather than merely reported.** The 14.3-point average is the average of two
opposite regimes; a sign-flip test over series that mixes them cannot be significant, and making the
sample larger would not change that — it would add more of both regimes.

The claim worth making is conditional. **Its original form was withdrawn on 25 November** — it was
stated as a correlation with a p-value, and that correlation is a coupling artifact (see the retraction
box at the head of §13). What is left is weaker, and honest:

> **Tethering to a verified reference can only help where blind docking leaves room to help, and it
> can hurt where blind docking already succeeds.** Five of the fourteen series score 7/7 blind, so a
> gain there is arithmetically impossible; the two series that lose accuracy are both in that group.
> On the two series where the blind arm manages 2/7, the tether reaches 7/7 and 6/7. The *size* of the
> benefit is not predicted by blind difficulty beyond this ceiling: dividing the net by the headroom
> actually available gives **ρ = +0.250, p = 0.526**.

~~Across 14 congeneric series the per-series benefit correlates with blind failure at ρ = −0.886
(p = 0.0001), and with blind irreproducibility at ρ = +0.974 (p < 0.0001).~~ **Withdrawn**: both are
`X` against a function of `X`.

Three practical consequences:

1. **Screen before tethering.** A cheap blind run on a handful of series members tells you whether
   there is anything to gain. This consequence **survives the retraction** — but note what it now rests
   on: it is close to a tautology (a series already at 7/7 cannot be improved), not a discovered
   relationship. It is still the right thing to do operationally, and it still comes free with the data
   you have to collect anyway; it is simply not evidence for a mechanism.
2. **Averaging over targets hides the effect.** Reporting one pooled accuracy number for a method whose
   effect is regime-dependent is the same category of error as reporting one pooled p-value over 9 series
   (criterion 6) — it answers a question nobody asked.
3. **It explains §11.6 too.** Arm D (automatic template) was indistinguishable from blind at the ligand
   level. Under this reading that is expected: the automatic pipeline's reference comes from a blind
   pose, so it inherits whatever the blind search got right or wrong rather than supplying independent
   information.

**What this does not say.** It does not say the tether is useless — on `cdk2` and `cdk8` it turns a
28.6 % blind arm into 100 % and 85.7 %. It does not establish a threshold for "blind is good enough":
14 series with **two** series losing accuracy (four worse on either axis) is too few to place one. And the correlations that once supported it are
**withdrawn as coupling artifacts** (retraction box, head of §13) — so this section no longer offers any
statistical support for a mechanism, only the arithmetic of headroom plus the per-series description in
§13.2. The restraint-strength sweep in §13.4–§13.6 is where the mechanism is actually tested, and it is
tested there without reference to these correlations.

### 13.4 The mechanism test: the restraint's *strength* explains almost none of it

§13.3 was explicit that the correlations are associations and that the plausible mechanism — *a
restraint cannot improve a search that already converges, and its force adds a little motion* — "is not
tested here". It is tested here. The restraint stiffness `--tether_k` was swept over
k ∈ {1, 5 (shipped default), 10, 20} on six series, three from each regime, five seeds, seven analogs:
**840 cells, every one `ok`**, with the knobs fixed at `--tether_resolve_tol 0.5 --scaffold_strict` so
that no cell is lost to an alignment refusal. Four predictions were pinned before the measurement
(`forum/data/wave5/ksweep_prediction.md`, ledger `w7.tahmin-ksweep`).

| series | regime | blind | k=1 | k=5 | k=10 | k=20 |
|---|---|---|---|---|---|---|
| `cdk2` | wins | **2/7** | **7/7** | 7/7 | 7/7 | 7/7 |
| `cdk8` | wins | **2/7** | **7/7** | 7/7 | 7/7 | 7/7 |
| `shp2` | neutral | 5/7 | 6/7 | 7/7 | 7/7 | 7/7 |
| `eg5` | neutral | 5/7 | 5/7 | 5/7 | 5/7 | 5/7 |
| `pfkfb3` | "loses" | 7/7 | 7/7 | 7/7 | 7/7 | 7/7 |
| `hif2a` | loses | 7/7 | **6/7** | 5/7 | 5/7 | 5/7 |

**K1 (lower k helps the losing series): partly held.** `hif2a` goes 6/7 → 5/7 as k rises from 1 to 20,
the predicted direction. `pfkfb3` shows no direction at all — for a reason given below.

**K2 (lower k removes the benefit in the winning series): did not hold.** `cdk2` and `cdk8` are
**7/7 at every k, including the weakest tested**, against a blind arm of 2/7. Weakening the restraint
twenty-fold removed none of a +5 ligand effect.

**K3 (the best k differs by regime): undecidable on this data.** Accuracy varies with k in only two of
the six series; in the other four every k gives the same count, so "best k" there is whatever the sorting
function happens to return first, not a measurement.

**K4 (stiffer restraint ⇒ more reproducible): did not hold, in any series.** The seed-to-seed RMSD
spread is non-monotone in k in **6 of 6** series (`hif2a`, for instance, runs 0.274 → 0.216 → 0.015 →
0.158 Å). The prediction document named this as a refutation condition for the premise that the
restraint mainly suppresses motion. (The spread used here is a coarse proxy — max − min of five seeds'
whole-molecule RMSD — not §9.5.3's pairwise core RMSD.)

Ledger: `w7.ksweep-kazanan-k1`, `w7.ksweep-hif2a-k`, `w7.ksweep-yayilim-monoton-degil`,
`w7.ksweep-kapsam`.

#### 13.4.1 Why K2's failure does not yet decide the mechanism

The prediction assumed k=1 is a *weak* restraint. It is not. The penalty is k·(d − tol)², so a ligand
atom 2 Å outside the tolerance pays **4k kcal/mol** — at k=1 that is 4 kcal/mol, about half a typical
binding energy. Two explanations remain and this sweep cannot separate them:

- **(A) the scale assumption was wrong** — the benefit saturates at or below k=1, and the mechanism
  story stands;
- **(B) the benefit is not coming from the restraint at all** — the preparation pipeline carries it.

The prediction document named (B) in advance as the refutation reading. The deciding run is
`--tether_k 0`: the source skips the restraint entirely at zero stiffness
(`src/lib/tether.cpp:9`, `if (… || t.k <= 0) continue;`; only `k < 0` is rejected, at
`src/lib/vina.cpp:849`), while resolution — which is k-independent — still happens. Arm C at k=0 and
the blind arm then differ in exactly **one** respect: the ligand PDBQT is built from the aligned mol2.
And the alignment is a pure rigid-body transform applied to every analog atom
(`src/lib/prepare_tether.cpp:235`, Kabsch), so internal geometry is untouched and Vina randomises
position, orientation and torsions anyway. If (A) is right, k=0 collapses to the blind result; if k=0
still returns 7/7, the effect attributed to the tether is not the tether's. Predictions K5–K8 were pinned
before the measurement (`forum/data/wave5/ksweep_lowk_prediction.md`, ledger `w7.tahmin-ksweep-lowk`).
**The answer is in §13.5.**

#### 13.4.2 One of §13.2's two losing series is an artifact of the default tolerance

> **CORRECTION (26 November): so is the other one, and this subsection's conclusion is withdrawn.**
> The table below ends at "`hif2a` only (2 ligands)" for a genuine docking failure. Those two cells
> are `status=ok` and converged, which is why they were read as real — but they were docked against
> **anchors that contradict the crystal pose**. `hif2a`'s rigid core is a bare benzene ring; the 24
> scaffold matches are indistinguishable to 1e-4 Å, and the shipped alignment rule picked a 180°-rotated
> one for `lig_156` and `lig_167`, putting each anchored atom one benzene diameter (2.78–2.85 Å) from
> where the crystal puts it. The restraint then pulled the ligand away from the answer: the published
> k=5 logs show `nviol 6` and penalty 47–72 kcal/mol on exactly those two cells and 0.000 on the other
> five. With the symmetry gate (§10 row 20) the same recipe returns RMSD 0.374–0.481 Å at **0 violations**
> on 10/10 cells. **So the count of series that genuinely lose accuracy is 0 of 14, not 1**, and the
> distinction this subsection draws — *not measured* vs *measured badly* — needs a third category it did
> not have: **measured correctly against a wrong reference**. That is the worst of the three, because
> both of the others announce themselves and this one reports `[ok]`.

`pfkfb3`'s −2 is **not two bad dockings**. Both lost ligands are `skipped_unresolved` — the resolution
tolerance could not reach a ligand atom, so **no docking was attempted** — and under
`--tether_resolve_tol 0.5 --scaffold_strict` both resolve and succeed (0.379 Å and 0.695 Å, 5/5 seeds),
giving 7/7 and tying the blind arm. `hif2a`'s −2 is the opposite: both cells are `status=ok`, converged,
and simply wrong (RMSD > 2 Å). This is criterion C-1 applied to a regime label — *not measured* is not
*measured badly*.

Across all 14 series, counting the two kinds of loss separately:

| | series |
|---|---|
| loses ligands to a genuine docking failure | **`hif2a` only (2 ligands)** |
| loses ligands only to an alignment refusal | `pfkfb3` (2 ligands, both recovered by the knobs) |
| worse reproducibility while gaining accuracy | `shp2` (0.90×), `eg5` (0.82×, flat accuracy) |
| no loss of either kind | the remaining 10 |

So the adverse regime, read strictly on accuracy, is **one series out of fourteen**. ~~§13's
correlation ρ = −0.886 was computed with `pfkfb3` carrying a −2 that belongs to the resolver.~~ That
sentence is **moot as of 25 November**: the correlation itself is withdrawn as a coupling artifact
(retraction box, head of §13), so there is no ρ left for `pfkfb3` to distort. What this subsection
establishes stands on its own and is now the stronger statement: **the losing side of the two-regime
story rests on a single series**, `hif2a`, and §13.3's refusal to place a "blind is good enough"
threshold is more firmly warranted, not less.
Ledger: `w7.pfkfb3-red-artifakti`, `w7.hif2a-gercek-kayip`, `w7.tek-gercek-kaybeden`.

#### 13.4.3 The recommended configuration raises the effect and weakens the test

Re-running the series-level comparison with the knobs on, where that data exists (11 of 14 series; the
statistic is the project's exact sign-flip permutation test over per-series nets, cross-validated to
reproduce §12's published p to four decimals):

| configuration | series | arm C | blind | gap | cluster p | design floor | informative |
|---|---|---|---|---|---|---|---|
| shipped defaults | 14 | 89/98 (90.8 %) | 75/98 (76.5 %) | +14.3 pt | 0.1055 | 0.0020 | 10 |
| shipped defaults, **same 11 series** *(added 25 Nov — the row this comparison was missing)* | 11 | 69/77 (89.6 %) | 59/77 (76.6 %) | +13.0 pt | **0.2656** | 0.0156 | 7 |
| recommended knobs, 11 series measured | 11 | 72/77 (93.5 %) | 59/77 (76.6 %) | +16.9 pt | 0.1562 | 0.0312 | 6 |
| **recommended knobs, all 14** | **14** | **92/98 (93.9 %)** | 75/98 (76.5 %) | **+17.3 pt** | **0.0430** | 0.0039 | 9 |

Read the middle row first, because it is counter-intuitive and it is why the third row needed its own
run. With three series missing, the gap grows and the p-value gets **worse**.

> **Correction (25 November): the explanation printed here was wrong, and the external audit caught it.**
> It read: *"a sign-flip test counts only informative (net ≠ 0) series, and recovering `pfkfb3`'s two
> refused ligands turns an adverse informative series into a tie, while the missing three raise the
> floor."* The first clause is **withdrawn.** Held at a fixed series set, turning the knobs on
> **improves** the p-value — 14 series: 0.1055 → **0.0430**; 11 series: 0.2656 → **0.1562**. Recovering
> `pfkfb3` does not cost anything statistically.
>
> The middle row looks worse than the first only because the two rows have **different series counts**,
> which is a confound in the comparison and not a property of the test: the 11-series default
> configuration gives **p = 0.2656**, and that — not 0.1055 — is the number 0.1562 should be read
> against. So the honest reading of the middle row is the opposite of what was written: **on the same
> 11 series the knobs improve the p-value, from 0.2656 to 0.1562**, and it is still not significant
> because 11 series with 6 informative has a floor of 0.0312. Nothing about ties is doing any work here.
> Ledger `w7d.e2-sabit-seride-iyilesiyor`.

Quoting a 14-series number by mixing the two configurations would have been a confound, so `ptp1b`,
`thrombin` and `tyk2` were run under the recommended configuration with the arithmetic pinned in advance
(`forum/data/wave5/onerilen14_prediction.md`, ledger `w7.tahmin-onerilen14`).

**All three pre-registered predictions held exactly.** S7: the three series are **unchanged** by the
knobs (6/7, 7/7, 7/7, identical to their default-configuration counts), which is what §9.6.4's
"no measurable cost" finding predicted for series that never refused — now confirmed on three series
outside the nine it was measured on. S8: the combined result is **92/98 vs 75/98, +17.3 pt, 9
informative series, p = 0.0430, floor 0.0039** — the predicted value to four decimals. S9: this is the
first **accuracy** result in this project to fall below 0.05 at the series level (§9.5.3's p = 0.0117 is
a *reproducibility* result).

> **How to quote this, and how not to.** The honest form is: *with both knobs on, 14 protein series,
> one configuration, one engine — arm C 93.9 % vs blind 76.5 %, 8 of 9 informative series favouring the
> tether and 1 opposing, nominal sign-flip p = 0.043 at a design floor of 0.0039, no multiplicity
> correction applied.* It is **eleven times the floor**, so unlike every earlier cluster-level number it
> is not a statement about the sample. But it is nominal: this project ran dozens of comparisons and
> §4's audit row applies a corrected α of **0.00625** to a family, which 0.043 does not clear. It is
> also not the shipped behaviour — the shipped defaults give the first row, p = 0.1055. Nothing here
> licenses "tethering significantly improves docking accuracy" as an unqualified claim.

Ledger: `w7.s7-uc-seri-degismedi`, `w7.onerilen14-isaret`, `w7.onerilen14-kapsam` (105 new cells, all
`ok`). The middle row stays reproducible too — `EXCL=ptp1b,thrombin,tyk2 python3 -I
forum/bin/onerilen_tablo.py`, ledger `w7.onerilen11-isaret-excl` — because a published row that cannot
be recomputed is not a measurement.

#### 13.4.4 Disclosure: the analysis tool reported the opposite

The first run of `forum/bin/ksweep_table.py` printed **TUTTU** ("held") for K1, K2 and K3. Its direction
test was written `>= 0`, so "did not change" satisfied a prediction that said "decreases"; K3 passed
because `max()` breaks ties by order. Had it not been checked against the raw table by hand, this
section would have claimed the mechanism was confirmed — every number correct, the conclusion invented.
This is the fourth time in this project that a prediction-test guard was written wrong, and the second
time after the root cause ("I rewrote the guard logic in each tool") was already written down. The guard
now lives in one place, `forum/bin/predtest.py`, with seven behaviours tested in both directions
(`w7.predtest-korumasi`).

**And writing that sentence produced a fifth instance.** The first fix wired only `ksweep_table.py` to
the shared helper, so the root cause was still half in place; the other two prediction tools kept their
own copies. Wiring all three (`w7.predtest-uc-arac`, verdicts byte-identical before and after) then
exposed something worse: the helper's empty-set check runs off a `kumeler` argument, and **none of the
ten call sites passed it** — a guarantee that existed and was never armed. Arming it found a live
vacuous pass in `armC_knobs_table.py`, a tool item 17 had already declared fixed: prediction S6's
condition is `not any(cost[c] for c in cfgs)` and its own sufficiency gate is
`all(… for c in cfgs)`, so on an empty CSV both are vacuously true and **S6 printed "held" on zero
data** (confirmed empirically: S1–S5 correctly say "not measured", S6 said "held"; now 6 of 6 say "not
measured", `w7.bos-csv-korumasi`). Item 17's fix had added explicit thresholds to S1–S5 and missed that
S6's threshold *was* the vacuous `all()`. One call site was left deliberately unarmed and the reason is
written down: in prediction S5 an empty set is the predicted outcome, not a vacuity. **Whether an empty
set is vacuity or the result itself is a separate judgement for every prediction** — which is why a
shared helper reduces this class of error without eliminating it. `forum/KAPANIS-W6-EK.md`, items 18-20. Registering that claim
surfaced a latent bug in `forum/bin/verify` as well: `read` consumes one line, so a claim whose command
contained a newline was judged on a **truncated command** with its file pin silently dropped — an audit
showed it was the only such claim among 307, so no past verdict was affected. Both are written up in
`forum/KAPANIS-W6-EK.md`, items 18 and 19.

### 13.5 The deciding run: the benefit is the restraint's, and it saturates 50× below the shipped default

With the stiffness switched off (`--tether_k 0`), arm C is **indistinguishable from blind docking on
every series measured** — 210 cells, all `ok`:

| series | blind | arm C at k=0 | net |
|---|---|---|---|
| `cdk2` | 2/7 | **1/7** | −1 |
| `cdk8` | 2/7 | **2/7** | 0 |
| `eg5` | 5/7 | 5/7 | 0 |
| `hif2a` | 7/7 | **7/7** | 0 |
| `pfkfb3` | 7/7 | 7/7 | 0 |
| `shp2` | 5/7 | 5/7 | 0 |
| **total** | **28** | **27** | **−1** |

**K5 held** (`cdk2` and `cdk8` fall back to the blind arm from 7/7), **K7 held** (`hif2a`'s −2 is gone
at k=0: the harm is the restraint's too), and **K8 held** (|27 − 28| = 1 against a tolerance of 2).
Ledger: `w7.k5-kazanan-kore-doner`, `w7.k7-hif2a-zarar-yok`, `w7.k8-k0-kor-ayirt-edilemez`.

**What this settles.** §13.4.1 named two live explanations and a refutation condition: *if k=0 still
returned 7/7, the effect attributed to the tether would not be the tether's and the attribution would
have to be withdrawn.* It did not. Explanation (B) — that the preparation pipeline carries the benefit —
is **refuted**, and the whole arm C effect is attributable to the restraint. This is the one place in
this project where a pre-registered refutation condition could have forced a retraction of the central
attribution and did not fire.

> **Two qualifications on "no-op", from the 25 November code audit (§E1).** Both are about what k=0
> does and does not switch off, and the second changes how a *per-ligand* comparison should be read.
>
> **(1) k=0 is a no-op for energy and forces, not for pose ranking.** `src/lib/tether.cpp:9` skips any
> restraint with `t.k <= 0`, so the potential and its gradient are exactly zero — that part of the claim
> is confirmed by reading the code. But `Vina::add_tether` still *registers* the restraint, so
> `model::has_tethers()` stays **true**, and `vina.cpp:991-992` then lets the pose-reordering path run.
> With `--tether_rank deviation` or `filtered`, `--tether_k 0` therefore **does** change which pose is
> reported first, even though no energy changed. The runs above used the shipped default
> `--tether_rank clean`, which returns early at that same line, so **nothing in this section is
> affected** — but "k=0 is a complete no-op" is too strong as a general statement and is narrowed here.
>
> **(2) "Same seed" does not mean "same starting pose" across the two arms.** `conf.h:105` sets the
> initial orientation to `random_orientation(generator)`, an absolute quaternion applied to the ligand's
> coordinates *as stored in its PDBQT root frame*. Arm C's input has been Kabsch-rotated by
> `prepare_tether` before Meeko writes it, so its local frame differs from the blind arm's. The same RNG
> draw therefore lands the molecule in a **different global orientation** in the two arms, and at finite
> `--exhaustiveness` the two searches explore different basins. The totals above (27 vs 28 over six
> series × seven analogs × five seeds) are unaffected — that is the comparison the test was designed
> around — but a **single-cell** comparison between arm C at k=0 and the blind arm is not a controlled
> A/B at fixed starting pose, and should not be read as one. The auditor's example is `cdk2/lig_1oiu`,
> 4/5 blind against 1/5 at k=0; on this reading that difference is search-trajectory noise, not a
> residual effect of a switched-off restraint.

**And the dose-response curve has a shape nobody predicted.** Adding k=0, 0.1, 0.25, 0.5 to the earlier
sweep gives eight points:

| series | blind | k=0 | k=0.1 | k=0.25 | k=0.5 | k=1 | k=5 | k=10 | k=20 |
|---|---|---|---|---|---|---|---|---|---|
| `cdk2` | 2/7 | **1/7** | 7/7 | 7/7 | 7/7 | 7/7 | 7/7 | 7/7 | 7/7 |
| `hif2a` | 7/7 | 7/7 | 7/7 | 7/7 | 7/7 | **6/7** | 5/7 | 5/7 | 5/7 |

`cdk2`'s median RMSD goes **5.456 Å → 1.101 Å** between k=0 and k=0.1 and then moves by 0.003 Å over
the remaining two orders of magnitude. So the entire +5 ligand effect appears at a restraint **fifty
times weaker than the shipped default of 5**, and is fully saturated there. `hif2a`'s harm runs the
other way: nothing up to k=0.5, then −1 at k=1 and −2 from k=5 on.

That is why K2 failed in the first sweep without the mechanism being wrong: k ∈ {1…20} is entirely
inside the plateau. **The informative range was below the smallest value tested**, and the first sweep
could not have found it. Whether the two series' opposite optima leave room for one recommended `k` is
a separate, decision-relevant question, pinned as K9a–K9c before the remaining cells were measured
(`forum/data/wave5/ksweep_k3_prediction.md`, ledger `w7.tahmin-k9`) — and pinned in the direction where
being **wrong** is the better practical outcome.

### 13.6 The full eight-point curve: there is no single best `--tether_k`

> ### ⚠ WITHDRAWN (26 November, evening) — this section's headline does not survive the row 20 fix
>
> "There is no single best `--tether_k`" rested, after the "four different optima" wording was
> withdrawn, on the maximising **sets** being disjoint: `hif2a` tolerating only k <= 0.5 against
> `shp2` needing k >= 5. `hif2a`'s half of that was docked on 25 November, **before** the symmetry
> gate went into `prepare_tether.cpp` at 23:47 the same day, and the gate changes exactly two
> alignments in this entire study -- both of them `hif2a` (`lig_156`, `lig_167`), each with anchors
> ~2.8 A from their own atoms. A wrong anchor's penalty grows with `k`, so those two cells
> manufactured a dose-response.
>
> Re-run with the corrected prep (280 runs, `--cpu 8`, `forum/bin/w10_hif2a_ksweep.sh`), **`hif2a`
> is 7/7 at every k from 0 to 20**, the six series' maximising sets intersect in **{5, 10, 20}**
> where this section reported the empty set, and that intersection contains the shipped default.
> **"The harm begins at k ~ 1" goes with it:** no series in the sweep now loses accuracy at any k.
> What stands is below and unchanged: the benefit is the restraint's (`cdk2` 1/7 -> 7/7, `cdk8`
> 2/7 -> 7/7 once k > 0) and it saturates early for those two while `shp2` needs k >= 5. Details,
> limits and the internal control: **row 25**.

1 680 cells, every one `ok`, six series × eight stiffnesses × five seeds:

| series | regime | blind | k=0 | k=0.1 | k=0.25 | k=0.5 | k=1 | k=5 | k=10 | k=20 |
|---|---|---|---|---|---|---|---|---|---|---|
| `cdk2` | wins | 2/7 | **1/7** | 7/7 | 7/7 | 7/7 | 7/7 | 7/7 | 7/7 | 7/7 |
| `cdk8` | wins | 2/7 | **2/7** | 6/7 | 7/7 | 7/7 | 7/7 | 7/7 | 7/7 | 7/7 |
| `shp2` | neutral | 5/7 | 5/7 | 5/7 | 5/7 | 5/7 | 6/7 | **7/7** | 7/7 | 7/7 |
| `eg5` | neutral | 5/7 | 5/7 | 5/7 | 5/7 | 5/7 | 5/7 | 5/7 | 5/7 | 5/7 |
| `pfkfb3` | ties | 7/7 | 7/7 | 7/7 | 7/7 | 7/7 | 7/7 | 7/7 | 7/7 | 7/7 |
| `hif2a` | loses | 7/7 | **7/7** | 7/7 | 7/7 | 7/7 | 6/7 | 5/7 | 5/7 | 5/7 |

**K6 held.** The benefit rises monotonically through the sub-unit range and is complete by k=0.25
(`cdk2` at k=0.1, `cdk8` at k=0.25), which is 20–50× below the shipped default. *(These two numbers are
the **left edge of each series' plateau**, which is the right quantity for "the benefit is complete by
here". It is not an "optimum": the withdrawn K3 wording in §13.6 used the same left edges as if they
were optima, and they are not — each series stays at its maximum for every larger k.)*

`shp2` does **not** reach 7/7 at k=0.25 or k=0.5 (5/7 at both; it needs k ≥ 5), while `hif2a` stays 7/7
at both and only starts losing at k=1. **The two requirements do not intersect.** Ledger
`w7.k9a-shp2-kuvvetli-ister`, `w7.k9b-hif2a-zayifta-zarar-yok`, `w7.k6-altbirimde-doyuyor`,
`w7.k9c-tek-optimum-yok`, `w7.ksweep-kapsam-1680`.

> **Correction (25 November): "K9a, K9b and K9c all held" overstated what was pre-registered, and the
> external audit caught it.** Only **K9a** was a prediction. `ksweep_k3_prediction.md` was written at
> 04:18:15, 79 seconds after `armC_ksweep_lowk_B.csv` — the group holding `cdk2` and `hif2a` — finished
> at 04:16:56. The prediction document's own table prints `hif2a` at 7/7 for k=0.25 and k=0.5 while
> showing `?` for `shp2` and `cdk8` in the same columns, and says in the text that group A was still
> running. So **K9b restated a number already in hand**; it was not a prediction and it cannot have
> "held". K9a (`shp2`'s cells, genuinely unmeasured at the time) was a real prediction and it held.
>
> K9c is conditional on both, so it rests on one real prediction plus one known fact — which also makes
> the claim that it was "pinned in the direction where being wrong is the better outcome" weaker than it
> reads: half of the condition was already determined when it was written. The audit's verdict on that
> framing was blunter: *a rhetorical shield the author cannot lose.* On the record, the framing is only
> defensible for the `shp2` half. Ledger: `w7.k9b-hif2a-zayifta-zarar-yok` is **downgraded from
> prediction to observation**, superseded by `w7d.k9b-onkayitli-degil`.

> **THIRD CORRECTION (26 November): K3's conclusion is now withdrawn as well — its load-bearing series
> was measuring an artifact.** K3 rests on the maximising sets being disjoint, and the disjointness rests
> on `hif2a` tolerating only k ≤ 0.5 while `shp2` needs k ≥ 5. But `hif2a`'s apparent dose-response
> (7/7 at k ≤ 0.5 → 6/7 at k=1 → 5/7 at k ≥ 5, with +52.85 and +62.75 kcal/mol affinities at k=20) was
> not the restraint punishing a correct pose. Two of its seven ligands were anchored to the **para-opposite**
> vertices of a symmetric benzene ring (§10 row 20), so each of the 6 anchors demanded a 2.8 Å displacement
> and the penalty grew as 6·k·(2.80 − 0.50)² ≈ 31.7·k kcal/mol — a number that scales with k because the
> error is in the reference, not in the physics. With the alignment corrected those cells carry **0
> violations and 0.0000 penalty at k=5** (measured, 10/10 cells), so `hif2a` is 7/7 and its maximising set
> is no longer bounded above: the "losing regime" that made the sets disjoint disappears, and `k=5` becomes
> a stiffness both series tolerate. **K3 as published is therefore unsupported** — not refuted (the
> stricter two-condition test and the fragility numbers below stand as written, and they were already
> telling us the margin was thin: a single cell flip broke it in 10/10 trials and the bootstrap held only
> 77.3 % of the time), but its one adverse regime was an artifact of symmetric-scaffold selection and it
> cannot be quoted until the sweep is re-run on corrected alignments. That re-run is not in this round.
>

**K3's conclusion holds; the evidence first published for it did not.** On k ∈ {1…20} only two of six
series varied with k, so "best k" was a tie-breaking artifact and the guard refused to judge. With the
sub-unit range there are **four** informative series.

The first version of this paragraph read: *"four different optima: `cdk2` at 0.1, `cdk8` at 0.25, `shp2`
at 5, and `hif2a` at 0."* **That sentence is withdrawn.** The external audit showed it was produced by
`max(ks, key=...)`, and Python's `max` returns the **first** maximal element — so each "optimum" was
merely the **left edge of a plateau**. "`cdk2`'s optimum is 0.1" only ever meant "`cdk2` is 7/7 for every
k ≥ 0.1". Worse, the test could not fail: the auditor built a synthetic set in which all four series
reach 7/7 at k=0.5 — a common optimum plainly exists — and the tool still printed *"there is no single
best k — held"*, with four different left edges as its evidence. A verdict that cannot come out the other
way is not a test. This is the **seventh** instance of that bug class in this project, and the second in
a tool that had already been rewired to the shared guard.

`ksweep_table.py` now tests the condition the claim actually makes: it takes each series' **set** of
maximising stiffnesses and asks whether the intersection is empty.

| series | stiffnesses that achieve that series' maximum |
|---|---|
| `cdk2` | {0.1, 0.25, 0.5, 1, 5, 10, 20} |
| `cdk8` | {0.25, 0.5, 1, 5, 10, 20} |
| `shp2` | **{5, 10, 20}** |
| `hif2a` | **{0, 0.1, 0.25, 0.5}** |
| `eg5`, `pfkfb3` | all eight (flat — they constrain nothing) |
| | **intersection: empty** |

On the real data the intersection is empty — `shp2` needs k ≥ 5 and `hif2a` tolerates at most k = 0.5 —
so **K3's conclusion stands, now for a reason the test established rather than manufactured.** On the
auditor's synthetic set the same code prints **did not hold**, intersection {0.5}. Both directions are
checked. A caveat the fix does not remove: these are point estimates over 5 seeds, and the audit's
bootstrap found that **no** series' maximising set collapses to a single stiffness, which is consistent
with the plateau table above and is the reason the per-series "optimum" is no longer quoted as a number.

> **Second correction (25 November): the test still did not test the sentence, and the sentence is about
> regimes.** K3 is written *"there is no single best k — the optimum changes **by regime**"*, but the
> intersection above is taken over **all six series at once**. Those are different claims: if two series
> inside the *same* regime disagree, the all-series intersection is empty too and the tool still prints
> "held" — except that in that case the thing that varies is the **series**, not the regime, and K3 as
> worded is false. The second auditor built exactly that case (`codex_ksweep_within_regime_conflict.csv`:
> all three regimes agree on k ∈ {5,10,20} while `cdk2` and `cdk8`, both "winners", split to {0.1} and
> {5,10,20}) and the tool printed **held**. `ksweep_table.py` now requires **both** conditions: every
> regime must have a non-empty *internal* intersection, and the intersection *across* regimes must be
> empty. On the real data both hold — losers {0, 0.1, 0.25, 0.5}, winners {0.25, 0.5, 1, 5, 10, 20},
> neutral {5, 10, 20}, cross-regime **empty** — so K3 survives the stricter test (`w7e.k3-gercek-veri-tuttu`),
> and on the auditor's case it now prints *"no common optimum **inside** the winner regime — the variable
> is the series, not the regime"* (`w7e.k3-rejim-duyarli`).
>
> **And its fragility is now a number rather than an impression.** `forum/bin/ksweep_k3_dayaniklilik.py`
> perturbs the verdict two ways on the same 1 680 cells. Moving the **ten** cells nearest the 2.0 Å
> cutoff across it — the closest sits 0.0071 Å away — changes the verdict **0 times out of 10**, so the
> verdict is not hostage to one borderline pose. But resampling **ligands and seeds** with replacement
> (2 000 draws, fixed seed) reproduces "held" in only **77.3 %** of resamples: 22.6 % break, 9.7 % of them
> because a regime loses its internal agreement and 12.9 % because a common optimum appears. With six
> series of seven analogs that is the resolution the design can buy, and it is stated here rather than
> implied. Ledger `w7e.k3-tek-hucre-dayanikli`, `w7e.k3-bootstrap-kirilganlik`.

> **Practical reading, and its limit.** The shipped `--tether_k 5` takes the full benefit in the series
> that benefit **and** pays the full cost in the series that are harmed; k ≈ 0.25 would keep `cdk2`'s and
> `cdk8`'s entire +5 while costing `hif2a` nothing — but it would also forfeit `shp2`'s +2. On this
> evidence the right advice is not a different default but the same rule §13.3 already gives: **run a
> cheap blind docking on a few series members first**, because that is what predicts which side of the
> trade-off a series is on. Six series, one arm, one engine is not grounds to change a shipped default,
> and it has not been changed in the tree.

#### 13.6.1 Two honesty notes about these verdicts

**K2's verdict flips with the measured range, and the refuted part still stands.** Re-run over
k ∈ {0…20}, the tool now prints "held" for K2, because it compares the first and last stiffness measured
and accuracy does rise from k=0 to k=20. That is **not** the prediction K2 made. K2 said accuracy would
fall *at k=1*, "back toward the blind arm (28.6 %)"; at k=1 both winning series are at 7/7, and that part
is refuted and stays refuted. What the wider range adds is a weaker statement that was no longer in
doubt once K5 held. A directional verdict is only as meaningful as its endpoints, which is why the tool
prints them in the verdict line (`k=0 -> k=20`) — but anyone comparing the two runs needs this paragraph,
not just the two words.

**K4 failed, and the full curve says why.** Seed spread is non-monotone in k in 6 of 6 series, so
"a stiffer restraint suppresses motion" is wrong as a general law. The curve shows it is right only
below saturation and in the series that benefit: `cdk2` goes **1.353 Å → 0.069 → 0.023 → 0.015 Å** from
k=0 to k=0.5 and then drifts back up to 0.026 Å at k=20. In `hif2a` it runs the other way — 0.019 Å at
k=0 rising to 0.274 Å at k=1 — which is the same restraint fighting a search that was already
converging. So the premise is not false everywhere; it is false as stated, and the regime decides which
way it points.
