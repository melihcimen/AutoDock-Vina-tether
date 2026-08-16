# THE CANONICAL NUMBERS

**This file is the single source of truth. If a number appears in an older document and not here, it is
superseded. Every retracted number is listed in §5 with the reason — check §5 before quoting anything.**

Last updated: B9 (reconciliation). Backing data: `results/b6_convergence.csv`, `results/vs11_blind_three_box.csv` (1080 rows),
`results/vs11_arms_tight.csv` (945 rows), `results/vs12_resolve_tol_sweep.csv` (3150 rows),
`results/vs13_pose_dispersion_tight.csv`, `results/vs11_templates_seed*.txt`.

**VS12 stated "no measurements remain that would change these conclusions". That was wrong, and VS13
disproved it within one milestone:** re-measuring pose dispersion at the canonical box cut the
reproducibility ratio from 47× to 15.6×. The claim was made about the *PLB* numbers, which do hold up, but
it was written into a file that also carries inherited pre-box-change claims. **§8 now lists every claim
that has not been re-measured since the box change** — that list, not a blanket assurance, is the honest
statement of what is outstanding.

**Before quoting anything here, see [`AUDIT_CHECKLIST.md`](AUDIT_CHECKLIST.md)** — the five criteria
every claim in §4 is checked against, and the three that do not get a clean sweep.

---

## 1. Configuration these numbers were produced in

| setting | value |
|---|---|
| engine | CUDA (`Vina-GPU-2-1-CUDA`), `--rilc_bfgs 0`, `--thread 8000` |
| ligand prep | Meeko from SDF (`mk_prepare_ligand.py`) |
| seeds | **42, 7, 1234, 99, 2718** — always explicit, never `auto_seed()` |
| box | **tight** = `definitions/tight_boxes.txt` (K=8 union extent + 5 Å) |
| benchmark set | `definitions/<target>_c0_members.txt`, K = 8 per cluster, 9 clusters |
| search depth | default (per-ligand heuristic; measured median 11) |
| tether | `--tether_k 5`, `--tether_tol 0.5`, rigid-core reference |
| resolve guard | `--tether_resolve_tol` **default 0.3** on all three engines (ported to CUDA/OpenCL in VS12). A **separate** ambiguity guard is still hard-coded at **0.5 Å** and becomes binding above ~0.75. |

Blind arm = 72 ligands × 5 seeds = 360 runs. Template arms dock members 2–8 (the first member supplies
arm C's template), so 63 ligands × 5 seeds = 315 runs each.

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

**All comparisons are majority-vote (each ligand = one outcome, successful in ≥ 3 of 5 seeds → 63
independent ligands) against the CONVERGED blind baseline (§5.6): CPU `--exhaustiveness 16`. That baseline
has two denominators, and they are NOT interchangeable — the arm C b/c counts below are ligand-level, so
they pair against the ligand-level number:**
- **run-level: 275/360 = 76.4%** (360 blind runs, for pooled rate reporting);
- **majority-vote, ligand-level: 50/63 = 79.4%** (63 independent ligands — **this is the baseline for every
  b/c comparison in §4**).

Convergence is demonstrated on all 9 clusters (§5.6, §5.7) — never quote a default-budget blind number.

**The single canonical arm C figure** (tight box, 5 seeds, majority-vote, primary metric,
`results/vs12_resolve_tol_sweep.csv` @ tol 0.3, 63 ligands): **strict 53/63 = 84.1%, fallback 59/63 =
93.7%.** The run-level pooled equivalents (266/315 = 84.4% strict) and the frozen-box VS9 value (84.7%) are
the same quantity at a different denominator / a superseded box; they do not appear as competing figures in
§4 and are recorded in §5.

### 4.1 The tether never makes a resolved ligand worse — and recovers ligands blind docking misses

Arm C (crystal-pose template), fallback accounting, against the converged baseline:
**59/63 = 93.7% vs 79.4%**, paired **b = 9, c = 0**, **McNemar exact p = 0.0039.**
Nine ligands recovered, **zero** made worse. This is the strongest surviving result.

### 4.2 Arm C is insensitive to box size, seed, engine and search budget; blind is sensitive to all four

A result in its own right — it does not depend on beating any baseline, and it is the cleanest thing in
this project.

| factor | arm C | blind |
|---|---|---|
| **box size** | ±1 pt (VS10); 92.7 → 93.0% across the whole resolve sweep | 34% → 59% frozen → tight (+25) |
| **seed** | spread 1.6–4.8 pts | spread up to 25 pts unconverged |
| **engine** | **identical on all 9 clusters**, CPU = CUDA = OpenCL = 53/63 (§5.5) | CPU 76.4 / OpenCL 75.8 / **CUDA 60.0** (§5.6) |
| **search budget** | **105/105 = 100%** at both exhaustiveness 8 and 16 (§5.6) | 75% → 88% from 8 → 16 on syk |

### 4.3 Tethered pose reproducibility is sub-0.2 Å

Mean pairwise seed-to-seed core RMSD is **sub-0.2 Å on all 20 ligands** (range 0.017–0.320 Å; pooled
0.128 Å tight, 0.084 Å frozen). Box-independent. The tethered-vs-blind *ratio* is quoted only as a
per-cluster **range, 6–40×** (§5.2), never as a point estimate.

### 4.4 What is NOT supported: the strict-form claim

> **Tethering does not improve pose recovery over blind docking when both are measured at a converged
> search budget.** Arm C strict **53/63 = 84.1%** against converged blind **50/63 = 79.4%**: paired
> **b = 9, c = 6, McNemar exact p = 0.607 — not significant.**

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

**Majority-vote, paired against blind (63 independent ligands).** *Multiplicity:* the sweep runs
**4 distinct tolerance levels** (1.0 and 1.5 are identical rows) **× 2 accounting bases = 8 distinct
tests**, and the tolerance level quoted below **was chosen after seeing the sweep**, so no p-value here may
be read at a nominal α = 0.05. Bonferroni/Holm across the 4 distinct **fallback** tests alone gives
**α = 0.0125**; across the full family of 8, **α = 0.00625**.

| | | uncorrected p | corrected α | passes? |
|---|---|---|---|---|
| **tol 0.3** strict | 33.3%, b=4 **c=21** | 0.0009 | 0.00625 | **yes — significantly harmful** |
| **tol 0.3** fallback | 63.5%, b=4 c=2 | 0.688 | 0.0125 | no |
| **tol 1.0** strict | 69.8%, b=14 c=8 | 0.286 | 0.00625 | no |
| **tol 1.0** fallback | **76.2%**, b=14 c=4 | 0.031 | 0.0125 | **no** |

**Arm D is not distinguishable from blind docking at any resolve-guard setting once multiplicity is
accounted for.** The best cell (0.031) does not survive even the most permissive family of 4, and it sits
on 18 discordant ligands with a post-hoc-selected tolerance. The only surviving significant result in arm D
is the *negative* one: at the shipped 0.3 default, strict accounting, it is significantly **worse** than
blind.

### 4.8 One-line summary

> Converged blind **76.4% run-level / 79.4% ligand-level**. With a validated crystal template, **93.7%
> (fallback) / 84.1% (strict)** — **0 ligands made worse, p = 0.0039** (fallback, majority-vote vs converged
> blind) — but that is substituent placement given a near-exact core, not general docking, and the *strict*
> margin over converged blind is not significant (p = 0.607). With a template chosen automatically,
> **not distinguishable from blind at any resolve-guard setting** once multiplicity is accounted for.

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
| **VS11 "arm D beats blind by +7.0 points"** | **RETRACTED** | Pooled 5 seeds × 63 ligands and treated 315 repeated measures as independent. On 63 independent majority-vote outcomes the same comparison is b = 4, c = 2, **p = 0.688 — indistinguishable from blind**. |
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

> **PRIMARY, box-independent form — quote this.** Tethered mean pairwise seed spread is **sub-0.2 Å on all
> 20 ligands** (range 0.017–0.320 Å; pooled 0.128 Å tight, 0.084 Å frozen). *Tethered poses are seed-stable
> in absolute terms.* This depends on no ratio, no box, and no blind arm.
>
> **SECONDARY — the ratio, as a range.** Tethered-vs-blind pose-dispersion ratio is **6–40× across three
> clusters** (pooled 15.6×, shown only as a descriptive summary — **not** an estimate with precision).

The 47× is retracted: blind dispersion halves at the tight box (3.971 → 1.995 Å) while tethered is flat, so
that figure was substantially a box artifact as well.

**What survives regardless of box: the tethered arm's absolute stability.** Mean pairwise core RMSD across
seeds is **0.084 Å frozen and 0.128 Å tight** — sub-0.2 Å in both, on every one of the 20 ligands
(range 0.017–0.320 Å). *Tethered poses are seed-stable in absolute terms* is a claim that does not depend on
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
7. **n is small.** 8 members × 9 clusters; per-cluster rates move in 14-point steps at one seed.
8. **The box formula is not validated against the reference protocol.** No copy of the ssBind reference is
   on this machine; whether it matches is **unknown**, not assumed.

## 7. Every caveat a reviewer will raise, largest first — and our answer

| # | Caveat | Answer |
|---|---|---|
| 1 | **Sample size: 9 clusters × 8 ligands = 72.** Per-cluster rates move in 14-point steps. | Conceded, and it is the binding limitation. All headline claims are pooled, and the one significant arm-D result (p = 0.031) rests on 18 discordant ligands. Nothing here supports per-cluster claims. |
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

| target | CPU | CUDA | OpenCL |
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
| **POOLED** | **51/72 = 71% / 43/72 = 60% / 57/72 = 79%** | **53/63 = 84% on all three** |

**Verdict, in two halves.**

**(a) The tethered arm is clean.** Arm C is **identical on all nine clusters across all three engines**,
53/63 (seed 42, run-level) on each. The claims that rest on it — the fallback advantage (**live value
b = 9, c = 0, p = 0.0039 against the converged baseline**; the b = 21 / p = 9.5 × 10⁻⁷ once quoted here was
against the *unconverged* blind and is superseded, see §5 retraction table) and the sub-0.2 Å pose
stability — are **not engine-contaminated**.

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

**Engine spread at nominal budget 16: CPU 76.4%, OpenCL 75.8%, CUDA 60.0%.** CPU and OpenCL converge to
within **0.6 points**. CUDA does not move at all (58.9% → 60.0%). **The CUDA defect is NOT demoted to an
unmatched search budget:** OpenCL uses the *same `--search_depth` flag with the same units* as CUDA and
reaches 75.8%, so the units argument cannot rescue it. §5.5 stands.

**The recomputed headline, 63 independent majority-vote ligands** (arm C data unchanged; it is
engine-identical and budget-insensitive):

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

### 5.8 The CUDA defect — recorded, not chased

At a converged budget **CPU (76.4%) and OpenCL (75.8%) agree to 0.6 points, while CUDA reaches 60.0%** and
does not move from its default (58.9% → 60.0%). OpenCL uses the **same `--search_depth` flag with the same
units** as CUDA, so a units mismatch is ruled out. On thrombin, CUDA returns a pose ~1 kcal/mol worse in its
own scoring function than CPU and OpenCL at an identical box, seed and tether; `compute-sanitizer memcheck`
is clean and fixed-size truncation is ruled out (§5.5). **Unexplained.** Consequently **every CUDA blind
number in this project should be treated as a lower bound.** **Arm C is unaffected** — it was shown
engine-identical on all nine clusters (53/63 on each engine), which is why the surviving claims in §4 stand
regardless. Not debugged here.
