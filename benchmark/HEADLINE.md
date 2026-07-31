# THE CANONICAL NUMBERS

**This file is the single source of truth. If a number appears in an older document and not here, it is
superseded. Every retracted number is listed in §5 with the reason — check §5 before quoting anything.**

Last updated: VS13. Backing data: `results/vs11_blind_three_box.csv` (1080 rows),
`results/vs11_arms_tight.csv` (945 rows), `results/vs12_resolve_tol_sweep.csv` (3150 rows),
`results/vs13_pose_dispersion_tight.csv`, `results/vs11_templates_seed*.txt`.

**VS12 stated "no measurements remain that would change these conclusions". That was wrong, and VS13
disproved it within one milestone:** re-measuring pose dispersion at the canonical box cut the
reproducibility ratio from 47× to 15.6×. The claim was made about the *PLB* numbers, which do hold up, but
it was written into a file that also carries inherited pre-box-change claims. **§8 now lists every claim
that has not been re-measured since the box change** — that list, not a blanket assurance, is the honest
statement of what is outstanding.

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

## 4. THE NUMBERS

**All paired counts below are on the majority-vote basis (VS12): each ligand scores as one outcome,
successful if successful in ≥ 3 of 5 seeds. This gives 63 independent ligand-level observations. Earlier
milestones pooled 5 seeds × 63 ligands and treated 315 repeated measures as independent — those b/c counts
were inflated and are superseded.**

### 4.1 Blind docking (the baseline)

**Blind success is a RANGE, not a point estimate: 54.4% (middle box) – 58.9% (tight box).**
Blind success is **monotonic in box volume** and has **not converged at any tested search depth**
(depth 48 on the frozen box still reached only 45%), so the baseline is **protocol-dependent** and must be
quoted with its box. The tight box is canonical; note explicitly that **it gives blind its best showing, so
reporting it is the conservative choice for this project's claim**.

Majority-vote baseline on the 63-ligand template-arm set: **38/63 = 60.3%**. Rigid-core 72%. Blind is *not*
site-naive — see §6.

### 4.2 With a validated template (arm C — template is a crystal pose)

| | attempted-only | strict | **fallback** |
|---|---|---|---|
| whole-molecule | 95.2% | 87.6% | **93.0%** |

Majority-vote, paired against blind (63 independent ligands): fallback **b = 21, c = 0, McNemar exact
p = 9.5 × 10⁻⁷**; strict b = 21, c = 4, p = 0.0009. Seed spread 4.8 points.

**What arm C actually measures.** The K=8 crystal cores superpose to **0.03–0.06 Å** scaffold RMSD, so
tethering to a crystal template hands each ligand a *near-exact* core position. Arm C therefore measures
**how well the remaining substituents are placed given a correct core**. That is the intended use case —
one solved structure per congeneric series — but it is **not a general docking improvement**, and it must
not be quoted as one.

### 4.3 Without a validated template (arm D — template chosen by VS6's consensus rule)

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

### 4.4 One-line summary

> Blind **54–59%** depending on box. With a validated crystal template, **93%** — 0 ligands made worse,
> p = 9.5 × 10⁻⁷ — but that is substituent placement given a near-exact core, not general docking. With a
> template chosen automatically, **not distinguishable from blind docking at any resolve-guard setting**
> once multiplicity is accounted for; at the shipped default it is significantly *worse* than blind on
> strict accounting.

## 5. SUPERSEDED NUMBERS — do not quote these

| number | status | what was wrong |
|---|---|---|
| **VS6 "28% blind vs 96% template"** | **RETRACTED** | Run **unseeded**; poses permanently unreproducible. 28% sat near the bottom of the blind seed range, and 96% dropped non-alignable members from the denominator. Both halves flattered the result. |
| **VS9 "35% blind vs 85% template"** | **RETRACTED** | Measured in the frozen 37 Å box, which was 90–95% empty and suppressed the blind arm by ~25 points. The template arm was box-insensitive, so the gap was inflated. |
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
| B1/B2 external 3-engine validation | **AUDITED + PARTIALLY RE-MEASURED — see §5.3** | Same `+20 Å` rule, genuinely blind comparison arm, **single seed**. Re-measured on canonical CUDA at a tight box: the gap narrows but **most of it survives**. CPU and OpenCL not re-run. |
| Cross-SF consensus | **CLOSED by downgrading the wording** | "Reopened" overstated n=8, one cluster, one seed. The supported statement is only that VS7's *refutation* was void, so the idea is **UNTESTED**, not reopened. Fixed wherever it appeared. |
| **The 0.5 Å ambiguity guard** | never swept on any box | Deliberately deferred; needs an independent rationale and fresh systems. |

### 5.3 B1/B2 external validation — box audited, partially re-measured (B3)

**Audit (reading only).** (a) **Box: the same `+20 Å` rule.** `run_tierB.py:82` — *"box from template ligand
(bbox center + longest extent + 20)"*, `size=max(...)+20`; `astex.py:81` identical. Boxes 29.9–37.2 Å.
(b) **The comparison arm is genuinely blind**: `dock(..., ref=None)` — the analog's own Meeko pdbqt,
identical box/receptor/seed, no tether flags, randomised start. *Not* a pre-aligned local search, so the M8
let-off does not apply. (c) 97/85/97% = success @ 2.0 Å of the docked analog against **its own** reference
pose, n = 33/33/30 tethered vs 41/41/40 untethered, CPU/CUDA/OpenCL. **`SEED=12345` — a single seed.**

**Verdict: exposed** — same defective box, genuinely blind comparison arm. And single-seeded, so the
untethered rates additionally carry the ±9-point seed uncertainty VS9 measured; they are reproducible but
not estimated.

**Re-measured** on the canonical CUDA engine, same seed 12345, same metric, 4 targets × 8 analogs
(mcl1 excluded per B2: benzene MCS is not a conserved rigid core). Box = same centre, **extent + 5 Å**.
Data: `results/b3_b1_rerun_tight.csv`.

| target | untethered +20 → +5 | tethered +20 → +5 |
|---|---|---|
| cdk2 | 0/8 → 2/8 | 8/8 → 8/8 |
| thrombin | 1/8 → 0/8 | 7/8 → **4/8** |
| tyk2 | 3/8 → 3/8 | 8/8 → 8/8 |
| ptp1b | 1/8 → 2/8 | 7/8 → 7/8 |
| **POOLED** | **5/32 = 16% → 7/32 = 22%** | **30/32 = 94% → 27/32 = 84%** |

**Most of this gap survives: 78 points → 62 points.** Unlike the PLB headline (49.5 → 25.8) and the
dispersion ratio (47× → 15.6×), the B1/B2 effect is only modestly box-dependent — the untethered arm is so
poor on this set that the box barely rescues it. **The claim stands, with the gap restated as ~62 points,
CUDA, single seed.** Two caveats that matter more than the box: **thrombin's tethered arm drops 7/8 → 4/8**
(the weak benzene-core target B2 already flagged), and **B1's own `TEST_SET.md` states the design is
"scaffold-anchored redocking of congeneric analogs, not blind template transfer"** — the analogs' scaffolds
sit within ~0.03 Å of the template, i.e. the same near-self-tethering caveat as arm C. **CPU and OpenCL were
not re-run**, so the three-engine form of the claim is not re-verified.
