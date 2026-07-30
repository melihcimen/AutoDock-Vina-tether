# THE CANONICAL NUMBERS

**This file is the single source of truth. If a number appears in an older document and not here, it is
superseded. Every retracted number is listed in §5 with the reason — check §5 before quoting anything.**

Last updated: VS11. Backing data: `results/vs11_blind_three_box.csv` (1080 rows),
`results/vs11_arms_tight.csv` (945 rows), `results/vs11_templates_seed*.txt`.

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

### 4.1 Blind docking (the baseline)

**59%** (186/315 on the template arms' ligand set; **212/360 = 59%** on the full K=8 set). Rigid-core 72%.
Seed spread 9.5 points. Blind is *not* site-naive — see §6.

### 4.2 With a validated template (arm C — template is a crystal pose)

| | attempted-only | strict | **fallback** |
|---|---|---|---|
| whole-molecule | 95.0% | 84.4% | **92.7%** |

Paired against blind, same ligand and same seed: **b = 106 helped, c = 0 harmed** on the fallback basis
(strict basis: b = 106, c = 26). Seed spread 1.6 points — tethered arms are near seed-invariant.

### 4.3 Without a validated template (arm D — template chosen by VS6's consensus rule)

| | attempted-only | strict | **fallback** |
|---|---|---|---|
| whole-molecule | 76.0% | 36.2% | **66.0%** |

Paired against blind on the fallback basis: b = 34, c = 12. **Arm D beats blind by 7.0 points
(66.0% vs 59.0%)** and does so in the same direction at all five seeds — but see §6, because 46% of its
tethers are refused by an engine limitation, and on the strict accounting it loses heavily.

### 4.4 One-line summary

> Blind **59%**. With a validated crystal template, **93%** (0 ligands made worse). With a template chosen
> automatically and no crystal knowledge, **66%** — a real but small gain over blind, currently gated
> behind a 46% tether-refusal rate.

## 5. SUPERSEDED NUMBERS — do not quote these

| number | status | what was wrong |
|---|---|---|
| **VS6 "28% blind vs 96% template"** | **RETRACTED** | Run **unseeded**; poses permanently unreproducible. 28% sat near the bottom of the blind seed range, and 96% dropped non-alignable members from the denominator. Both halves flattered the result. |
| **VS9 "35% blind vs 85% template"** | **RETRACTED** | Measured in the frozen 37 Å box, which was 90–95% empty and suppressed the blind arm by ~25 points. The template arm was box-insensitive, so the gap was inflated. |
| **VS10 "58% blind vs 84% template"** | **REVISED** | Box and blind number stand (59% on the arm C/D ligand set). The template numbers are superseded by VS11's five-seed values; VS10's arm C/D used a single seed for D and a different tether-input route. |
| **VS10 "arm D fallback 60% vs blind 58% — no benefit"** | **REVISED** | One seed, and the weaker fixed-template variant, at its worst seed. Five seeds give **66.0% vs 59.0% = +7.0 points**. |
| **VS6 "zero ligands made worse"** | **PARTLY REINSTATED** | False as originally stated (VS9 found c = 10, VS10 c = 18, VS11 c = 26 on the **strict** basis). It **is** true on the **fallback** basis for arm C: **c = 0**. Quote it only with the basis attached. |
| **VS6 "CUDA has no `--seed`"** | **RETRACTED** | Wrong. `--seed` already existed; the check ran the wrong binary path and read empty `--help` output as an absent flag. CUDA is bitwise reproducible when seeded. |
| **VS7 cross-scoring-function decorrelation gate (50% "ambiguous")** | **VOID** | Measured entirely in the frozen box, where vinardo was docking a **different pocket** (core-to-crystal 13–19 Å). In a tight box vinardo scores 7/8. The 2×2 and the gate measured a box artifact. Cross-SF consensus is **reopened, not dead**. |
| **VS7 "vinardo collapses"** | **RETRACTED** | Same box artifact as above. |
| **VS8 "prep effect = 0"** | **CORRECTED** | The 2×2×2 is not additive. Across the four {engine × metric} cells the obabel-vs-Meeko effect is 0, +1, **−2**, 0, with the −2 in {CUDA, rigid-core} — the canonical cell. Meeko is canonical; obabel writes all-zero partial charges and one fewer torsion. |
| **VS5 "template-selection rule generalizes"** | **RETRACTED** | It does not — ~1/5 in VS5, 3/9 in VS6, and VS11 shows it is not even **seed-stable**: 2–4 distinct templates across 5 seeds on every cluster. |
| **VS4 "tt-crystal 96%, blind 28%"** | **RETRACTED** | Inherited VS6's unseeded run and frozen box. |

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
