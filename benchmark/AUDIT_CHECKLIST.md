# Audit checklist

**Every error class this project found falls inside these seven criteria.** Each was discovered the
expensive way — by publishing a number and later retracting it. Any docking claim, from this project or
another, should be checked against all seven before it is quoted.

| # | criterion | the failure it catches | where this project failed it |
|---|---|---|---|
| **1** | **Defensible box**, built from the extent of *the molecules being docked* (never a template or reference), with the **rotational containment check** passed: box side ≥ max interatomic distance, ≥ ~2 Å clearance | An oversized box suppresses the blind/untethered arm while leaving tethered arms untouched, inflating any gap between them | The 37 Å frozen box cost 25 points of blind success (VS10). B1/B2 and M8 sized from a *template* ligand (B3/B4). B3's own correction repeated the error |
| **2** | **≥ 5 seeds**, always explicit, never `auto_seed()` | Single-seed numbers are not estimates; blind arms swing ~±9 points | VS6 ran unseeded and its poses are permanently unreproducible. VS10's arm D moved 21 points on one seed. B1 was single-seed |
| **3** | **The statistic measures what the claim asserts** | A number that sounds like the claim but is a different quantity | M8's "reproducibility" was the std of a *scalar distance*, not pose dispersion (§5.1). Pooling 5 seeds × 63 ligands as 315 independent observations inflated every b/c count (VS12) |
| **4** | **Converged search budget, demonstrated not assumed** — success flat and seed spread stable across at least two further doublings | A converged arm compared against an unconverged one | Every published gap (25.1 pts, 13 pts) was measured against an unconverged blind arm (B6/B7) |
| **5** | **Engine-verified** — the result reproduces on at least two independent engines | A silent single-engine defect | Pre-fix CUDA reached 60.0% on blind where CPU and OpenCL reached 76.4/75.8% with the same flag and units. **Now root-caused to three defects and fixed** (§5.8); post-fix CUDA is 55/72 = 76.4% at seed 42 against pre-fix 43/72 (§5.5). The criterion did its job: two engines agreeing and one disagreeing located a real bug |
| **6** | **Unit of analysis matches the sampling design** — the test's independent unit is the unit that was actually sampled (here: the protein series), not the row count | A p-value computed over correlated rows. Every one of criteria 1–5 can be satisfied while the headline statistic still treats 9 clusters as 63 independent trials | §4.1's **p = 0.0039** and §4.4's **p = 0.0009** were molecule-level McNemar over 63 analogs drawn from 9 series sharing receptor, box and scaffold (ICC up to +0.48, N_eff ≈ 16–51). At cluster level the same data give **p = 0.3125** and **p = 0.2188** — neither survives. This criterion was added in wave 4, after both headlines had already been published |
| **7** | **Every cell was actually measured** — before any rate is computed, assert the expected row count per (cluster × seed × arm) cell, zero duplicates, and that any refusal mechanism fires seed-independently if it is seed-independent by construction | A missing or duplicated cell silently moves the rate, and a majority vote over 1 seed looks exactly like a majority vote over 5 | Three times. (a) VS10: two timeouts produced **88 duplicate rows**. (b) C-1: four `pfkfb3` ligands came back `no_output` and were **counted as failures in both arms**. (c) W4: arm D `cdk8` carried **only seed 42** — 28 rows absent because the C-4 box gate refuses the other four seeds by 1 mÅ — and the vote decided 7 ligands on one seed. Also W4: two engines sharing a scratch directory made the CUDA front-end dock **2 of 7 ligands silently**, exit code 0, producing 6 fabricated refusals. Checks: `forum/bin/coverage_audit.py`, `forum/bin/armC_refusal_audit.py` |


## The surviving claims, checked

| claim (§) | 1 box | 2 seeds | 3 statistic | 4 converged | 5 engines |
|---|---|---|---|---|---|
| **§4.1** Tether never makes a resolved ligand worse; recovers blind misses in **4 of 9 clusters, 0 worsened** (molecule level b = 9, c = 0, p = 0.0039; cluster level sign-flip p = 0.1250) | ✅ tight box, containment passed on all 9 | ✅ 5 seeds, majority vote | ❌ **the 63 ligands are NOT independent.** They are 9 clusters × 7 analogs sharing receptor, box and scaffold; ICC up to +0.48, N_eff ≈ 16–51. A molecule-level McNemar is optimistic here. The cluster-level test gives **p = 0.1250**, and with 4 informative clusters no p below 0.1250 is attainable. See the unit-of-analysis box at the head of §4. **Wave 4 superseded this cell:** fixing the missing-data defect (C-1) made `pfkfb3` informative, so there are now **5** informative clusters and the measured cluster-level sign-flip p is **0.3125**, not 0.1250 — a 5th cluster lowered the attainable floor to 0.0625 and the data still did not reach it. `HEADLINE.md` §9.1 | ✅ vs converged blind (exh 16, plateau shown on all 9) | ✅ **earned in W4.** The published figure came from `vs12_resolve_tol_sweep.csv`, which carries no `engine` column and whose engine identity was fixed at one seed on the pre-fix build. Re-measured: arm C is **57/63 on CPU, CUDA and OpenCL with 0 divergent ligands of 63**, 5 seeds, tight box (§“The engine column” below, `HEADLINE.md` §9.3.1) |
| **§4.2** Arm C insensitive to box, seed, engine, budget; blind sensitive to all four | ✅ measured *across* boxes | ✅ 5 seeds | ✅ the claim is about sensitivity and that is what is measured | ✅ budget sensitivity is one of the four axes (105/105 at both) | ⚠️ **this is the engine axis, and the axis moved.** The blind arm's engine sensitivity was a software defect (§5.8), and post-fix CUDA converges on CPU/OpenCL (43/72 → 55/72 at seed 42). This row's *blind* half is expected to be **withdrawn**, not re-ticked — see placeholder W2-A5 |
| **§4.3** Tethered pose dispersion **< 0.20 Å on 16/20 ligands, < 0.35 Å on 20/20** (not "sub-0.2 Å on all 20" — the stated range reaches 0.320 Å) | ✅ re-measured at tight box (VS13) | ⚠️ **5 seeds, but 3 clusters only** | ✅ mean pairwise pose RMSD — the right quantity, unlike M8's | ✅ tethered arm is budget-insensitive | ❌ **CUDA only.** Not re-run on CPU/OpenCL |
| **§4.4** The strict-form claim is NOT supported (p = 0.607) | ✅ | ✅ | ✅ | ✅ | ✅ |
| **§4.5** Tether reaches higher accuracy at half the search budget | ✅ | ⚠️ **seed 42 only** — a timing measurement, but the accompanying success rates are single-seed | ✅ wall time on identical hardware; the CPU-vs-GPU version was deleted, not caveated | ✅ each arm at its own plateau | ✅ holds independently on CPU **and** OpenCL |
| **§4.6** Scoring function, not search, caps blind at 76% | ✅ | ✅ 5 seeds | ✅ the evidence is success *decreasing* with more search — direct | ✅ measured at 16/32/64 | ⚠️ **CPU only** |

**This paragraph is superseded by W4.** It used to read: *"Three claims do not get a clean sweep … §4.3 is
CUDA-only and rests on 3 clusters; §4.5's success column is single-seed (its timing claim is sound);
§4.6 is CPU-only."* Of those three marks the **CUDA-only one is lifted** — arm C is now measured on three
engines with zero divergent ligands — and the other two stand. But criteria 6 and 7, which did not exist
when that sentence was written, added two larger marks: §4.1 and §4.7 lose their p-values to the unit of
analysis, and §4.4's arm D data had an entirely unmeasured cluster. The honest count is **four claims
marked, not three**, and the two newest marks are the consequential ones. None of the four is retracted;
each is stated at the strength the evidence supports, which for §4.1 and §4.7 no longer includes a
p-value.

### Criterion 6 was the missing one (resolves the second half of W2-A10)

The prediction recorded in the W2-A10 placeholder was: *"the new criterion 6 will mark §4.1, §4.4 and
§4.7 ⚠️ or ❌ and leave §4.2 and §4.3 untouched, because those two make absolute/sensitivity
statements that need no independence assumption. That asymmetry is the real result of wave 1."*

**The asymmetry held. The conclusion drawn from it did not.** Criterion 6 did mark exactly §4.1, §4.4
and §4.7 and did leave §4.2 and §4.3 alone — but §4.2, the claim the placeholder nominated as the new
headline, was then **withdrawn on its own evidence**: three of its four axes were artefacts of the CUDA
defect, not properties of tethering (see `HEADLINE.md` §9). The surviving headline is neither §4.1 nor
§4.2. It is the pair of statements in §9.8.

| claim (§) | 6 unit of analysis |
|---|---|
| **§4.1** tether recovers blind misses | ❌ **molecule-level p = 0.0039 withdrawn.** Cluster level: b = 9, c = 2, sign-flip **p = 0.3125** |
| **§4.2** arm C insensitive / blind sensitive | ✅ sensitivity statement, needs no independence assumption — but see the engine column, the claim itself did not survive re-measurement |
| **§4.3** tethered pose dispersion | ✅ absolute statement about the tethered arm |
| **§4.4** strict form NOT supported | ✅ a negative result; the cluster-level test (**p = 0.2188** strict, **p = 1.0000** fallback) makes it *more* negative, not less |
| **§4.5** accuracy at half the budget | ⚠️ timing is per-run and independent; the success rates beside it are not |
| **§4.6** scoring caps blind at 76% | ✅ the evidence is a monotone trend across budgets, not a between-arm p-value |
| **§4.7** resolve-tol sweep | ❌ same pooling as §4.1 |

### The engine column, re-derived post-fix (resolves W2-A10a)

The prediction was: *"arm C agrees across all three engines to within ~2 points … If that holds, §4.3's
'❌ CUDA only' becomes ✅ and the engine threat is confirmed to have lived **entirely in the blind
baseline**."*

**Both halves held, and the first held more strongly than predicted.** Arm C is not within 2 points
across CPU / CUDA / OpenCL — it is **57/63 on all three, with zero divergent ligands out of 63**, the
same three ligands refusing on all three engines, mean RMSD 0.777–0.803 Å (`HEADLINE.md` §9.3.1, ledger
`w4.armC-motor`). The blind arm's post-fix spread is 1.4 points and **2 divergent ligands**, both in
`mcl1` and in opposite directions (`w4.kor-motor`).

| claim (§) | 5 engines, post-fix | 7 cells measured |
|---|---|---|
| **§4.1** tether recovers blind misses | ✅ arm C identical on 3 engines, 5 seeds | ✅ `w4.kapsam-armC`, `w4.kapsam-kor`, `w4.ret-degismezi` all PASS |
| **§4.2** arm C insensitive / blind sensitive | ✅ for arm C — and this is what **withdrew** the blind half of the row | ✅ |
| **§4.3** tethered pose dispersion | ✅ **"❌ CUDA only" lifted** for the tethered arm's engine-independence; the dispersion statistic itself is still 3 clusters, CUDA-measured (W2-A4) | ⚠️ 3 clusters only |
| **§4.4** strict form NOT supported | ✅ | ❌ **arm D `cdk8` was 1 seed, not 5** — excluded; the claim survives on 8 series, cluster p 0.2812 / 1.0000 |
| **§4.5** accuracy at half the budget | ✅ held on CPU and OpenCL already | ⚠️ success column single-seed |
| **§4.6** scoring caps blind at 76% | ⚠️ CPU only — but post-fix CUDA and OpenCL now land on the same 76.4 / 77.8 %, which is corroboration the claim did not have | ✅ |
| **§4.7** resolve-tol sweep | ✅ for arm C | ✅ **re-measured post-fix (§9.6).** 1575 rows; refusals 34.9 % → 1.0 % saturating at tol 0.75; recovered cells 82.4 % vs an 89.3 % baseline; zero effect on cells that already resolved. The recorded prediction failed (14.6 pt, not < 5 pt) and the old published `refused` column was found to add `no_output` (ERROR) into a geometry-refusal rate — criterion C-1 violated in its own table. |

**What this changes about which claim leads.** The engine threat did live entirely in the blind baseline,
as predicted — but the beneficiary is not §4.1. §4.1's p-value was already gone to criterion 6, and the
two comparisons that replaced it are not significant at the cluster level either. What criterion 5 now
supports is the *absolute* statement: a flat-bottom position tether reproduces the same 57 of 63 ligands
on three independent engine implementations, across five seeds and three box sizes, at sub-ångström mean
accuracy. That is §9.8's first claim, and it is the one to lead with.

## Two standing rules adopted from these failures

1. **Boxes** are built from the extent of the molecules being docked, never a template, and pass the
   containment check before use.
2. **Blind baselines** are reported at a converged search budget with the setting stated, and the
   convergence is demonstrated across two further doublings — never assumed from a default.
