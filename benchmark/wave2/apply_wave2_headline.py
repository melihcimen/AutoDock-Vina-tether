#!/usr/bin/env python3
"""Wave-2 recompute-only edits to benchmark/HEADLINE.md.

Every edit here is an exact-string replacement with an assertion, so the script is
idempotent-by-failure: run it twice and the second run aborts instead of corrupting
the file.  Numbers come from `python3 benchmark/stats.py` sections 6-9 (no new
measurement) or, for the post-fix CUDA blind arm, from final_gemini/RAPOR.md.
"""
import sys, pathlib

P = pathlib.Path(__file__).resolve().parents[1] / "HEADLINE.md"
t = P.read_text(encoding="utf-8")
n = 0

def sub(old, new, count=1, label=""):
    global t, n
    c = t.count(old)
    if c != count:
        sys.exit("ABORT [%s]: expected %d occurrence(s), found %d\n---\n%s" % (label, count, c, old[:300]))
    t = t.replace(old, new)
    n += count
    print("ok  %-28s (%d)" % (label, count))

# ---------------------------------------------------------------- B-11 : unit of analysis
sub("""**All comparisons are majority-vote (each ligand = one outcome, successful in ≥ 3 of 5 seeds → 63
independent ligands) against the CONVERGED blind baseline (§5.6): CPU `--exhaustiveness 16`. That baseline
has two denominators, and they are NOT interchangeable — the arm C b/c counts below are ligand-level, so
they pair against the ligand-level number:**
- **run-level: 275/360 = 76.4%** (360 blind runs, for pooled rate reporting);
- **majority-vote, ligand-level: 50/63 = 79.4%** (63 independent ligands — **this is the baseline for every
  b/c comparison in §4**).""",
"""**All comparisons are majority-vote (each ligand = one outcome, successful in ≥ 3 of 5 seeds → **63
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
> analogs add almost nothing to N_eff.""",
label="B-11 unit-of-analysis")

# ---------------------------------------------------------------- B-12 : 4.1 cluster level
sub("""Arm C (crystal-pose template), fallback accounting, against the converged baseline:
**59/63 = 93.7% vs 79.4%**, paired **b = 9, c = 0**, **McNemar exact p = 0.0039.**
Nine ligands recovered, **zero** made worse. This is the strongest surviving result.""",
"""Arm C (crystal-pose template), fallback accounting, against the converged baseline:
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
is not.""",
label="B-12 4.1 cluster")

# ---------------------------------------------------------------- B-13 : 4.4 cluster level
sub("""The 4.7-point strict margin is inside the noise. Every larger gap this project has published""",
"""**Cluster level.** Both strict variants are further from significance at the cluster level than at the
molecule level, i.e. clustering does not rescue the strict claim either:

| basis | molecule level | cluster nets (pts) | sign-flip | paired t (df = 8) |
|---|---|---|---|---|
| **N = 63** | b = 9, c = 6, p = 0.607 | cdk8 +4, mcl1 +2, shp2 +2, p38 +1, **pfkfb3 −6**, rest 0 | **p = 0.8125** | p = 0.724 |
| **N = 59** | b = 9, c = 2, p = 0.0654 | cdk8 +4, mcl1 +2, shp2 +2, p38 +1, **pfkfb3 −2**, rest 0 | **p = 0.5625** | p = 0.558 |

The N = 59 variant's "marginal" molecule-level 0.0654 is **0.5625** once the unit of analysis is the
protein series — an order of magnitude away from significance, and the 5 informative clusters put the
attainable floor at 0.0625 anyway. (`stats.py` §7; mean cluster delta +4.8 pts at N = 63, +6.9 pts at
N = 59, cluster-boot 95% CI `[−22.2, +25.4]` and `[−3.9, +27.0]`.)

The 4.7-point strict margin is inside the noise. Every larger gap this project has published""",
label="B-13 4.4 cluster")

# ---------------------------------------------------------------- B-19 + B-14 : 4.7 table cell
sub("""| **tol 0.3** strict | 33.3% (21/63), b=4 **c=21**, p=0.0009 | 33.3% (21/63), b=3 **c=32**, p=2.5×10⁻⁷ | 0.00625 | **yes — significantly harmful** |""",
"""| **tol 0.3** strict | 33.3% (21/63), b=4 **c=21**, p=0.0009 | 33.3% (21/63), b=3 **c=32**, p=**4.18×10⁻⁷** | 0.00625 | molecule level **yes**; **cluster level NO** (sign-flip p = 0.0547) |""",
label="B-19/14 4.7 cell")

sub("""*(Reproduced by `python3 benchmark/stats.py`; see audit findings K-1 and C-9. The 0.5 Å ambiguity guard is now configurable via `--tether_ambiguity_tol` across all three engines, audit finding O-1.)*""",
"""*(Reproduced by `python3 benchmark/stats.py`; see audit findings K-1 and C-9. The 0.5 Å ambiguity guard is now configurable via `--tether_ambiguity_tol` across all three engines, audit finding O-1.)*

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
46 percentage points* — with **no** p-value attached. That is a strong enough claim not to need one.""",
label="B-14 4.7 cluster")

# ---------------------------------------------------------------- B-12b : 4.8 one-liner
sub("""> Converged blind **76.4% run-level / 79.4% ligand-level**. With a validated crystal template, **93.7%
> (fallback) / 84.1% (strict)** — **0 ligands made worse, p = 0.0039** (fallback, majority-vote vs converged
> blind) — but that is substituent placement given a near-exact core, not general docking, and the *strict*
> margin over converged blind is not significant (p = 0.607). With a template chosen automatically,
> **not distinguishable from blind at any resolve-guard setting** once multiplicity is accounted for.""",
"""> Converged blind **76.4% run-level / 79.4% ligand-level**. With a validated crystal template, **93.7%
> (fallback) / 84.1% (strict)** — **0 ligands made worse** (fallback, majority-vote vs converged blind) —
> but that is substituent placement given a near-exact core, not general docking, and the *strict* margin
> over converged blind is not significant. With a template chosen automatically, **not distinguishable from
> blind at any resolve-guard setting** once multiplicity is accounted for.
>
> **Significance, both units, in one place.** Fallback: molecule level b = 9, c = 0, **p = 0.0039**;
> cluster level **4 of 9 series improved, 0 worsened, mean +14.3 pts, sign-flip p = 0.1250, paired
> t p = 0.0667**. Strict: molecule level **p = 0.607**, cluster level **p = 0.8125**. **Quote the
> cluster-level form.** The molecule-level 0.0039 is also exactly the floor a 9-cluster design can reach
> (2 × (1/2)⁹), so it carries no information beyond "all informative clusters leaned one way".""",
label="B-12b 4.8")

# ---------------------------------------------------------------- R-1 : sub-0.2 (3 sites, 2 named)
sub("""> **PRIMARY, box-independent form — quote this.** Tethered mean pairwise seed spread is **sub-0.2 Å on all
> 20 ligands** (range 0.017–0.320 Å; pooled 0.128 Å tight, 0.084 Å frozen). *Tethered poses are seed-stable
> in absolute terms.* This depends on no ratio, no box, and no blind arm.""",
"""> **PRIMARY, box-independent form — quote this.** Tethered mean pairwise seed spread is **< 0.20 Å on
> 16 of 20 ligands and < 0.35 Å on all 20** (range 0.017–0.320 Å; pooled 0.128 Å tight, 0.084 Å frozen).
> *Tethered poses are seed-stable in absolute terms.* This depends on no ratio, no box, and no blind arm.
> (Earlier drafts of this box said "sub-0.2 Å on all 20 ligands", which the stated range 0.017–**0.320** Å
> contradicts on its face; §4.3 was corrected by audit finding K-2 but this box and the paragraph below it
> were not. `stats.py` §5 prints `16/20` and `20/20`.)""",
label="R-1 sub-0.2 #283")

sub("""seeds is **0.084 Å frozen and 0.128 Å tight** — sub-0.2 Å in both, on every one of the 20 ligands
(range 0.017–0.320 Å).""",
"""seeds is **0.084 Å frozen and 0.128 Å tight** — a *mean* under 0.2 Å in both, with the **per-ligand**
bound being **< 0.20 Å on 16/20 and < 0.35 Å on 20/20** (range 0.017–0.320 Å).""",
label="R-1 sub-0.2 #294")

sub("""against the *unconverged* blind and is superseded, see §5 retraction table) and the sub-0.2 Å pose
stability — are **not engine-contaminated**.""",
"""against the *unconverged* blind and is superseded, see §5 retraction table) and the pose stability
(< 0.20 Å on 16/20 ligands, < 0.35 Å on 20/20, §4.3) — are **not engine-contaminated**.""",
label="R-1 sub-0.2 #457")

# ---------------------------------------------------------------- B-16 : caveat #1 vs the statistics
sub("""| 1 | **Sample size: 9 clusters × 8 ligands = 72.** Per-cluster rates move in 14-point steps. | Conceded, and it is the binding limitation. All headline claims are pooled, and the one significant arm-D result (p = 0.031) rests on 18 discordant ligands. Nothing here supports per-cluster claims. |""",
"""| 1 | **Sample size: 9 clusters × 8 ligands = 72 — and the analysis unit is the cluster, not the ligand.** Per-cluster rates move in 14-point steps. An earlier version of this row conceded the sample size while §4 went on computing p-values on 63 *ligands*; those two positions contradicted each other. | Conceded, and it is the binding limitation. **The contradiction is now resolved in favour of this row:** §4 reports molecule-level and cluster-level statistics side by side and instructs the reader to quote the cluster-level form (see the unit-of-analysis box at the head of §4). The consequences are explicit: §4.1's fallback result is **4/9 clusters improved, 0 worsened, sign-flip p = 0.1250** (molecule level 0.0039); §4.4 strict is **p = 0.8125** (molecule level 0.607); §4.7's arm-D harm is **p = 0.0547** against a corrected α of 0.00625. With 9 clusters the attainable floor is 2 × (1/2)⁹ = **0.0039**, so **no result in this project can be significant at the cluster level by more than a hair**, and several named above are not significant at all. Nothing here supports per-cluster claims, and nothing here supports a molecule-level p-value as the headline. |""",
label="B-16 caveat 1")

# ---------------------------------------------------------------- B-17 : limitation #7
sub("""7. **n is small.** 8 members × 9 clusters; per-cluster rates move in 14-point steps at one seed.""",
"""7. **n is small, and n is 9, not 63 or 72.** 8 members × 9 clusters; per-cluster rates move in 14-point
   steps at one seed. The **unit of analysis is the protein series**: 9 clusters × 7 docked analogs, with
   ICC up to +0.48 inside a cluster (`stats.py` §6), so the effective sample size of the blind baseline is
   ~25 and of arm C strict ~16. The hard consequence is a **design floor**: an exact sign-flip test on 9
   clusters cannot return a p below 2 × (1/2)⁹ = **0.0039**, and on the 4 clusters that are informative for
   §4.1 it cannot return a p below **0.1250**. **More analogs per series and more seeds cannot fix this;
   only more protein series can.**""",
label="B-17 limitation 7")

P.write_text(t, encoding="utf-8")
print("\n%d replacement(s) applied to %s" % (n, P))
