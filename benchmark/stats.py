#!/usr/bin/env python3
"""
stats.py -- Self-contained statistical analysis and table generator for the
tethered-docking benchmark suite (AutoDock-Vina/benchmark/results/*.csv).

Computes:
  - Exact two-sided McNemar binomial p-values on discordant ligand pairs (b, c)
  - Clopper-Pearson 95% confidence intervals on per-arm success rates
  - Majority-vote (majority of seeds with whole_molecule_rmsd <= 2.0 A) aggregation
  - Both N=63 (all analogs) and N=59 (excluding the 4 pfkfb3 near-scaffold
    analogs that lacked _ref.txt in the pre-fix VS11/VS12 staging, C-1)
  - Comparison against both the converged blind baseline (CPU exhaustiveness=16
    and OpenCL thread=16000 from b6_convergence.csv) and the default-depth
    blind baseline (exh=8 from vs11_blind_three_box.csv, C-9)
  - Exact reproduction of the VS12 resolve_tol sweep under both fallback rules
    (skipped_unresolved-only vs all non-ok -> blind, K-1)
  - VS13 multi-seed pose dispersion summary (< 0.20 A and < 0.35 A, K-2)
  - CLUSTER-AWARE inference reported SIDE BY SIDE with the molecule-level numbers
    (sections 6-9).  The 63 analogs are not 63 independent draws: they are
    9 protein clusters x 7 analogs, and within a cluster they share the receptor,
    the box, the crystal template and most of their heavy atoms.  McNemar and
    Clopper-Pearson assume independence at the molecule level, so they are
    reported unchanged (they reproduce HEADLINE.md) and then re-done with the
    CLUSTER as the unit of analysis:
      * exact cluster sign-flip (Fisher randomisation) test on per-cluster
        paired differences  -- makes NO independence assumption inside a cluster;
      * paired t-test on the 9 cluster-level differences;
      * non-parametric cluster bootstrap (resample whole clusters) 95% CI,
        computed EXACTLY by enumerating all 24310 resample multisets of the
        9 clusters -- no Monte Carlo error and no seed dependence;
      * one-way ICC -> design effect -> effective sample size, and the
        Clopper-Pearson interval next to the cluster-bootstrap interval;
      * leave-one-cluster-out jackknife of the two headline comparisons.

Usage:
  python3 benchmark/stats.py [--results-dir benchmark/results]
                             [--bootstrap N] [--boot-seed S]
"""

import argparse
import csv
import itertools
import math
import os
import random
from collections import defaultdict


def binom_pmf(k, n, p=0.5):
    return math.comb(n, k) * (p ** k) * ((1.0 - p) ** (n - k))


def mcnemar_exact_p(b, c):
    """Exact two-sided binomial McNemar p-value for discordant counts (b, c)."""
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    p_one = sum(binom_pmf(i, n, 0.5) for i in range(0, k + 1))
    return min(1.0, 2.0 * p_one)


def beta_inc_reg(a, b, x):
    """Regularized incomplete beta I_x(a, b) via continued fraction (Lentz)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    if x > (a + 1.0) / (a + b + 2.0):
        return 1.0 - beta_inc_reg(b, a, 1.0 - x)
    lbeta = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    front = math.exp(a * math.log(x) + b * math.log(1.0 - x) + lbeta) / a
    f, c, d = 1.0, 1.0, 0.0
    for m in range(0, 200):
        if m == 0:
            num = 1.0
        elif m % 2 == 1:
            k = (m - 1) // 2
            num = -((a + k) * (a + b + k) * x) / ((a + 2 * k) * (a + 2 * k + 1))
        else:
            k = m // 2
            num = (k * (b - k) * x) / ((a + 2 * k - 1) * (a + 2 * k))
        d = 1.0 + num * d
        if abs(d) < 1e-30:
            d = 1e-30
        d = 1.0 / d
        c = 1.0 + num / c
        if abs(c) < 1e-30:
            c = 1e-30
        cd = c * d
        f *= cd
        if abs(1.0 - cd) < 1e-12:
            break
    return front * (f - 1.0)


def clopper_pearson_95(k, n):
    """Exact 95% Clopper-Pearson confidence interval (low, high) in percent."""
    if n <= 0:
        return (0.0, 0.0)
    if k <= 0:
        lo = 0.0
    else:
        lo_a, hi_a = 0.0, 1.0
        for _ in range(60):
            mid = 0.5 * (lo_a + hi_a)
            if beta_inc_reg(k, n - k + 1, mid) < 0.025:
                lo_a = mid
            else:
                hi_a = mid
        lo = 0.5 * (lo_a + hi_a)
    if k >= n:
        hi = 1.0
    else:
        lo_b, hi_b = 0.0, 1.0
        for _ in range(60):
            mid = 0.5 * (lo_b + hi_b)
            if beta_inc_reg(k + 1, n - k, mid) < 0.975:
                lo_b = mid
            else:
                hi_b = mid
        hi = 0.5 * (lo_b + hi_b)
    return (100.0 * lo, 100.0 * hi)


def is_hit(row):
    if row.get("status") != "ok":
        return False
    try:
        return float(row["whole_molecule_rmsd"]) <= 2.0
    except (ValueError, KeyError):
        return False


def majority_vote(seed_hits):
    if not seed_hits:
        return False
    need = (len(seed_hits) // 2) + 1
    return sum(1 for h in seed_hits.values() if h) >= need


def compare_pair(arm_map, ref_map, keys):
    hits = sum(1 for k in keys if arm_map.get(k, False))
    b = sum(1 for k in keys if arm_map.get(k, False) and not ref_map.get(k, False))
    c = sum(1 for k in keys if not arm_map.get(k, False) and ref_map.get(k, False))
    p = mcnemar_exact_p(b, c)
    lo, hi = clopper_pearson_95(hits, len(keys))
    return hits, len(keys), 100.0 * hits / len(keys), lo, hi, b, c, p


def student_t_two_sided(t, df):
    """Two-sided p-value of Student's t with df degrees of freedom."""
    if df <= 0:
        return float("nan")
    if t == 0.0:
        return 1.0
    return beta_inc_reg(0.5 * df, 0.5, df / (df + t * t))


def fmt_p(p):
    """4 decimals, but scientific notation below 1e-4 so tiny p-values stay visible."""
    if p != p:
        return "   nan"
    return f"{p:.4f}" if p >= 1e-4 else f"{p:.2e}"


def clusters_of(keys):
    """Cluster labels present in a ligand key list, in sorted order."""
    return sorted({k[0] for k in keys})


def per_cluster_paired(arm_map, ref_map, keys):
    """Per-cluster (b_j, c_j, n_j, hits_arm_j, hits_ref_j), cluster-sorted."""
    out = {}
    for cl in clusters_of(keys):
        ks = [k for k in keys if k[0] == cl]
        b = sum(1 for k in ks if arm_map.get(k, False) and not ref_map.get(k, False))
        c = sum(1 for k in ks if ref_map.get(k, False) and not arm_map.get(k, False))
        ha = sum(1 for k in ks if arm_map.get(k, False))
        hr = sum(1 for k in ks if ref_map.get(k, False))
        out[cl] = (b, c, len(ks), ha, hr)
    return out


def sign_flip_exact_p(deltas, max_exact_clusters=20):
    """Exact two-sided p of the cluster sign-flip (Fisher randomisation) test.

    deltas = one paired difference per cluster (any scale; here percentage
    points).  Null: under no treatment effect the arm/reference labels are
    exchangeable WITHIN each cluster, so the sign of each cluster's difference
    is symmetric.  Clusters are flipped as whole units, so arbitrary dependence
    among the ligands inside a cluster is permitted.  Statistic = |sum delta_j|.

    Returns (p, n_informative_clusters, floor_p) where floor_p = 2^(1-G) is the
    SMALLEST p this design can produce with G informative (non-zero) clusters --
    i.e. the p obtained if every informative cluster leaned the same way.
    """
    nz = [d for d in deltas if abs(d) > 1e-12]
    g = len(nz)
    if g == 0:
        return 1.0, 0, 1.0
    floor_p = min(1.0, 2.0 ** (1 - g))
    target = abs(sum(nz))
    if g > max_exact_clusters:          # not reachable with 9 clusters; guard only
        return float("nan"), g, floor_p
    hits = 0
    for signs in itertools.product((1.0, -1.0), repeat=g):
        if abs(sum(s * d for s, d in zip(signs, nz))) >= target - 1e-12:
            hits += 1
    return hits / float(1 << g), g, floor_p


def cluster_t_test(deltas):
    """Paired t-test on the per-cluster differences. Returns (p, mean, se)."""
    n = len(deltas)
    if n < 2:
        return float("nan"), (deltas[0] if deltas else 0.0), float("nan")
    m = sum(deltas) / n
    var = sum((d - m) ** 2 for d in deltas) / (n - 1)
    if var <= 0.0:
        return (1.0 if abs(m) < 1e-12 else 0.0), m, 0.0
    se = math.sqrt(var / n)
    return student_t_two_sided(m / se, n - 1), m, se


def _resample_multisets(g):
    """All ways to draw g clusters WITH replacement from g, as (counts, weight).

    weight is the exact multinomial count, so sum(weight) == g**g and the
    bootstrap distribution below is EXACT -- no Monte Carlo, no seed.  For g = 9
    there are C(17,8) = 24310 multisets, which is cheap to enumerate.
    """
    fact = [math.factorial(i) for i in range(g + 1)]

    def rec(i, remaining, acc):
        if i == g - 1:
            yield tuple(acc) + (remaining,)
            return
        for v in range(remaining + 1):
            yield from rec(i + 1, remaining - v, acc + [v])

    for counts in rec(0, g, []):
        w = fact[g]
        for c in counts:
            w //= fact[c]
        yield counts, w


def _weighted_percentiles(pairs, total, probs=(0.025, 0.975)):
    """Percentiles of a discrete distribution given as (value, integer weight)."""
    pairs = sorted(pairs)
    out = []
    for q in probs:
        need = q * total
        acc = 0
        val = pairs[-1][0]
        for v, w in pairs:
            acc += w
            if acc >= need:
                val = v
                break
        out.append(val)
    return out


def _bootstrap_distribution(per_cluster, n_boot, seed):
    """(value, weight) pairs for the cluster bootstrap of a ratio-of-sums statistic.

    per_cluster maps each cluster to (numerator, denominator).  Exact when the
    number of clusters is small enough to enumerate; otherwise seeded Monte
    Carlo with weight 1 per replicate.  Returns (pairs, total_weight, exact).
    """
    cl = sorted(per_cluster)
    g = len(cl)
    num = [per_cluster[c][0] for c in cl]
    den = [per_cluster[c][1] for c in cl]
    if g <= 12:
        pairs = []
        for counts, w in _resample_multisets(g):
            a = sum(k * num[i] for i, k in enumerate(counts))
            n = sum(k * den[i] for i, k in enumerate(counts))
            pairs.append((100.0 * a / n, w))
        return pairs, g ** g, True
    rnd = random.Random(seed)
    pairs = []
    for _ in range(n_boot):
        a = n = 0
        for _ in range(g):
            i = rnd.randrange(g)
            a += num[i]
            n += den[i]
        pairs.append((100.0 * a / n, 1))
    return pairs, n_boot, False


def cluster_bootstrap_diff(arm_map, ref_map, keys, n_boot=0, seed=0):
    """Cluster bootstrap of the paired difference in success rate (pct points).

    Resamples whole clusters with replacement, so every source of within-cluster
    dependence is carried along.  Returns
    (lo, hi, frac_le_zero, all_one_sign, exact).

    `all_one_sign` warns that no cluster favours the reference, in which case the
    resampled difference can essentially never be <= 0 and the percentile lower
    bound excluding 0 carries almost no evidence against the null.
    """
    per = {}
    for cl in clusters_of(keys):
        ks = [k for k in keys if k[0] == cl]
        per[cl] = (
            sum(1 for k in ks if arm_map.get(k, False))
            - sum(1 for k in ks if ref_map.get(k, False)),
            len(ks),
        )
    nets = [per[c][0] for c in sorted(per)]
    all_one_sign = not (any(x > 0 for x in nets) and any(x < 0 for x in nets))
    pairs, total, exact = _bootstrap_distribution(per, n_boot, seed)
    lo, hi = _weighted_percentiles(pairs, total)
    le0 = sum(w for v, w in pairs if v <= 0.0) / float(total)
    return lo, hi, le0, all_one_sign, exact


def cluster_bootstrap_rate(arm_map, keys, n_boot=0, seed=0):
    """Cluster bootstrap 95% percentile interval for one arm's success rate."""
    per = {}
    for cl in clusters_of(keys):
        ks = [k for k in keys if k[0] == cl]
        per[cl] = (sum(1 for k in ks if arm_map.get(k, False)), len(ks))
    pairs, total, exact = _bootstrap_distribution(per, n_boot, seed)
    lo, hi = _weighted_percentiles(pairs, total)
    return lo, hi, exact


def icc_design_effect(arm_map, keys):
    """One-way ANOVA ICC for a binary outcome -> design effect -> N_eff.

    deff = 1 + (mbar - 1) * ICC;  N_eff = N / deff.  A molecule-level interval is
    too narrow by roughly sqrt(deff).  ICC is clamped at 0 for the design effect
    (a negative ANOVA estimate means no detectable clustering, not deff < 1).
    """
    cl = clusters_of(keys)
    k = len(cl)
    n_tot = len(keys)
    if k < 2 or n_tot <= k:
        return 0.0, 1.0, float(n_tot)
    mbar = n_tot / float(k)
    grand = sum(1 for key in keys if arm_map.get(key, False)) / float(n_tot)
    msb = 0.0
    msw = 0.0
    for c in cl:
        ks = [key for key in keys if key[0] == c]
        p = sum(1 for key in ks if arm_map.get(key, False)) / float(len(ks))
        msb += len(ks) * (p - grand) ** 2
        msw += sum(((1.0 if arm_map.get(key, False) else 0.0) - p) ** 2 for key in ks)
    msb /= float(k - 1)
    msw /= float(n_tot - k)
    den = msb + (mbar - 1.0) * msw
    icc = 0.0 if den == 0.0 else (msb - msw) / den
    deff = 1.0 + (mbar - 1.0) * max(icc, 0.0)
    return icc, deff, n_tot / deff


def cluster_deltas_pct(arm_map, ref_map, keys):
    """Per-cluster paired difference in success rate, in percentage points."""
    pc = per_cluster_paired(arm_map, ref_map, keys)
    return [100.0 * (pc[c][3] - pc[c][4]) / pc[c][2] for c in clusters_of(keys)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--results-dir",
        default=os.path.join(os.path.dirname(__file__), "results"),
        help="Path to benchmark/results directory",
    )
    ap.add_argument(
        "--bootstrap",
        type=int,
        default=20000,
        help="Monte-Carlo replicates for the cluster bootstrap. Only used if the "
             "cluster count exceeds 12; with 9 clusters the bootstrap is exact.",
    )
    ap.add_argument(
        "--boot-seed",
        type=int,
        default=20261119,
        help="Seed for the Monte-Carlo cluster-bootstrap fallback (unused at 9 clusters)",
    )
    args = ap.parse_args()
    rdir = args.results_dir

    # --- 1. Load vs11_arms_tight.csv first to get the canonical 63 non-template analogs ---
    arm_seeds = defaultdict(dict)
    analogs_set = set()
    with open(os.path.join(rdir, "vs11_arms_tight.csv")) as f:
        for r in csv.DictReader(f):
            lig = (r["cluster"], r["member_stem"])
            analogs_set.add(lig)
            arm_seeds[(r["arm"], lig)][r["seed"]] = is_hit(r)
    all_ligs = sorted(analogs_set)

    # Identify the 4 pfkfb3 analogs that had status=no_output in tethered arms
    pfkfb3_no_output = {
        ("pfkfb3", "lig_20"),
        ("pfkfb3", "lig_23"),
        ("pfkfb3", "lig_31"),
        ("pfkfb3", "lig_33"),
    }
    staged_ligs = [k for k in all_ligs if k not in pfkfb3_no_output]

    # --- 2. Load vs11_blind_three_box.csv (default depth exh=8 across 3 boxes) ---
    blind_seeds = defaultdict(dict)
    all_72_set = set()
    with open(os.path.join(rdir, "vs11_blind_three_box.csv")) as f:
        for r in csv.DictReader(f):
            key = (r["box"], r["depth"])
            lig = (r["cluster"], r["member_stem"])
            all_72_set.add(lig)
            blind_seeds[(key, lig)][r["seed"]] = is_hit(r)

    blind_mv = defaultdict(dict)
    for (key, lig), sdict in blind_seeds.items():
        blind_mv[key][lig] = majority_vote(sdict)
    all_72 = sorted(all_72_set)

    # --- 3. Load b6_convergence.csv (converged tight-box baselines & budget ladder) ---
    b6_seeds = defaultdict(dict)
    b6_keys_by_cond = defaultdict(set)
    with open(os.path.join(rdir, "b6_convergence.csv")) as f:
        for r in csv.DictReader(f):
            key = (r["engine"], r["arm"], int(r["budget"]))
            lig = (r["cluster"], r["member_stem"])
            b6_keys_by_cond[key].add(lig)
            b6_seeds[(key, lig)][r["seed"]] = is_hit(r)
    b6_mv = defaultdict(dict)
    for (key, lig), sdict in b6_seeds.items():
        b6_mv[key][lig] = majority_vote(sdict)

    conv_cpu_tight = b6_mv[("cpu", "A", 16)]
    conv_ocl_tight = b6_mv[("opencl", "A", 16)]
    def_cpu_tight = blind_mv[("tight", "default")]

    print("======================================================================")
    print("1. B6 CONVERGENCE CURVE & CROSS-ENGINE BLIND BASELINES (5 seeds)")
    print("   Compared on each condition's evaluated ligand set against CPU-A-16")
    print("======================================================================")
    print(f"{'Engine':<8} {'Arm':<5} {'Budget':<8} {'All (N)':<15} {'Analogs (N)':<18} {'vs CPU-A-16 analogs (b,c,p)'}")
    for (eng, arm, bud) in sorted(b6_mv.keys()):
        m = b6_mv[(eng, arm, bud)]
        cond_all = sorted(b6_keys_by_cond[(eng, arm, bud)])
        cond_ana = [k for k in cond_all if k in analogs_set]
        hall, nall, pctall, _, _, _, _, _ = compare_pair(m, conv_cpu_tight, cond_all)
        hana, nana, pctana, _, _, b, c, p = compare_pair(m, conv_cpu_tight, cond_ana)
        print(
            f"{eng:<8} {arm:<5} {bud:<8d} {f'{hall}/{nall} ({pctall:4.1f}%)':<15} "
            f"{f'{hana}/{nana} ({pctana:4.1f}%)':<18} b={b:2d}, c={c:2d}, p={p:.4f}"
        )

    print("\n======================================================================")
    print("2. VS11 BLIND THREE-BOX BASELINE (5 seeds majority)")
    print("   Reported on both N=72 (incl. templates) and N=63 (analogs only)")
    print("======================================================================")
    print(f"{'Box':<10} {'Depth':<12} {'N=72 all':<16} {'N=63 analogs (95% CI)':<26} {'vs CPU-conv-16 (b,c,p)'}")
    for box in ["frozen", "middle", "tight"]:
        m = blind_mv.get((box, "default"), {})
        if not m:
            continue
        h72, _, pct72, _, _, _, _, _ = compare_pair(m, m, all_72)
        h63, _, pct63, lo63, hi63, b, c, p = compare_pair(m, conv_cpu_tight, all_ligs)
        print(
            f"{box:<10} {'default(8)':<12} {f'{h72}/72 ({pct72:4.1f}%)':<16} "
            f"{h63:2d}/63 ({pct63:4.1f}% [{lo63:4.1f},{hi63:4.1f}])    "
            f"b={b:2d}, c={c:2d}, p={p:.4f}"
        )
    for label, m in [("cpu-conv(16)", conv_cpu_tight), ("ocl-conv(16k)", conv_ocl_tight), ("cuda-pre-fix", b6_mv[("cuda", "A", 16)])]:
        h72, _, pct72, _, _, _, _, _ = compare_pair(m, m, all_72)
        h63, _, pct63, lo63, hi63, b, c, p = compare_pair(m, conv_cpu_tight, all_ligs)
        print(
            f"{'tight':<10} {label:<12} {f'{h72}/72 ({pct72:4.1f}%)':<16} "
            f"{h63:2d}/63 ({pct63:4.1f}% [{lo63:4.1f},{hi63:4.1f}])    "
            f"b={b:2d}, c={c:2d}, p={p:.4f}"
        )

    arm_mv = defaultdict(dict)
    for (arm, lig), sdict in arm_seeds.items():
        arm_mv[arm][lig] = majority_vote(sdict)

    print("\n======================================================================")
    print("3. VS11 TETHERED ARMS ON TIGHT BOX (5 seeds majority)")
    print("   Compared against: (i) default blind (exh=8), (ii) converged blind (exh=16)")
    print("   Reported for both N=63 (all analogs) and N=59 (excluding 4 pfkfb3 no_output)")
    print("======================================================================")
    print(
        f"{'Arm':<6} {'N=63 (95% CI)':<22} {'vs blind-exh8 (b,c,p)':<23} "
        f"{'vs blind-exh16 (b,c,p)':<24} {'N=59 staged (vs exh8 / exh16)'}"
    )
    for arm in ["C", "D", "Df"]:
        m = arm_mv[arm]
        h63, _, pct63, lo63, hi63, bd, cd, pd = compare_pair(m, def_cpu_tight, all_ligs)
        _, _, _, _, _, bc, cc, pc = compare_pair(m, conv_cpu_tight, all_ligs)
        h59, _, pct59, _, _, bd59, cd59, pd59 = compare_pair(m, def_cpu_tight, staged_ligs)
        _, _, _, _, _, bc59, cc59, pc59 = compare_pair(m, conv_cpu_tight, staged_ligs)
        print(
            f"{arm:<6} {h63:2d}/63 ({pct63:4.1f}% [{lo63:4.1f},{hi63:4.1f}]) "
            f"b={bd:2d},c={cd:2d},p={pd:.4f}    "
            f"b={bc:2d},c={cc:2d},p={pc:.4f}     "
            f"{h59:2d}/59 ({pct59:4.1f}%) [exh8 b={bd59},c={cd59},p={pd59:.4f}; exh16 b={bc59},c={cc59},p={pc59:.4f}]"
        )

    # --- 4. Load vs12_resolve_tol_sweep.csv ---
    sweep_rows = defaultdict(dict)
    with open(os.path.join(rdir, "vs12_resolve_tol_sweep.csv")) as f:
        for r in csv.DictReader(f):
            key = (r["arm"], r["resolve_tol"])
            lig = (r["cluster"], r["member_stem"])
            sweep_rows[(key, lig)][r["seed"]] = (r["status"], is_hit(r))

    print("\n======================================================================")
    print("4. VS12 --tether_resolve_tol SWEEP (tight box, N=63)")
    print("   Rule 1 (strict): only status=='skipped_unresolved' falls back to blind")
    print("   Rule 2 (HEADLINE §4.7): any status!='ok' (incl. 4 pfkfb3 no_output) -> blind")
    print("======================================================================")
    tight_def_seeds = {lig: blind_seeds[(("tight", "default"), lig)] for lig in all_ligs}
    tight_conv_seeds = {lig: b6_seeds[(("cpu", "A", 16), lig)] for lig in all_ligs}
    for arm in ["D", "Df", "C"]:
        for rtol in ["0.3", "0.5", "1.0", "1.5", "2.0"]:
            if not any(((arm, rtol), lig) in sweep_rows for lig in all_ligs):
                continue
            mv_raw, mv_fb1, mv_fb2_def, mv_fb2_conv = {}, {}, {}, {}
            resolved_cnt = 0
            for lig in all_ligs:
                sdict = sweep_rows[((arm, rtol), lig)]
                if any(st == "ok" for st, _ in sdict.values()):
                    resolved_cnt += 1
                mv_raw[lig] = majority_vote({s: h for s, (_, h) in sdict.items()})
                mv_fb1[lig] = majority_vote(
                    {
                        s: (tight_def_seeds[lig][s] if st == "skipped_unresolved" else h)
                        for s, (st, h) in sdict.items()
                    }
                )
                mv_fb2_def[lig] = majority_vote(
                    {
                        s: (h if st == "ok" else tight_def_seeds[lig][s])
                        for s, (st, h) in sdict.items()
                    }
                )
                mv_fb2_conv[lig] = majority_vote(
                    {
                        s: (h if st == "ok" else tight_conv_seeds[lig][s])
                        for s, (st, h) in sdict.items()
                    }
                )
            h_raw, _, pct_raw, _, _, _, _, _ = compare_pair(mv_raw, def_cpu_tight, all_ligs)
            h1, _, pct1, _, _, b1, c1, p1 = compare_pair(mv_fb1, def_cpu_tight, all_ligs)
            h2, _, pct2, _, _, b2, c2, p2 = compare_pair(mv_fb2_def, def_cpu_tight, all_ligs)
            h2c, _, pct2c, _, _, b2c, c2c, p2c = compare_pair(mv_fb2_conv, conv_cpu_tight, all_ligs)
            print(
                f"Arm {arm:<2} tol={rtol}A: res={resolved_cnt:2d}/59 | "
                f"raw={h_raw:2d}/63 ({pct_raw:4.1f}%) | "
                f"Rule1(exh8)={h1:2d}/63 ({pct1:4.1f}%,b={b1},c={c1},p={p1:.3f}) | "
                f"Rule2(exh8)={h2:2d}/63 ({pct2:4.1f}%,b={b2},c={c2},p={p2:.3f}) | "
                f"Rule2(exh16)={h2c:2d}/63 ({pct2c:4.1f}%,b={b2c},c={c2c},p={p2c:.3f})"
            )

    # --- 5. Load vs13_pose_dispersion_tight.csv ---
    print("\n======================================================================")
    print("5. VS13 POSE DISPERSION ACROSS SEEDS (tight box, N=20 ligands)")
    print("======================================================================")
    disp = defaultdict(list)
    with open(os.path.join(rdir, "vs13_pose_dispersion_tight.csv")) as f:
        for r in csv.DictReader(f):
            disp[r["arm"]].append(float(r["mean_pairwise_core_rmsd"]))
    print(f"{'Arm':<12} {'N':<5} {'Median(A)':<12} {'Mean(A)':<12} {'Max(A)':<10} {'<0.20A':<10} {'<0.35A'}")
    for arm, vals in disp.items():
        vals_s = sorted(vals)
        n = len(vals_s)
        med = vals_s[n // 2] if n % 2 == 1 else 0.5 * (vals_s[n // 2 - 1] + vals_s[n // 2])
        mean = sum(vals_s) / n
        mx = max(vals_s)
        lt020 = sum(1 for v in vals_s if v < 0.20)
        lt035 = sum(1 for v in vals_s if v < 0.35)
        print(
            f"{arm:<12} {n:<5d} {med:<12.4f} {mean:<12.4f} {mx:<10.4f} "
            f"{f'{lt020}/{n}':<10} {f'{lt035}/{n}'}"
        )

    # ------------------------------------------------------------------
    # 6-9.  CLUSTER-AWARE INFERENCE
    #
    # Everything above treats each majority-vote ligand as one independent
    # unit.  It is not.  The 63 analogs are 9 protein clusters x 7 analogs
    # (verified below); inside a cluster they share the receptor, the docking
    # box, the crystal template that arm C transfers, and most of their heavy
    # atoms.  So the sections below re-run the SAME comparisons with the
    # CLUSTER as the unit of analysis and print both answers side by side.
    # ------------------------------------------------------------------

    n_boot = args.bootstrap
    boot_seed = args.boot_seed

    # arm C / D at the canonical tol 0.3, both accounting bases, from VS12
    def sweep_maps(arm, rtol, ref_seeds):
        strict, fallback = {}, {}
        for lig in all_ligs:
            sd = sweep_rows[((arm, rtol), lig)]
            strict[lig] = majority_vote({s: h for s, (_, h) in sd.items()})
            fallback[lig] = majority_vote(
                {s: (h if st == "ok" else ref_seeds[lig][s]) for s, (st, h) in sd.items()}
            )
        return strict, fallback

    c_strict, c_fallback = sweep_maps("C", "0.3", tight_conv_seeds)
    d_strict, d_fallback = sweep_maps("D", "0.3", tight_conv_seeds)
    # Df is not in the VS12 sweep, so its fallback is built from VS11 directly.
    # arm_seeds holds only the hit flag, so re-read the status column here.
    df_status = defaultdict(dict)
    with open(os.path.join(rdir, "vs11_arms_tight.csv")) as f:
        for r in csv.DictReader(f):
            if r["arm"] == "Df":
                df_status[(r["cluster"], r["member_stem"])][r["seed"]] = r["status"]
    df_strict = arm_mv["Df"]
    df_fallback = {
        lig: majority_vote(
            {
                s: (
                    arm_seeds[("Df", lig)][s]
                    if df_status[lig][s] == "ok"
                    else tight_conv_seeds[lig][s]
                )
                for s in df_status[lig]
            }
        )
        for lig in all_ligs
    }

    print("\n======================================================================")
    print("6. CLUSTER STRUCTURE, DESIGN EFFECT, AND WHAT IT DOES TO THE INTERVALS")
    print("   The 63 analogs are 9 clusters x 7, not 63 independent draws.")
    print("======================================================================")
    print(f"{'cluster':<10} {'N=63 set':<10} {'N=59 staged':<12}")
    for cl in clusters_of(all_ligs):
        print(
            f"{cl:<10} {sum(1 for k in all_ligs if k[0] == cl):<10d} "
            f"{sum(1 for k in staged_ligs if k[0] == cl):<12d}"
        )
    print(f"{'TOTAL':<10} {len(all_ligs):<10d} {len(staged_ligs):<12d}"
          "   (N=63 is balanced 9x7, so cluster-sum and cluster-mean weighting coincide)")
    print()
    print("Per-arm clustering of the outcome, and the two intervals side by side:")
    print(f"{'arm / baseline':<26} {'rate':<14} {'ICC':>7} {'deff':>6} {'N_eff':>7}  "
          f"{'Clopper-Pearson 95% (molecule)':<32} {'cluster bootstrap 95%'}")
    rate_rows = [
        ("arm C fallback (tol 0.3)", c_fallback),
        ("arm C strict   (tol 0.3)", c_strict),
        ("arm D strict   (tol 0.3)", d_strict),
        ("blind converged exh16", conv_cpu_tight),
        ("blind default   exh8", def_cpu_tight),
    ]
    for label, m in rate_rows:
        hits = sum(1 for k in all_ligs if m.get(k, False))
        icc, deff, neff = icc_design_effect(m, all_ligs)
        cp_lo, cp_hi = clopper_pearson_95(hits, len(all_ligs))
        bs_lo, bs_hi, _ = cluster_bootstrap_rate(m, all_ligs, n_boot, boot_seed)
        print(
            f"{label:<26} {f'{hits}/63 ({100.0*hits/63:4.1f}%)':<14} "
            f"{icc:+7.3f} {deff:6.2f} {neff:7.1f}  "
            f"{f'[{cp_lo:4.1f}, {cp_hi:5.1f}]':<32} [{bs_lo:4.1f}, {bs_hi:5.1f}]"
        )
    print("   deff = 1 + (m-1)*ICC with m=7; a molecule-level interval is too narrow by ~sqrt(deff).")

    print("\n======================================================================")
    print("7. MOLECULE-LEVEL vs CLUSTER-LEVEL PAIRED INFERENCE  (side by side)")
    print("   molecule level: exact McNemar on discordant LIGANDS (what HEADLINE quotes)")
    print("   cluster level : exact sign-flip (Fisher randomisation) on per-cluster")
    print("                   paired differences, + paired t on the cluster deltas,")
    print("                   + cluster bootstrap 95% CI of the rate difference")
    print("======================================================================")
    comparisons = [
        ("C fb   vs blind-exh16  [HEADLINE 4.1/4.8]", c_fallback, conv_cpu_tight, all_ligs),
        ("C str  vs blind-exh16  [HEADLINE 4.4]", c_strict, conv_cpu_tight, all_ligs),
        ("C str  vs blind-exh16  [4.4, N=59]", c_strict, conv_cpu_tight, staged_ligs),
        ("D str  vs blind-exh16  [HEADLINE 4.7]", d_strict, conv_cpu_tight, all_ligs),
        ("D fb   vs blind-exh16  [HEADLINE 4.7]", d_fallback, conv_cpu_tight, all_ligs),
        ("Df str vs blind-exh16  [HEADLINE 4.7]", df_strict, conv_cpu_tight, all_ligs),
        ("Df fb  vs blind-exh16", df_fallback, conv_cpu_tight, all_ligs),
        ("C fb   vs blind-exh8   [withdrawn ref]", c_fallback, def_cpu_tight, all_ligs),
        ("blind-exh16 vs blind-exh8 [5.6 budget]", conv_cpu_tight, def_cpu_tight, all_ligs),
    ]
    for label, arm_map, ref_map, keys in comparisons:
        hits, n, pct, _, _, b, c, p_mol = compare_pair(arm_map, ref_map, keys)
        pc = per_cluster_paired(arm_map, ref_map, keys)
        nets = [pc[cl][0] - pc[cl][1] for cl in clusters_of(keys)]
        deltas = cluster_deltas_pct(arm_map, ref_map, keys)
        p_sf, g_inf, p_floor = sign_flip_exact_p(deltas)
        p_t, mean_delta, _ = cluster_t_test(deltas)
        bs_lo, bs_hi, frac_le0, one_sign, bs_exact = cluster_bootstrap_diff(
            arm_map, ref_map, keys, n_boot, boot_seed
        )
        print()
        print(f"  {label}")
        print(
            f"    molecule level : {hits}/{n} ({pct:4.1f}%)  b={b:2d} c={c:2d}  "
            f"McNemar exact p = {fmt_p(p_mol)}"
        )
        print(
            f"    cluster nets   : "
            + " ".join(f"{cl[:6]}={nets[i]:+d}" for i, cl in enumerate(clusters_of(keys)))
        )
        print(
            f"    cluster level  : {g_inf}/{len(clusters_of(keys))} informative clusters   "
            f"sign-flip exact p = {fmt_p(p_sf)}   (design floor {p_floor:.4f})"
        )
        print(
            f"                     mean cluster delta = {mean_delta:+5.1f} pts   "
            f"paired t(df={len(clusters_of(keys))-1}) p = {fmt_p(p_t)}   "
            f"cluster-boot 95% CI = [{bs_lo:+5.1f}, {bs_hi:+5.1f}] pts"
            f"{'' if bs_exact else ' (Monte Carlo)'}"
        )
        flags = []
        if one_sign and g_inf:
            flags.append(
                f"percentile CI UNINFORMATIVE about the null: no cluster goes the other way, "
                f"so only {100.0*frac_le0:.1f}% of resamples reach 0"
            )
        if p_mol < 0.05 <= p_sf:
            flags.append("molecule-level significance does NOT survive clustering")
        if p_floor > 0.05:
            flags.append(
                f"UNREACHABLE: with {g_inf} informative clusters no cluster-level p below "
                f"{p_floor:.4f} is attainable, whatever the effect size"
            )
        for f in flags:
            print(f"    !! {f}")

    print("\n   NOTE ON THE DESIGN CEILING.  With G clusters all leaning the same way the")
    print("   sign-flip test returns 2^(1-G).  For G=9 that is 0.0039 -- numerically the same")
    print("   as the molecule-level McNemar p for b=9,c=0, because both are 2*(1/2)^9.")
    print("   So 0.0039 is simultaneously the HEADLINE p-value and the best a 9-cluster")
    print("   design could ever produce; the headline obtains it from 9 discordant ligands")
    print("   that sit in 4 clusters.")

    print("\n======================================================================")
    print("8. LEAVE-ONE-CLUSTER-OUT JACKKNIFE of the two headline comparisons")
    print("   (molecule-level McNemar recomputed with one whole cluster removed)")
    print("======================================================================")
    for label, arm_map in [("arm C fallback (4.1)", c_fallback), ("arm C strict (4.4)", c_strict)]:
        print(f"\n  {label} vs converged blind exh16")
        print(f"    {'dropped':<10} {'N':>3}  {'arm':<14} {'blind':<14} {'b':>2} {'c':>2}  {'McNemar p'}")
        for drop in [None] + clusters_of(all_ligs):
            keys = [k for k in all_ligs if k[0] != drop]
            hits, n, pct, _, _, b, c, p = compare_pair(arm_map, conv_cpu_tight, keys)
            hr = sum(1 for k in keys if conv_cpu_tight.get(k, False))
            print(
                f"    {str(drop or '-- none --'):<10} {n:3d}  "
                f"{f'{hits}/{n} ({pct:4.1f}%)':<14} {f'{hr}/{n} ({100.0*hr/n:4.1f}%)':<14} "
                f"{b:2d} {c:2d}  {p:.4f}"
            )

    print("\n======================================================================")
    print("9. VS13 POSE DISPERSION -- cluster-level view (3 clusters, not 20 ligands)")
    print("======================================================================")
    disp_cl = defaultdict(list)
    with open(os.path.join(rdir, "vs13_pose_dispersion_tight.csv")) as f:
        for r in csv.DictReader(f):
            disp_cl[(r["arm"], r["cluster"])].append(float(r["mean_pairwise_core_rmsd"]))
    d_clusters = sorted({c for (_, c) in disp_cl})
    print(f"{'cluster':<10} {'blind mean(A)':>14} {'n':>3} {'tethered mean(A)':>18} {'n':>3} {'ratio':>8}")
    ratios = []
    for cl in d_clusters:
        bv = disp_cl[("blind", cl)]
        tv = disp_cl[("C", cl)]
        mb = sum(bv) / len(bv)
        mt = sum(tv) / len(tv)
        ratios.append(mb / mt)
        print(f"{cl:<10} {mb:14.3f} {len(bv):3d} {mt:18.3f} {len(tv):3d} {mb/mt:8.1f}x")
    print(
        f"{'RANGE':<10} {'':>14} {'':>3} {'':>18} {'':>3} "
        f"{min(ratios):.1f}x - {max(ratios):.1f}x over {len(d_clusters)} clusters"
    )
    print(f"   Cluster-level n = {len(d_clusters)}. The sign-flip design floor at G={len(d_clusters)} is")
    print(f"   {min(1.0, 2.0 ** (1 - len(d_clusters))):.3f}, so NO paired test on these data can reach p<0.05 at the")
    print("   cluster level; the 20-ligand count is 3 clusters x ~7 analogs. The absolute")
    print("   statement (every ligand's mean pairwise spread < 0.35 A) is a descriptive")
    print("   bound and does not need independence; the RATIO is a 3-cluster estimate.")



if __name__ == "__main__":
    main()
