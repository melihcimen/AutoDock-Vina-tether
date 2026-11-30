#!/usr/bin/env python3
"""
rank_experiment.py -- analysis of the --tether_rank experiment (SPEC-tether-rank.md).

QUESTION
  SPEC section 1 adds four pose-ranking modes (clean / penalized / filtered /
  deviation).  The ranking key only decides WHICH pose is printed first; the
  printed affinity and energy components are identical and unpenalised in every
  mode.  So the only thing a mode can change is the identity of MODEL 1, and the
  only thing that matters scientifically is whether that change moves MODEL 1
  closer to or further from the crystal pose.  This script answers:

    (1) how often do the four modes select a DIFFERENT pose,
    (2) when they differ, whose pick is closer to the crystal pose (RMSD),
    (3) separately for arm C (crystal template) and arm D (automatic template),
    (4) with CLUSTER-LEVEL inference, because the design is again 9 protein
        series and not N independent ligands.

HOW IT WORKS -- and why one run per ligand is enough
  SPEC section 2 prints the per-pose deviation block in EVERY mode, always on:

    REMARK TETHER DEV pos atom <i> d <%.3f> tol <%.3f> viol <%.3f>
    REMARK TETHER DEV dih tors <j> delta_deg <%.2f> tol_deg <%.2f> viol_deg <%.2f>
    REMARK TETHER DEV total npos <n> ndih <m> nviol <k> sumviol_norm <%.4f> penalty <%.4f> rank_mode <mode>

  Together with the existing `REMARK VINA RESULT` affinity, that block carries
  every quantity all four ranking keys are defined on.  So the four orderings can
  be RECONSTRUCTED offline from a single anchored run's output, and no ligand has
  to be docked four times.  That is the whole point of the deviation block being
  mode-independent, and it is what makes this experiment cheap.

  Reconstruction has exactly one documented soft spot, and it is reported, not
  hidden: Vina truncates the printed pose list to `--num_modes` AFTER sorting, so
  if a file already holds num_modes poses a different ranking key could in
  principle have surfaced a pose this file does not contain.  Every such file is
  counted and reported, and the measured disagreement rate is then a LOWER BOUND.
  Run the engine with `--num_modes 20` to close the gap.

INPUT
  --manifest CSV with columns: arm,cluster,ligand,pose_file,ref_file
                               (seed optional; extra columns ignored)
  or
  --runs DIR --refs DIR  using the layout  DIR/<arm>/<cluster>/<ligand>.pdbqt
                                     and  DIR/<cluster>/<ligand>.pdbqt

OUTPUT
  A printed report plus, with --out-csv, one row per (arm, cluster, ligand, mode)
  carrying the selected model index, its affinity, its violation summary and its
  RMSD to the crystal reference.

USAGE
  python3 benchmark/rank_experiment.py --manifest <f.csv> [--out-csv <g.csv>]
  python3 benchmark/rank_experiment.py --manifest <f.csv> --check-only
"""

import argparse
import csv
import math
import os
import re
import subprocess
import sys
from collections import defaultdict

sys.dont_write_bytecode = True          # never leave benchmark/__pycache__ behind
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

# The cluster-level machinery is imported from stats.py rather than reimplemented,
# so this script and HEADLINE section 4 cannot drift apart.  Those functions were
# cross-checked against scipy in wave 1 (sign_flip_exact_p on 6 vectors, exact).
try:
    from stats import sign_flip_exact_p, cluster_t_test, fmt_p, clusters_of
except Exception as exc:                                        # pragma: no cover
    sys.exit("cannot import cluster statistics from benchmark/stats.py: %s" % exc)

MODES = ("clean", "penalized", "filtered", "deviation")
MODE_PAIRS = [(a, b) for i, a in enumerate(MODES) for b in MODES[i + 1:]]
SUCCESS_A = 2.0          # project primary metric: success = RMSD < 2.0 A
HYDROGEN = {"H", "HD", "HS"}


# --------------------------------------------------------------------------- #
# SPEC section 2 parsing                                                      #
# --------------------------------------------------------------------------- #

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"


def _strip_brackets(s):
    """Tolerate a literal-minded implementation of SPEC section 2.

    SPEC writes the fields as `d <%.3f>`.  The angle brackets are placeholders,
    but an implementer may print them literally.  Both are accepted here and the
    literal form is reported by --check-only, because the two engines must agree
    byte for byte and this is the one place the SPEC is ambiguous.
    """
    return s[1:-1] if len(s) > 1 and s[0] == "<" and s[-1] == ">" else s


def _kv(tokens, expect_order):
    """Parse `name value name value ...` and enforce SPEC field order."""
    if len(tokens) != 2 * len(expect_order):
        raise ValueError("expected %d fields, got %d: %r"
                         % (len(expect_order), len(tokens) // 2, tokens))
    names = tokens[0::2]
    if names != list(expect_order):
        raise ValueError("field names/order differ from SPEC: %r != %r"
                         % (names, list(expect_order)))
    return [_strip_brackets(v) for v in tokens[1::2]]


class Pose(object):
    """One MODEL block of an anchored run's output pdbqt."""

    __slots__ = ("index", "affinity", "pos", "dih", "npos", "ndih", "nviol",
                 "sumviol_norm", "penalty", "rank_mode", "coords", "elements",
                 "warnings", "had_total", "brackets")

    def __init__(self, index):
        self.index = index
        self.affinity = None
        self.pos = []            # (atom_i, d, tol, viol)
        self.dih = []            # (tors_j, delta_deg, tol_deg, viol_deg)
        self.npos = self.ndih = self.nviol = None
        self.sumviol_norm = self.penalty = None
        self.rank_mode = None
        self.coords = []
        self.elements = []
        self.warnings = []
        self.had_total = False
        self.brackets = False

    # -- the four ranking keys of SPEC section 1 ---------------------------- #
    def key(self, mode):
        if mode == "clean":
            return (self.affinity,)
        if mode == "penalized":
            return (self.affinity + self.penalty,)
        if mode == "filtered":
            return (0 if self.nviol == 0 else 1, self.affinity)
        if mode == "deviation":
            return (self.nviol, self.sumviol_norm, self.affinity)
        raise ValueError("unknown rank mode %r" % mode)

    def heavy(self):
        return [c for c, e in zip(self.coords, self.elements) if e not in HYDROGEN]


def parse_pdbqt(path):
    """Return (poses, file_warnings).  Raises ValueError on a malformed DEV block."""
    poses, warn = [], []
    cur = None
    dev_seen_total_at = None
    with open(path, "r") as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.rstrip("\n")
            s = line.strip()
            if s.startswith("MODEL"):
                cur = Pose(len(poses) + 1)
                dev_seen_total_at = None
                continue
            if s.startswith("ENDMDL"):
                if cur is not None:
                    poses.append(cur)
                    cur = None
                continue
            if cur is None:
                # A single-pose pdbqt may omit MODEL/ENDMDL entirely.
                if s.startswith(("REMARK", "ATOM", "HETATM")):
                    cur = Pose(len(poses) + 1)
                    dev_seen_total_at = None
                else:
                    continue
            if s.startswith("REMARK VINA RESULT"):
                m = re.search(r"REMARK VINA RESULT:\s*(" + NUM + r")", s)
                if m:
                    cur.affinity = float(m.group(1))
                continue
            if s.startswith("REMARK TETHER DEV"):
                if dev_seen_total_at is not None:
                    raise ValueError("%s:%d: DEV line after the `total` line "
                                     "(SPEC: total is always last)" % (path, lineno))
                t = s.split()[3:]
                if not t:
                    raise ValueError("%s:%d: empty DEV line" % (path, lineno))
                kind, rest = t[0], t[1:]
                if "<" in s:
                    cur.brackets = True
                try:
                    if kind == "pos":
                        i, d, tol, viol = _kv(rest, ("atom", "d", "tol", "viol"))
                        cur.pos.append((int(i), float(d), float(tol), float(viol)))
                    elif kind == "dih":
                        j, dd, tol, viol = _kv(rest, ("tors", "delta_deg",
                                                      "tol_deg", "viol_deg"))
                        cur.dih.append((int(j), float(dd), float(tol), float(viol)))
                    elif kind == "total":
                        vals = _kv(rest, ("npos", "ndih", "nviol",
                                          "sumviol_norm", "penalty", "rank_mode"))
                        cur.npos, cur.ndih, cur.nviol = (int(vals[0]), int(vals[1]),
                                                         int(vals[2]))
                        cur.sumviol_norm, cur.penalty = float(vals[3]), float(vals[4])
                        cur.rank_mode = vals[5]
                        cur.had_total = True
                        dev_seen_total_at = lineno
                    else:
                        raise ValueError("unknown DEV record kind %r" % kind)
                except ValueError as e:
                    raise ValueError("%s:%d: %s" % (path, lineno, e))
                continue
            if s.startswith(("ATOM", "HETATM")):
                # pdbqt is column-formatted; fall back to whitespace split if short.
                try:
                    x, y, z = (float(line[30:38]), float(line[38:46]),
                               float(line[46:54]))
                    el = line[77:79].strip() or line[12:16].strip()
                except (ValueError, IndexError):
                    f = line.split()
                    if len(f) < 7:
                        continue
                    x, y, z, el = float(f[5]), float(f[6]), float(f[7]), f[-1]
                cur.coords.append((x, y, z))
                cur.elements.append(el.upper())
    if cur is not None:
        poses.append(cur)
    return poses, warn


def check_poses(path, poses, strict_tol=5e-4):
    """SPEC section 2 conformance.  Returns a list of problem strings."""
    bad = []
    if not poses:
        return ["%s: no MODEL blocks / no poses parsed" % path]
    for p in poses:
        tag = "%s MODEL %d" % (path, p.index)
        if p.affinity is None:
            bad.append("%s: no `REMARK VINA RESULT` affinity" % tag)
        if not p.had_total:
            bad.append("%s: no `REMARK TETHER DEV total` line (SPEC: exactly one)" % tag)
            continue
        if p.brackets:
            bad.append("%s: DEV fields printed with literal angle brackets "
                       "(SPEC shows `<%%.3f>` as a placeholder; the two engines must "
                       "agree -- see RAPOR2 objection I-1)" % tag)
        if len(p.pos) != p.npos:
            bad.append("%s: %d `pos` lines but total says npos=%d"
                       % (tag, len(p.pos), p.npos))
        if len(p.dih) != p.ndih:
            bad.append("%s: %d `dih` lines but total says ndih=%d"
                       % (tag, len(p.dih), p.ndih))
        k = sum(1 for r in p.pos if r[3] > 0.0) + sum(1 for r in p.dih if r[3] > 0.0)
        if k != p.nviol:
            bad.append("%s: nviol=%d but %d lines carry viol>0" % (tag, p.nviol, k))
        want = (sum(r[3] / max(r[2], 1e-6) for r in p.pos)
                + sum(r[3] / max(r[2], 1e-6) for r in p.dih))
        if abs(want - p.sumviol_norm) > max(strict_tol, 1e-3 * max(1.0, want)):
            bad.append("%s: sumviol_norm=%.4f but sum(viol/max(tol,1e-6))=%.4f"
                       % (tag, p.sumviol_norm, want))
        if p.penalty < 0.0:
            bad.append("%s: penalty=%.4f is negative" % (tag, p.penalty))
        if p.nviol == 0 and p.penalty > strict_tol:
            bad.append("%s: nviol=0 but penalty=%.4f > 0" % (tag, p.penalty))
        if p.rank_mode not in MODES:
            bad.append("%s: rank_mode=%r is not one of %s"
                       % (tag, p.rank_mode, "/".join(MODES)))
    return bad


# --------------------------------------------------------------------------- #
# references and RMSD                                                         #
# --------------------------------------------------------------------------- #

def load_reference(path):
    """Heavy-atom coordinates of a crystal reference (.pdbqt/.pdb or .mol2)."""
    xyz = []
    if path.lower().endswith(".mol2"):
        sec = None
        for line in open(path):
            s = line.strip()
            if s.startswith("@<TRIPOS>"):
                sec = s
                continue
            if sec == "@<TRIPOS>ATOM" and s:
                f = s.split()
                if len(f) >= 6 and not f[5].split(".")[0].upper().startswith("H"):
                    xyz.append((float(f[2]), float(f[3]), float(f[4])))
        return xyz
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            try:
                x, y, z = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                el = (line[77:79].strip() or line[12:16].strip()).upper()
            except (ValueError, IndexError):
                continue
            if el not in HYDROGEN:
                xyz.append((x, y, z))
    return xyz


def rmsd_inplace(a, b):
    """In-place heavy-atom RMSD, identity atom mapping, no superposition."""
    if not a or len(a) != len(b):
        return None
    return math.sqrt(sum((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2
                         for p, q in zip(a, b)) / len(a))


def rmsd_obrms(pose_file, model_index, ref_file, tmpdir):
    """Symmetry-aware RMSD via openbabel's obrms -f, for one extracted MODEL."""
    frag = os.path.join(tmpdir, "m%d.pdbqt" % model_index)
    keep, depth = [], 0
    with open(pose_file) as fh:
        for line in fh:
            if line.startswith("MODEL"):
                depth += 1
                continue
            if line.startswith("ENDMDL"):
                depth += 1 if False else 0
                if depth == model_index:
                    break
                continue
            if depth == model_index:
                keep.append(line)
    with open(frag, "w") as fh:
        fh.writelines(keep)
    try:
        out = subprocess.run(["obrms", "-f", ref_file, frag],
                             capture_output=True, text=True, timeout=120)
    except (OSError, subprocess.TimeoutExpired) as e:
        return None, "obrms unavailable: %s" % e
    m = re.search(NUM + r"\s*$", out.stdout.strip())
    return (float(m.group(0)) if m else None), out.stderr.strip()


# --------------------------------------------------------------------------- #
# per-ligand selection                                                        #
# --------------------------------------------------------------------------- #

class LigandResult(object):
    __slots__ = ("arm", "cluster", "ligand", "n_poses", "pick", "rmsd",
                 "status", "note", "truncation_risk", "ties", "rank_mode_file")

    def __init__(self, arm, cluster, ligand):
        self.arm, self.cluster, self.ligand = arm, cluster, ligand
        self.n_poses = 0
        self.pick = {}          # mode -> model index (1-based)
        self.rmsd = {}          # mode -> RMSD of that pick
        self.status = "ok"
        self.note = ""
        self.truncation_risk = False
        self.ties = 0
        self.rank_mode_file = ""


def select(poses, num_modes):
    """mode -> (model_index, n_tied_at_rank1).  Stable: ties keep file order."""
    out = {}
    for mode in MODES:
        ordered = sorted(poses, key=lambda p: (p.key(mode), p.index))
        top = ordered[0]
        tied = sum(1 for p in poses if p.key(mode) == top.key(mode))
        out[mode] = (top.index, tied)
    return out


def analyse_ligand(arm, cluster, ligand, pose_file, ref_file, args, problems):
    r = LigandResult(arm, cluster, ligand)
    try:
        poses, _ = parse_pdbqt(pose_file)
    except (ValueError, OSError) as e:
        r.status, r.note = "parse_error", str(e)
        problems.append(str(e))
        return r
    bad = check_poses(pose_file, poses)
    if bad:
        problems.extend(bad)
        if args.strict:
            r.status, r.note = "nonconforming", bad[0]
            return r
    poses = [p for p in poses if p.affinity is not None and p.had_total]
    if not poses:
        r.status, r.note = "no_usable_pose", "no MODEL with both affinity and DEV total"
        return r
    r.n_poses = len(poses)
    r.rank_mode_file = poses[0].rank_mode or ""
    r.truncation_risk = len(poses) >= args.num_modes
    picks = select(poses, args.num_modes)
    r.ties = max(t for _, t in picks.values())
    by_index = {p.index: p for p in poses}

    ref = load_reference(ref_file) if ref_file and os.path.exists(ref_file) else None
    if ref is None:
        r.status, r.note = "no_reference", "reference file missing: %s" % ref_file
    for mode, (idx, _) in picks.items():
        r.pick[mode] = idx
        if ref is None:
            r.rmsd[mode] = None
            continue
        if args.rmsd == "obrms":
            v, err = rmsd_obrms(pose_file, idx, ref_file, args.tmpdir)
            if v is None:
                r.status, r.note = "rmsd_error", err
            r.rmsd[mode] = v
            continue
        v = rmsd_inplace(by_index[idx].heavy(), ref)
        if v is None:
            # NEVER silently score this as a failure -- audit finding C-1 was
            # exactly that mistake (status=no_output counted as a miss).
            r.status = "ref_atom_mismatch"
            r.note = ("%d heavy atoms in pose, %d in reference"
                      % (len(by_index[idx].heavy()), len(ref)))
        r.rmsd[mode] = v
    return r


# --------------------------------------------------------------------------- #
# input discovery                                                             #
# --------------------------------------------------------------------------- #

def from_manifest(path):
    rows = []
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            need = ("arm", "cluster", "ligand", "pose_file", "ref_file")
            if any(k not in row for k in need):
                sys.exit("manifest %s must have columns: %s" % (path, ",".join(need)))
            base = os.path.dirname(os.path.abspath(path))
            def res(p):
                return p if os.path.isabs(p) else os.path.normpath(os.path.join(base, p))
            rows.append((row["arm"].strip(), row["cluster"].strip(),
                         row["ligand"].strip(), res(row["pose_file"].strip()),
                         res(row["ref_file"].strip())))
    return rows


def from_tree(runs, refs):
    rows = []
    for arm in sorted(os.listdir(runs)):
        ap = os.path.join(runs, arm)
        if not os.path.isdir(ap):
            continue
        for cl in sorted(os.listdir(ap)):
            cp = os.path.join(ap, cl)
            if not os.path.isdir(cp):
                continue
            for fn in sorted(os.listdir(cp)):
                if not fn.endswith(".pdbqt"):
                    continue
                lig = fn[:-6]
                ref = os.path.join(refs, cl, lig + ".pdbqt")
                if not os.path.exists(ref):
                    alt = os.path.join(refs, cl, lig + ".mol2")
                    ref = alt if os.path.exists(alt) else ref
                rows.append((arm, cl, lig, os.path.join(cp, fn), ref))
    return rows


# --------------------------------------------------------------------------- #
# reporting                                                                   #
# --------------------------------------------------------------------------- #

def hr(c="="):
    return c * 78


def report_arm(arm, results, out):
    usable = [r for r in results if r.status == "ok" and all(
        r.rmsd.get(m) is not None for m in MODES)]
    excluded = [r for r in results if r not in usable]
    out.append("")
    out.append(hr())
    out.append("ARM %s -- %d ligand(s) parsed, %d usable, %d excluded"
               % (arm, len(results), len(usable), len(excluded)))
    out.append(hr())
    if excluded:
        by = defaultdict(int)
        for r in excluded:
            by[r.status] += 1
        out.append("  excluded, by status (NOT counted as failures -- finding C-1): "
                   + ", ".join("%s=%d" % kv for kv in sorted(by.items())))
        for r in excluded[:8]:
            out.append("    %-10s %-12s %-14s %s" % (r.cluster, r.ligand, r.status, r.note[:60]))
    trisk = sum(1 for r in usable if r.truncation_risk)
    if trisk:
        out.append("  !! %d of %d files already hold num_modes poses: a different key "
                   "could have surfaced a pose the file does not contain, so every "
                   "disagreement rate below is a LOWER BOUND. Re-run with "
                   "--num_modes 20." % (trisk, len(usable)))
    tie = sum(1 for r in usable if r.ties > 1)
    if tie:
        out.append("  !! %d of %d ligands have a tie at rank 1 under some mode; this "
                   "reconstruction breaks ties by file order, which assumes the "
                   "engine's sort is stable. Vina's std::sort is not guaranteed "
                   "stable, so those ligands are engine-order-dependent."
                   % (tie, len(usable)))
    if not usable:
        out.append("  nothing to compare.")
        return usable

    # ---- 1. how often do the modes differ ------------------------------- #
    out.append("")
    out.append("1. DOES THE MODE CHANGE WHICH POSE IS PRINTED FIRST?")
    out.append("   %-24s %7s %7s %7s" % ("mode pair", "n", "differ", "rate"))
    for a, b in MODE_PAIRS:
        d = sum(1 for r in usable if r.pick[a] != r.pick[b])
        out.append("   %-24s %7d %7d %6.1f%%"
                   % ("%s vs %s" % (a, b), len(usable), d, 100.0 * d / len(usable)))
    allsame = sum(1 for r in usable if len({r.pick[m] for m in MODES}) == 1)
    out.append("   all four modes agree on %d/%d ligands (%.1f%%); at least one "
               "disagreement on %d" % (allsame, len(usable),
                                       100.0 * allsame / len(usable),
                                       len(usable) - allsame))

    # ---- 2. when they differ, who is closer to the crystal pose --------- #
    out.append("")
    out.append("2. WHEN THEY DIFFER, WHOSE POSE IS CLOSER TO THE CRYSTAL POSE?")
    out.append("   %-24s %6s %6s %6s %6s %12s %12s"
               % ("mode pair", "n_dif", "A_win", "B_win", "tie",
                  "mean dRMSD", "median dRMSD"))
    for a, b in MODE_PAIRS:
        dif = [r for r in usable if r.pick[a] != r.pick[b]]
        if not dif:
            out.append("   %-24s %6d %6s %6s %6s %12s %12s"
                       % ("%s vs %s" % (a, b), 0, "-", "-", "-", "-", "-"))
            continue
        aw = sum(1 for r in dif if r.rmsd[a] < r.rmsd[b] - 1e-9)
        bw = sum(1 for r in dif if r.rmsd[b] < r.rmsd[a] - 1e-9)
        ti = len(dif) - aw - bw
        dd = sorted(r.rmsd[a] - r.rmsd[b] for r in dif)
        med = dd[len(dd) // 2] if len(dd) % 2 else 0.5 * (dd[len(dd) // 2 - 1] + dd[len(dd) // 2])
        out.append("   %-24s %6d %6d %6d %6d %+12.3f %+12.3f"
                   % ("%s vs %s" % (a, b), len(dif), aw, bw, ti,
                      sum(dd) / len(dd), med))
    out.append("   dRMSD = RMSD(A's pick) - RMSD(B's pick); NEGATIVE favours A.")
    out.append("   A_win/B_win are counted only on the ligands where the picks differ,")
    out.append("   which is the only subset on which the mode can possibly matter.")

    # ---- success rate per mode (project primary metric) ----------------- #
    out.append("")
    out.append("   success rate per mode (RMSD < %.1f A, all usable ligands):" % SUCCESS_A)
    for m in MODES:
        k = sum(1 for r in usable if r.rmsd[m] < SUCCESS_A)
        mean = sum(r.rmsd[m] for r in usable) / len(usable)
        out.append("     %-11s %3d/%-3d = %5.1f%%   mean RMSD %.3f A"
                   % (m, k, len(usable), 100.0 * k / len(usable), mean))
    return usable


def report_clusters(arm, usable, out):
    """Cluster-level inference: 9 protein series, not N independent ligands."""
    out.append("")
    out.append("3. CLUSTER-LEVEL INFERENCE (arm %s) -- the unit of analysis is the" % arm)
    out.append("   protein series, because analogs inside a series share a receptor,")
    out.append("   a box, a scaffold and a preparation pipeline.")
    cls = clusters_of([(r.cluster, r.ligand) for r in usable])
    out.append("   clusters present: %d (%s)" % (len(cls), ", ".join(cls)))
    if len(cls) < 2:
        out.append("   !! fewer than 2 clusters -- no cluster-level test is possible.")
        return
    out.append("   design floor with G informative clusters = 2^(1-G); at G=9 that is")
    out.append("   0.0039, at G=4 it is 0.1250. A p below the floor is unreachable")
    out.append("   whatever the effect size.")
    for a, b in MODE_PAIRS:
        dif_total = sum(1 for r in usable if r.pick[a] != r.pick[b])
        if dif_total == 0:
            continue
        # (i) continuous: per-cluster mean RMSD difference over ALL ligands
        d_cont, d_rate, nets = [], [], []
        for cl in cls:
            ks = [r for r in usable if r.cluster == cl]
            d_cont.append(sum(r.rmsd[a] - r.rmsd[b] for r in ks) / len(ks))
            ka = sum(1 for r in ks if r.rmsd[a] < SUCCESS_A)
            kb = sum(1 for r in ks if r.rmsd[b] < SUCCESS_A)
            d_rate.append(100.0 * (ka - kb) / len(ks))
            nets.append("%s=%+d" % (cl, ka - kb))
        p1, g1, f1 = sign_flip_exact_p(d_cont)
        pt1, m1, _ = cluster_t_test(d_cont)
        p2, g2, f2 = sign_flip_exact_p(d_rate)
        pt2, m2, _ = cluster_t_test(d_rate)
        out.append("")
        out.append("   %s vs %s   (%d ligand(s) where the picks differ)" % (a, b, dif_total))
        out.append("     cluster nets (success count, %s - %s): %s" % (a, b, " ".join(nets)))
        out.append("     mean RMSD difference : mean %+0.3f A over %d clusters, "
                   "%d informative" % (m1, len(cls), g1))
        out.append("                            sign-flip p = %s (floor %s)   "
                   "paired t(df=%d) p = %s" % (fmt_p(p1), fmt_p(f1), len(cls) - 1, fmt_p(pt1)))
        out.append("     success-rate difference: mean %+0.1f pts, %d informative"
                   % (m2, g2))
        out.append("                            sign-flip p = %s (floor %s)   "
                   "paired t(df=%d) p = %s" % (fmt_p(p2), fmt_p(f2), len(cls) - 1, fmt_p(pt2)))
        if g2 and f2 > 0.05:
            out.append("     !! UNREACHABLE: with %d informative clusters no p below %s"
                       " is attainable, whatever the effect size." % (g2, fmt_p(f2)))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_argument_group("input")
    src.add_argument("--manifest", help="CSV: arm,cluster,ligand,pose_file,ref_file")
    src.add_argument("--runs", help="DIR/<arm>/<cluster>/<ligand>.pdbqt")
    src.add_argument("--refs", help="DIR/<cluster>/<ligand>.pdbqt|.mol2")
    ap.add_argument("--arms", default="", help="comma-separated arms to keep (default all)")
    ap.add_argument("--rmsd", choices=("inplace", "obrms"), default="inplace",
                    help="inplace = identity mapping, no superposition (default); "
                         "obrms = symmetry-aware via openbabel `obrms -f`")
    ap.add_argument("--num-modes", type=int, default=9,
                    help="the engine's --num_modes, for truncation warnings (default 9)")
    ap.add_argument("--strict", action="store_true",
                    help="drop ligands whose DEV block violates SPEC section 2")
    ap.add_argument("--check-only", action="store_true",
                    help="only validate SPEC section 2 conformance, then exit")
    ap.add_argument("--out-csv", help="per-(arm,cluster,ligand,mode) CSV")
    ap.add_argument("--tmpdir", default="/tmp", help="scratch for --rmsd obrms")
    args = ap.parse_args()

    if args.manifest:
        rows = from_manifest(args.manifest)
    elif args.runs and args.refs:
        rows = from_tree(args.runs, args.refs)
    else:
        ap.error("give --manifest, or both --runs and --refs")
    if args.arms:
        keep = {a.strip() for a in args.arms.split(",")}
        rows = [r for r in rows if r[0] in keep]
    if not rows:
        sys.exit("no input rows found")

    problems, results = [], []
    for arm, cl, lig, pf, rf in rows:
        if not os.path.exists(pf):
            problems.append("missing pose file: %s" % pf)
            r = LigandResult(arm, cl, lig)
            r.status, r.note = "missing_pose_file", pf
            results.append(r)
            continue
        results.append(analyse_ligand(arm, cl, lig, pf, rf, args, problems))

    out = []
    out.append(hr())
    out.append("--tether_rank RANKING EXPERIMENT (SPEC-tether-rank.md sections 1-2)")
    out.append(hr())
    out.append("inputs      : %d (arm,cluster,ligand) run(s)" % len(rows))
    out.append("rmsd metric : %s" % ("in-place heavy-atom, identity mapping, no "
                                     "superposition" if args.rmsd == "inplace"
                                     else "obrms -f (symmetry-aware)"))
    modes_in_files = sorted({r.rank_mode_file for r in results if r.rank_mode_file})
    out.append("rank_mode recorded in the input files: %s"
               % (", ".join(modes_in_files) or "(none)"))
    out.append("   (the four orderings below are RECONSTRUCTED from the mode-independent")
    out.append("    DEV block, so the input files' own rank_mode does not matter except")
    out.append("    as a provenance check and for the num_modes truncation caveat.)")

    out.append("")
    out.append("0. SPEC SECTION 2 CONFORMANCE")
    if problems:
        out.append("   %d problem(s):" % len(problems))
        for p in problems[:40]:
            out.append("     - %s" % p)
        if len(problems) > 40:
            out.append("     ... and %d more" % (len(problems) - 40))
    else:
        out.append("   clean: every MODEL carries exactly one `total` line, last; the")
        out.append("   pos/dih line counts match npos/ndih; nviol matches the number of")
        out.append("   lines with viol>0; sumviol_norm reproduces sum(viol/max(tol,1e-6)).")
    if args.check_only:
        print("\n".join(out))
        return 1 if problems else 0

    arms = sorted({r.arm for r in results})
    per_arm_usable = {}
    for arm in arms:
        rs = [r for r in results if r.arm == arm]
        usable = report_arm(arm, rs, out)
        per_arm_usable[arm] = usable
        if usable:
            report_clusters(arm, usable, out)

    out.append("")
    out.append(hr())
    out.append("WHAT THIS ANALYSIS DOES NOT SHOW")
    out.append(hr())
    for line in [
        "* It does not show that a mode which picks a closer pose is a better",
        "  method. The ranking key is chosen by the operator, and picking the",
        "  mode that wins here, on these ligands, is a post-hoc selection over 4",
        "  modes x 2 arms = 8 cells. Any p-value below must be read against that",
        "  multiplicity (Bonferroni alpha = 0.00625), exactly as HEADLINE 4.7 does.",
        "* It does not show the modes differ in the field. They can only differ on",
        "  ligands that HAVE a violated constraint in some pose; on a well-resolved",
        "  arm C template most poses satisfy everything and all four modes collapse",
        "  to `clean` by construction (SPEC S5 states this for `filtered`).",
        "  A low disagreement rate is therefore the expected result, not a null one.",
        "* The reconstruction is a LOWER BOUND on disagreement whenever a file holds",
        "  --num_modes poses (counted per arm above), because the printed pose list",
        "  is truncated after sorting.",
        "* In-place RMSD with identity atom mapping is not symmetry-aware; a",
        "  symmetric ligand can be scored worse than it is. Use --rmsd obrms for",
        "  the project's primary metric. The comparison BETWEEN two picks of the",
        "  same ligand against the same reference is unaffected by this.",
        "* Cluster-level p-values make no independence assumption inside a cluster,",
        "  but they do assume clusters are exchangeable. With 9 clusters the",
        "  smallest attainable p is 0.0039; with 4 informative clusters, 0.1250.",
        "* Nothing here measures affinity, enrichment or run time. The printed",
        "  affinity is unpenalised and identical in every mode by SPEC section 1,",
        "  so a mode cannot change any reported energy -- only which pose is first.",
    ]:
        out.append(line)

    print("\n".join(out))

    if args.out_csv:
        with open(args.out_csv, "w", newline="") as fh:
            w = csv.writer(fh, lineterminator='\n')
            w.writerow(["arm", "cluster", "ligand", "mode", "status", "n_poses",
                        "selected_model", "rmsd_to_crystal", "success_lt_2A",
                        "truncation_risk", "ties_at_rank1", "note"])
            for r in results:
                for m in MODES:
                    v = r.rmsd.get(m)
                    w.writerow([r.arm, r.cluster, r.ligand, m, r.status, r.n_poses,
                                r.pick.get(m, ""), "" if v is None else "%.4f" % v,
                                "" if v is None else int(v < SUCCESS_A),
                                int(r.truncation_risk), r.ties, r.note])
        print("\nwrote %s" % args.out_csv)
    return 0


if __name__ == "__main__":
    sys.exit(main())
