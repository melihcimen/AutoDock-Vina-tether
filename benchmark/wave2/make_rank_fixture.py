#!/usr/bin/env python3
"""Generate a SPEC-section-2-conformant fixture for rank_experiment.py.

The real data does not exist yet (the flag is being implemented in wave 2), so
this writes a synthetic but fully SPEC-conformant corpus under
forum/fixtures/rank/ so that the analysis script has a PERMANENT input to be
tested against, as the ledger rules require.

Geometry trick that makes the fixture exactly checkable: every pose is the
crystal reference translated rigidly by a known distance along +x, so the
in-place heavy-atom RMSD of a pose equals that distance exactly.  `rmsd` in the
scenario table below IS the RMSD the analysis must report.

Deterministic: no RNG, no clock, no host paths inside the output files.
"""
import csv, math, os, sys

ROOT = "/home/melih/Desktop/tether/forum/fixtures/rank"
CLUSTERS = ["cdk8", "eg5", "mcl1", "p38", "pde2", "pfkfb3", "shp2", "syk", "tnks2"]
LIGANDS = ["lig_2", "lig_3", "lig_4", "lig_5"]
KPOS = 10.0          # --tether_k used by the fixture's notional runs
KDIH = 10.0
TOL = 0.5            # position tolerance, A
TOLDEG = 30.0        # dihedral tolerance, degrees
BASE = [(10.000, 20.000, 30.000), (11.400, 20.000, 30.000), (12.100, 21.200, 30.000),
        (11.400, 22.400, 30.000), (10.000, 22.400, 30.000), (9.300, 21.200, 30.000)]
TETHER_ATOMS = [1, 3, 5]      # 1-based indices into BASE that carry a position anchor

# A pose = (rmsd_A, affinity, [d_i per tethered atom], [|dtheta_deg| per dihedral])
# Scenarios are named by which modes end up disagreeing.
SCEN = {
    # every mode picks MODEL 1: best affinity and fully compliant
    "agree": [
        (0.40, -9.50, [0.20, 0.30, 0.10], []),
        (1.20, -8.90, [0.40, 0.20, 0.30], []),
        (2.60, -8.10, [0.90, 0.40, 0.20], []),
    ],
    # clean picks a violating far pose; penalized/filtered/deviation pick the compliant near one
    "clean_loses": [
        (3.10, -9.40, [1.10, 0.90, 0.20], []),            # nviol 2, penalty large
        (0.50, -8.60, [0.20, 0.10, 0.30], []),            # compliant
        (1.70, -8.20, [0.70, 0.20, 0.10], []),            # nviol 1
    ],
    # penalty too small to flip the order: clean == penalized, filtered/deviation differ
    "penalty_too_small": [
        (2.40, -9.00, [0.52, 0.20, 0.10], []),            # nviol 1, viol 0.02 -> penalty 0.004
        (0.60, -8.95, [0.10, 0.20, 0.30], []),            # compliant
        (3.30, -8.00, [1.40, 1.20, 0.90], []),
    ],
    # nothing is compliant: SPEC S5 says `filtered` must equal `clean`; `deviation` differs
    "none_compliant": [
        (2.90, -9.30, [0.80, 0.70, 0.60], []),            # nviol 3
        (0.80, -8.40, [0.60, 0.20, 0.30], []),            # nviol 1
        (3.60, -8.10, [1.90, 1.50, 1.10], []),            # nviol 3
    ],
    # as clean_loses but with dihedral anchors too, to exercise the dih records
    "clean_loses_dih": [
        (3.40, -9.60, [0.95, 0.20, 0.10], [48.0, 12.0]),  # nviol 2 (1 pos, 1 dih)
        (0.45, -8.80, [0.20, 0.10, 0.30], [11.0, 9.0]),   # compliant
        (1.90, -8.30, [0.30, 0.20, 0.10], [41.0, 8.0]),   # nviol 1 (dih)
    ],
}
# arm C has a validated crystal template, so most poses satisfy the anchors;
# arm D's template is chosen automatically and misses more often.
PLAN = {
    "C": {"cdk8": ["clean_loses", "agree", "agree", "agree"],
          "eg5": ["agree", "agree", "agree", "agree"],
          "mcl1": ["clean_loses_dih", "agree", "agree", "agree"],
          "p38": ["agree", "agree", "agree", "penalty_too_small"],
          "pde2": ["agree", "agree", "agree", "agree"],
          "pfkfb3": ["agree", "agree", "agree", "agree"],
          "shp2": ["clean_loses", "agree", "agree", "agree"],
          "syk": ["agree", "agree", "agree", "agree"],
          "tnks2": ["agree", "agree", "agree", "agree"]},
    "D": {"cdk8": ["clean_loses", "clean_loses", "none_compliant", "agree"],
          "eg5": ["agree", "clean_loses", "agree", "penalty_too_small"],
          "mcl1": ["none_compliant", "clean_loses_dih", "clean_loses", "agree"],
          "p38": ["clean_loses", "agree", "penalty_too_small", "agree"],
          "pde2": ["none_compliant", "none_compliant", "clean_loses", "clean_loses"],
          "pfkfb3": ["clean_loses", "none_compliant", "agree", "clean_loses_dih"],
          "shp2": ["agree", "clean_loses", "agree", "agree"],
          "syk": ["none_compliant", "clean_loses", "clean_loses", "penalty_too_small"],
          "tnks2": ["clean_loses", "agree", "none_compliant", "agree"]},
}


def atom_lines(shift):
    out = []
    for i, (x, y, z) in enumerate(BASE, 1):
        out.append("ATOM  %5d  C   LIG A   1    %8.3f%8.3f%8.3f  0.00  0.00    "
                   "+0.000 C " % (i, x + shift, y, z))
    # one hydrogen, to prove the heavy-atom filter works
    out.append("ATOM  %5d  H   LIG A   1    %8.3f%8.3f%8.3f  0.00  0.00    "
               "+0.000 HD" % (len(BASE) + 1, BASE[0][0] + shift, BASE[0][1] - 1.0,
                              BASE[0][2]))
    return out


def dev_block(ds, dthetas, mode):
    lines, nviol, sumn, pen = [], 0, 0.0, 0.0
    for idx, d in zip(TETHER_ATOMS, ds):
        viol = max(0.0, d - TOL)
        lines.append("REMARK TETHER DEV pos atom %d d %.3f tol %.3f viol %.3f"
                     % (idx, d, TOL, viol))
        if viol > 0.0:
            nviol += 1
        sumn += viol / max(TOL, 1e-6)
        pen += KPOS * viol * viol
    for j, dt in enumerate(dthetas):
        viol = max(0.0, abs(dt) - TOLDEG)
        lines.append("REMARK TETHER DEV dih tors %d delta_deg %.2f tol_deg %.2f "
                     "viol_deg %.2f" % (j, dt, TOLDEG, viol))
        if viol > 0.0:
            nviol += 1
        sumn += viol / max(TOLDEG, 1e-6)
        # SPEC section 1 defines the penalty on the INTERNAL angular unit (radians)
        # while section 2 prints degrees, so this term is not reproducible from the
        # printed fields.  See RAPOR2 objection I-2.
        pen += KDIH * math.radians(viol) ** 2
    lines.append("REMARK TETHER DEV total npos %d ndih %d nviol %d sumviol_norm %.4f "
                 "penalty %.4f rank_mode %s"
                 % (len(TETHER_ATOMS), len(dthetas), nviol, sumn, pen, mode))
    return lines


def write_run(path, poses, mode):
    body = []
    for n, (rmsd, aff, ds, dth) in enumerate(poses, 1):
        body.append("MODEL %d" % n)
        body.append("REMARK VINA RESULT:    %8.1f%11.3f%11.3f" % (aff, 0.000, rmsd))
        body += dev_block(ds, dth, mode)
        body.append("REMARK  Name = fixture")
        body += atom_lines(rmsd)
        body.append("ENDMDL")
    with open(path, "w") as fh:
        fh.write("\n".join(body) + "\n")


def write_ref(path):
    body = ["REMARK synthetic crystal reference for rank_experiment.py fixture"]
    body += atom_lines(0.0)
    with open(path, "w") as fh:
        fh.write("\n".join(body) + "\n")


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "clean"
    for sub in ("ref",) + tuple(os.path.join("out", a) for a in PLAN):
        for cl in CLUSTERS:
            os.makedirs(os.path.join(ROOT, sub, cl), exist_ok=True)
    rows = []
    for cl in CLUSTERS:
        for lig in LIGANDS:
            write_ref(os.path.join(ROOT, "ref", cl, lig + ".pdbqt"))
    for arm, plan in PLAN.items():
        for cl in CLUSTERS:
            for lig, scen in zip(LIGANDS, plan[cl]):
                p = os.path.join(ROOT, "out", arm, cl, lig + ".pdbqt")
                write_run(p, SCEN[scen], mode)
                rows.append({"arm": arm, "cluster": cl, "ligand": lig,
                             "pose_file": os.path.relpath(p, ROOT),
                             "ref_file": os.path.join("ref", cl, lig + ".pdbqt"),
                             "scenario": scen})
    with open(os.path.join(ROOT, "manifest.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, lineterminator="\n", fieldnames=["arm", "cluster", "ligand", "pose_file",
                                           "ref_file", "scenario"])
        w.writeheader()
        for r in rows:
            w.writerow(r)
    # a deliberately malformed file, so --check-only has something to catch
    bad = os.path.join(ROOT, "out", "BAD")
    os.makedirs(bad, exist_ok=True)
    with open(os.path.join(bad, "nonconforming.pdbqt"), "w") as fh:
        fh.write("MODEL 1\n")
        fh.write("REMARK VINA RESULT:        -9.0      0.000      0.000\n")
        fh.write("REMARK TETHER DEV pos atom 1 d 1.200 tol 0.500 viol 0.700\n")
        fh.write("REMARK TETHER DEV total npos 3 ndih 0 nviol 0 sumviol_norm 0.0000 "
                 "penalty 0.0000 rank_mode clean\n")
        fh.write("REMARK TETHER DEV pos atom 3 d 0.100 tol 0.500 viol 0.000\n")
        fh.write("\n".join(atom_lines(0.0)) + "\nENDMDL\n")
    with open(os.path.join(ROOT, "README.txt"), "w") as fh:
        fh.write(
"""forum/fixtures/rank -- SYNTHETIC fixture for AutoDock-Vina/benchmark/rank_experiment.py
=======================================================================================
These files were NOT produced by any docking engine.  They are generated by
final_claude/AutoDock-Vina/benchmark/wave2/make_rank_fixture.py and exist only so the
analysis script has a permanent, version-stable input to be exercised against while the
--tether_rank flag itself is still being implemented (SPEC-tether-rank.md, wave 2).

Layout
  ref/<cluster>/<ligand>.pdbqt      synthetic "crystal" pose
  out/<arm>/<cluster>/<ligand>.pdbqt  synthetic anchored-run output, SPEC section 2 format
  out/BAD/nonconforming.pdbqt       deliberately malformed, for --check-only
  manifest.csv                      arm,cluster,ligand,pose_file,ref_file,scenario

Geometry
  Every pose is the reference translated rigidly along +x by a known distance, so the
  in-place heavy-atom RMSD of a pose EQUALS that distance exactly.  That makes the
  expected output arithmetic rather than approximate.

What it is good for
  Exercising the parser, the SPEC section 2 conformance checks, the four reconstructed
  ranking keys, the disagreement counting, the arm split and the cluster-level sign-flip
  test.  9 clusters x 4 ligands x 2 arms = 72 runs.

What it is NOT good for
  Any scientific conclusion whatsoever.  The affinities, deviations and scenario mix are
  chosen by hand to make all six mode pairs disagree somewhere.  Do not quote a number
  computed from this directory.
""")
    print("wrote %d runs + %d references + manifest.csv under %s"
          % (len(rows), len(CLUSTERS) * len(LIGANDS), ROOT))


if __name__ == "__main__":
    main()
