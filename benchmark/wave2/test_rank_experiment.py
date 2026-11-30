#!/usr/bin/env python3
"""Syntactic + behavioural self-test of benchmark/rank_experiment.py.

Runs against the permanent fixture at forum/fixtures/rank (no /tmp inputs), so
this is usable as a ledger claim command.  Checks, in order:

  T1  the SPEC section 2 parser accepts the conformant corpus (72 runs)
  T2  --check-only REJECTS a DEV line printed after the `total` line
  T3  --check-only REJECTS an nviol that disagrees with the viol>0 line count
  T4  --check-only REJECTS a sumviol_norm that is not sum(viol/max(tol,1e-6))
  T5  each of the four ranking keys picks the pose the SPEC says it must, on all
      five hand-built scenarios, including the dihedral one
  T6  SPEC S5: when no pose satisfies every constraint, `filtered` order ==
      `clean` order (checked on the whole ordering, not just rank 1)
  T7  no-anchor contract: a MODEL with no DEV block at all is reported, not
      silently ranked (SPEC S1 says the DEV lines are not printed then)
  T8  the arm split keeps arm C and arm D apart and both reach the cluster test
  T9  the fixture's geometry identity: in-place RMSD == the designed translation
"""
import os, subprocess, sys, tempfile

sys.dont_write_bytecode = True          # never leave benchmark/__pycache__ behind
HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.dirname(HERE)
FIX = "/home/melih/Desktop/tether/forum/fixtures/rank"
sys.path.insert(0, BENCH)
import rank_experiment as RX                                    # noqa: E402

FAILED = []


def check(name, cond, detail=""):
    print("%-4s %-62s %s" % ("PASS" if cond else "FAIL", name, detail))
    if not cond:
        FAILED.append(name)


def run_cli(*args):
    p = subprocess.run([sys.executable, "-I", "-B", os.path.join(BENCH, "rank_experiment.py")]
                       + list(args), capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def tmp_pdbqt(body):
    fh = tempfile.NamedTemporaryFile("w", suffix=".pdbqt", delete=False)
    fh.write(body)
    fh.close()
    return fh.name


HEAD = ("MODEL 1\nREMARK VINA RESULT:        -9.0      0.000      0.000\n")
ATOMS = "ATOM      1  C   LIG A   1      10.000  20.000  30.000  0.00  0.00    +0.000 C \nENDMDL\n"

# ---------------------------------------------------------------- T1
rc, out = run_cli("--manifest", os.path.join(FIX, "manifest.csv"), "--check-only")
check("T1 conformant corpus accepted", rc == 0 and "0 problem" not in out
      and "problem(s)" not in out, "exit=%d" % rc)
check("T1b corpus size is 72 runs", "inputs      : 72 " in out)

# ---------------------------------------------------------------- T2
rc, out = run_cli("--manifest", os.path.join(FIX, "manifest_bad.csv"), "--check-only")
check("T2 DEV line after `total` rejected",
      rc == 1 and "DEV line after the `total` line" in out, "exit=%d" % rc)

# ---------------------------------------------------------------- T3 / T4
bad_nviol = tmp_pdbqt(HEAD
    + "REMARK TETHER DEV pos atom 1 d 1.200 tol 0.500 viol 0.700\n"
    + "REMARK TETHER DEV total npos 1 ndih 0 nviol 0 sumviol_norm 1.4000 "
      "penalty 4.9000 rank_mode clean\n" + ATOMS)
poses, _ = RX.parse_pdbqt(bad_nviol)
bad = RX.check_poses(bad_nviol, poses)
check("T3 nviol inconsistent with viol>0 count rejected",
      any("nviol=0 but 1 lines carry viol>0" in b for b in bad), "; ".join(bad)[:70])

bad_sum = tmp_pdbqt(HEAD
    + "REMARK TETHER DEV pos atom 1 d 1.200 tol 0.500 viol 0.700\n"
    + "REMARK TETHER DEV total npos 1 ndih 0 nviol 1 sumviol_norm 0.7000 "
      "penalty 4.9000 rank_mode clean\n" + ATOMS)
poses, _ = RX.parse_pdbqt(bad_sum)
bad = RX.check_poses(bad_sum, poses)
check("T4 wrong sumviol_norm rejected (0.7 vs 1.4)",
      any("sumviol_norm" in b for b in bad), "; ".join(bad)[:70])

bad_order = tmp_pdbqt(HEAD
    + "REMARK TETHER DEV pos tol 0.500 atom 1 d 1.200 viol 0.700\n"
    + "REMARK TETHER DEV total npos 1 ndih 0 nviol 1 sumviol_norm 1.4000 "
      "penalty 4.9000 rank_mode clean\n" + ATOMS)
try:
    RX.parse_pdbqt(bad_order)
    check("T4b permuted field order rejected", False, "parser accepted it")
except ValueError as e:
    check("T4b permuted field order rejected", "order differ from SPEC" in str(e))

# ---------------------------------------------------------------- T5 / T6
EXPECT = {                      # scenario -> expected rank-1 model per mode
    "agree":             {"clean": 1, "penalized": 1, "filtered": 1, "deviation": 1},
    "clean_loses":       {"clean": 1, "penalized": 2, "filtered": 2, "deviation": 2},
    "penalty_too_small": {"clean": 1, "penalized": 1, "filtered": 2, "deviation": 2},
    "none_compliant":    {"clean": 1, "penalized": 2, "filtered": 1, "deviation": 2},
    "clean_loses_dih":   {"clean": 1, "penalized": 2, "filtered": 2, "deviation": 2},
}
import csv as _csv
seen = {}
with open(os.path.join(FIX, "manifest.csv"), newline="") as fh:
    for row in _csv.DictReader(fh):
        seen.setdefault(row["scenario"], os.path.join(FIX, row["pose_file"]))
for scen, want in EXPECT.items():
    if scen not in seen:
        check("T5 %s present in fixture" % scen, False)
        continue
    poses, _ = RX.parse_pdbqt(seen[scen])
    got = {m: i for m, (i, _) in RX.select(poses, 9).items()}
    check("T5 %-18s picks %s" % (scen, want), got == want, "got %s" % got)

poses, _ = RX.parse_pdbqt(seen["none_compliant"])
order_clean = [p.index for p in sorted(poses, key=lambda p: (p.key("clean"), p.index))]
order_filt = [p.index for p in sorted(poses, key=lambda p: (p.key("filtered"), p.index))]
check("T6 SPEC S5: no compliant pose => filtered order == clean order",
      order_clean == order_filt, "%s vs %s" % (order_clean, order_filt))

# ---------------------------------------------------------------- T7
no_dev = tmp_pdbqt(HEAD + ATOMS)
poses, _ = RX.parse_pdbqt(no_dev)
bad = RX.check_poses(no_dev, poses)
check("T7 SPEC S1: MODEL with no DEV block is reported, not ranked",
      any("no `REMARK TETHER DEV total` line" in b for b in bad), "; ".join(bad)[:70])

# ---------------------------------------------------------------- T8
rc, out = run_cli("--manifest", os.path.join(FIX, "manifest.csv"))
check("T8 arm C and arm D analysed separately",
      "ARM C -- 36 ligand(s) parsed, 36 usable" in out
      and "ARM D -- 36 ligand(s) parsed, 36 usable" in out, "exit=%d" % rc)
check("T8b cluster-level sign-flip reached on both arms",
      out.count("3. CLUSTER-LEVEL INFERENCE") == 2
      and out.count("clusters present: 9") == 2)
check("T8c design floor reported", "floor 0.0039" in out and "floor 0.1250" in out)
check("T8d UNREACHABLE flag fires where the floor exceeds 0.05",
      "UNREACHABLE: with 3 informative clusters" in out)

# ---------------------------------------------------------------- T9
poses, _ = RX.parse_pdbqt(seen["clean_loses"])
ref = RX.load_reference(os.path.join(FIX, "ref", "cdk8", "lig_2.pdbqt"))
check("T9a reference has 6 heavy atoms (H filtered out)", len(ref) == 6, str(len(ref)))
d = [RX.rmsd_inplace(p.heavy(), ref) for p in poses]
check("T9b in-place RMSD equals the designed translation",
      all(abs(a - b) < 1e-9 for a, b in zip(d, (3.10, 0.50, 1.70))),
      "%s" % ["%.3f" % v for v in d])
check("T9c mismatched atom count returns None, never 0.0",
      RX.rmsd_inplace(poses[0].heavy()[:3], ref) is None)

# ---------------------------------------------------------------- T10
# Byte-level parity with the format the CPU engine actually emits.  The regexes
# below are the ones codex's own ledger claims spec.cpu.S2 / spec.cpu.rank-modes
# assert against the shipped binary:
#   pos   atom %d d %.3f tol %.3f viol %.3f
#   dih   tors %d delta_deg %+.2f tol_deg %.2f viol_deg %.2f   <- delta_deg is SIGNED
#   total npos %d ndih %d nviol %d sumviol_norm %.4f penalty %.4f rank_mode %s
signed = tmp_pdbqt(HEAD
    + "REMARK TETHER DEV pos atom 2 d 0.612 tol 0.500 viol 0.112\n"
    + "REMARK TETHER DEV pos atom 8 d 0.100 tol 0.500 viol 0.000\n"
    + "REMARK TETHER DEV pos atom 27 d 0.200 tol 0.500 viol 0.000\n"
    + "REMARK TETHER DEV dih tors 0 delta_deg 37.00 tol_deg 8.00 viol_deg 29.00\n"
    + "REMARK TETHER DEV dih tors 2 delta_deg -48.00 tol_deg 19.00 viol_deg 29.00\n"
    + "REMARK TETHER DEV total npos 3 ndih 2 nviol 3 sumviol_norm 5.3753 "
      "penalty 7.8109 rank_mode deviation\n" + ATOMS)
poses, _ = RX.parse_pdbqt(signed)
bad = RX.check_poses(signed, poses)
check("T10a CPU engine's emitted format parses and conforms", not bad, "; ".join(bad)[:90])
check("T10b negative delta_deg is read as signed",
      poses and poses[0].dih[1][1] == -48.0,
      str(poses[0].dih if poses else None))
check("T10c sumviol_norm = 0.112/0.5 + 29/8 + 29/19 = 5.3753 (degrees over "
      "degrees for dih, A over A for pos -- dimensionless either way)",
      abs(0.112 / 0.5 + 29.0 / 8.0 + 29.0 / 19.0 - 5.3753) < 5e-4)
check("T10d rank_mode deviation accepted", poses[0].rank_mode == "deviation")

for f in (bad_nviol, bad_sum, bad_order, no_dev, signed):
    os.unlink(f)

print("")
if FAILED:
    print("RANK-SELFTEST: FAIL (%d) -- %s" % (len(FAILED), ", ".join(FAILED)))
    sys.exit(1)
print("RANK-SELFTEST: ALL PASS")
