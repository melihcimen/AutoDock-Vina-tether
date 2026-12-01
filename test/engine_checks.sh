#!/bin/bash
# ============================================================================
# engine_checks.sh -- checks that need a built binary. Run via
# test/run_tests.sh --engines (not meant to be useful on its own).
#
# Each check SKIPS with a stated reason when its inputs are missing. It never
# passes vacuously: a skip is printed and counted.
#
#   D1  determinism   -- same binary, same seed, same input -> identical output
#   D2  seed sensitivity -- different seeds DO differ (proves D1 is not a
#                           constant-output artefact)
#   R1  untethered regression -- with no tether flags, output is byte-identical
#                               to a pristine upstream build, if one is present
#
# Paths:
#   VINA        default build/linux/release/vina  (this tree)
#   STOCK_VINA  default $HOME/OldAuto/AutoDock-Vina/build/linux/release/vina
# ============================================================================
set -u

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/.." && pwd)
VINA=${VINA:-$ROOT/build/linux/release/vina}
STOCK=${STOCK_VINA:-$HOME/OldAuto/AutoDock-Vina/build/linux/release/vina}
PARENT=$(cd "$ROOT/.." && pwd)   # GPU engines default to THIS tree's siblings, not an absolute path
CUDA_BIN=${CUDA_REPO:-$PARENT/Vina-CUDA/Vina-CUDA_v1.1}/Vina-GPU-2-1-CUDA
OPENCL_BIN=${OPENCL_REPO:-$PARENT/Vina-GPU-2.1/AutoDock-Vina-GPU-2.1}/AutoDock-Vina-GPU-2-1
WORK=${TMPDIR:-/tmp}/vina_engine_$$
mkdir -p "$WORK"; trap 'rm -rf "$WORK"' EXIT

# 1iep receptor + ligand as PDBQT. basic_docking/data ships only SDF/PDB (prep
# is a Meeko step), so the already-prepared pair under example/python_scripting
# is used instead; the box is the one recorded in
# example/basic_docking/solution/1iep_receptor.box.txt.
EX=$ROOT/example/python_scripting
REC=$EX/1iep_receptor.pdbqt
LIG=$EX/1iep_ligand.pdbqt
BOX="--center_x 15.190 --center_y 53.903 --center_z 16.917 --size_x 20 --size_y 20 --size_z 20"
fail=0

need() { for p in "$@"; do [ -e "$p" ] || return 1; done; return 0; }

dock() { # dock <binary> <out> <seed>
  "$1" --receptor "$REC" --ligand "$LIG" $BOX \
       --exhaustiveness 2 --num_modes 3 --seed "$3" \
       --out "$2" --cpu 1 > "$2.log" 2>&1
}

# --- D1 / D2 -----------------------------------------------------------------
if ! need "$VINA" "$REC" "$LIG"; then
  echo "  SKIP  D1/D2 determinism -- missing $( need "$VINA" || echo "binary $VINA"; need "$REC" "$LIG" || echo "example inputs" )"
else
  printf '  %-34s ' "D1 determinism (seed 42 twice)"
  dock "$VINA" "$WORK/a.pdbqt" 42
  dock "$VINA" "$WORK/b.pdbqt" 42
  if cmp -s "$WORK/a.pdbqt" "$WORK/b.pdbqt"; then echo "PASS"; else echo "FAIL -- same seed gave different output"; fail=1; fi

  printf '  %-34s ' "D2 seed sensitivity (42 vs 7)"
  dock "$VINA" "$WORK/c.pdbqt" 7
  if cmp -s "$WORK/a.pdbqt" "$WORK/c.pdbqt"; then
    echo "FAIL -- different seeds gave identical output (D1 may be vacuous)"; fail=1
  else echo "PASS"; fi
fi

# --- R1 ----------------------------------------------------------------------
if ! need "$STOCK"; then
  echo "  SKIP  R1 untethered regression -- no pristine upstream binary at $STOCK"
  echo "        (build one from the v1.2.5 checkout to enable this check)"
elif ! need "$VINA" "$REC" "$LIG"; then
  echo "  SKIP  R1 untethered regression -- missing this tree's binary or example inputs"
else
  printf '  %-34s ' "R1 untethered == stock, byte for byte"
  dock "$VINA"  "$WORK/mod.pdbqt"   42
  dock "$STOCK" "$WORK/stock.pdbqt" 42
  # Compare pose records only: the REMARK block carries the build's git version.
  grep -v '^REMARK' "$WORK/mod.pdbqt"   > "$WORK/mod.body"
  grep -v '^REMARK' "$WORK/stock.pdbqt" > "$WORK/stock.body"
  if cmp -s "$WORK/mod.body" "$WORK/stock.body"; then echo "PASS"
  else
    echo "FAIL -- tether build diverges from stock with no tether flags"
    diff "$WORK/stock.body" "$WORK/mod.body" | head -6 | sed 's/^/      /'
    fail=1
  fi
fi

# --- E1 / E2: Cross-engine non-docking golden-file parity --------------------
SAMPLE_MOL2=$ROOT/example/docking_with_macrocycles/data/BACE_1_ligand.mol2
if ! need "$VINA" "$CUDA_BIN" "$OPENCL_BIN" "$SAMPLE_MOL2"; then
  echo "  SKIP  E1/E2 cross-engine prep parity -- need CPU, CUDA, OpenCL binaries and $SAMPLE_MOL2"
else
  printf '  %-34s ' "E1 cross-engine --cluster_ligands"
  cat "$SAMPLE_MOL2" "$SAMPLE_MOL2" > "$WORK/db2.mol2"
  e1_ok=1
  for pair in "cpu:$VINA" "cuda:$CUDA_BIN" "opencl:$OPENCL_BIN"; do
    tag=${pair%%:*}; bin=${pair#*:}
    "$bin" --cluster_ligands --rigid_core --database "$WORK/db2.mol2" \
           --out_clusters "$WORK/cl_${tag}.txt" --core_dir "$WORK/cores_${tag}" \
           > "$WORK/cl_${tag}.log" 2>&1 || e1_ok=0
  done
  if [ $e1_ok -eq 1 ] && cmp -s "$WORK/cl_cpu.txt" "$WORK/cl_cuda.txt" \
     && cmp -s "$WORK/cl_cpu.txt" "$WORK/cl_opencl.txt" \
     && cmp -s "$WORK/cores_cpu/cluster_0_rigidcore.mol2" "$WORK/cores_cuda/cluster_0_rigidcore.mol2" \
     && cmp -s "$WORK/cores_cpu/cluster_0_rigidcore.mol2" "$WORK/cores_opencl/cluster_0_rigidcore.mol2"; then
    echo "PASS"
  else
    echo "FAIL -- --cluster_ligands output differs across CPU/CUDA/OpenCL"
    fail=1
  fi

  printf '  %-34s ' "E2 cross-engine --prepare_tether"
  e2_ok=1
  for pair in "cpu:$VINA" "cuda:$CUDA_BIN" "opencl:$OPENCL_BIN"; do
    tag=${pair%%:*}; bin=${pair#*:}
    "$bin" --prepare_tether --ref "$SAMPLE_MOL2" --analog "$SAMPLE_MOL2" \
           --scaffold_mol2 "$WORK/cores_cpu/cluster_0_rigidcore.mol2" \
           --out_ligand "$WORK/al_${tag}.mol2" --out_ref "$WORK/ref_${tag}.txt" \
           > "$WORK/pt_${tag}.log" 2>&1 || e2_ok=0
  done
  if [ $e2_ok -eq 1 ] && cmp -s "$WORK/al_cpu.mol2" "$WORK/al_cuda.mol2" \
     && cmp -s "$WORK/al_cpu.mol2" "$WORK/al_opencl.mol2" \
     && cmp -s "$WORK/ref_cpu.txt" "$WORK/ref_cuda.txt" \
     && cmp -s "$WORK/ref_cpu.txt" "$WORK/ref_opencl.txt"; then
    echo "PASS"
  else
    echo "FAIL -- --prepare_tether output differs across CPU/CUDA/OpenCL"
    fail=1
  fi
fi

# --- E3: Input validation (negative tol/k and duplicate atom rejection) ------
if ! need "$VINA" "$REC" "$LIG"; then
  echo "  SKIP  E3 input validation -- missing binary or example inputs"
else
  printf '  %-34s ' "E3 negative tol & duplicate atom"
  printf '0 15.0 53.0 16.0 -0.5\n' > "$WORK/bad_neg_tol.txt"
  printf '0 15.0 53.0 16.0 0.5\n0 16.0 53.0 16.0 0.5\n' > "$WORK/bad_dup_atom.txt"
  e3_ok=1
  if "$VINA" --receptor "$REC" --ligand "$LIG" $BOX --score_only \
             --tether_file "$WORK/bad_neg_tol.txt" > "$WORK/e3_neg.log" 2>&1; then
    e3_ok=0
  fi
  if "$VINA" --receptor "$REC" --ligand "$LIG" $BOX --score_only \
             --tether_file "$WORK/bad_dup_atom.txt" > "$WORK/e3_dup.log" 2>&1; then
    e3_ok=0
  fi
  if [ $e3_ok -eq 1 ]; then echo "PASS"; else echo "FAIL -- accepted invalid tether input"; fail=1; fi
fi

# --- E4: the engine's atom numbering, against committed expected data -----------
# `--tether_file` indexes the engine's MOVABLE ATOM array, and PDBQT ATOM line order is
# a PERMUTATION of it (parse_pdbqt.cpp::postprocess_branch reorders; 27 of 39 atoms
# differ on the ligand used here). A tether file built from line numbers restrains the
# wrong atoms and nothing reports it.
#
# validation/1t46 already carries the evidence: `vina_atoms.txt` is the index-to-coordinate
# map harvested from a k=0 all-atom dummy pass, `scaffold_fixed.tether` is the correct
# triad in engine index order, and `scaffold_auto_FILEORDER_BUGGY.tether` is the same
# three coordinates with line-order indices, kept as a cautionary example.
#
# Three assertions, none of them a threshold:
#   1. a live k=0 all-atom probe reproduces the committed vina_atoms.txt map
#   2. the indices in scaffold_fixed.tether point at the coordinates it lists
#   3. the indices in the BUGGY file do not, which is what makes assertion 2 meaningful
V46=$ROOT/validation/1t46
if [ ! -x "${VINA:-}" ] || [ ! -f "$V46/ligand.pdbqt" ] || [ ! -f "$V46/receptor.pdbqt" ] \
   || [ ! -f "$V46/vina_atoms.txt" ] || [ ! -f "$V46/scaffold_fixed.tether" ] \
   || [ ! -f "$V46/scaffold_auto_FILEORDER_BUGGY.tether" ]; then
  echo "  SKIP  E4 engine atom numbering -- missing binary or validation/1t46 inputs"
else
  printf '  %-34s ' "E4 engine atom numbering"
  n46=$(grep -c '^ATOM' "$V46/ligand.pdbqt")
  : > "$WORK/e4_probe.txt"
  k=0; while [ "$k" -lt "$n46" ]; do echo "$k 0.0 0.0 0.0 0.5" >> "$WORK/e4_probe.txt"; k=$((k+1)); done
  "$VINA" --receptor "$V46/receptor.pdbqt" --ligand "$V46/ligand.pdbqt" \
          --tether_file "$WORK/e4_probe.txt" --tether_k 0 --score_only --autobox \
          > "$WORK/e4_probe.log" 2>&1
  python3 - "$WORK/e4_probe.log" "$V46/vina_atoms.txt" "$V46/scaffold_fixed.tether" \
             "$V46/scaffold_auto_FILEORDER_BUGGY.tether" > "$WORK/e4_verdict.txt" 2>&1 <<'PYE4'
import math, re, sys
RX = re.compile(r"atom (\d+) at current coords \(([-\d.,\s]+)\)")
def load_map(path):
    m = {}
    for line in open(path, errors="replace"):
        g = RX.search(line)
        if g:
            m[int(g.group(1))] = tuple(float(x) for x in g.group(2).split(","))
    return m
def load_tether(path):
    rows = []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        rows.append((int(f[0]), (float(f[1]), float(f[2]), float(f[3]))))
    return rows
live, expected = load_map(sys.argv[1]), load_map(sys.argv[2])
if not live:
    print("FAIL probe produced no mapping"); sys.exit(1)
if set(live) != set(expected):
    print("FAIL probe mapped %d atoms, committed map has %d" % (len(live), len(expected))); sys.exit(1)
worst = max(math.dist(live[i], expected[i]) for i in live)
if worst > 0.01:
    print("FAIL probe map differs from vina_atoms.txt by up to %.4f A" % worst); sys.exit(1)
def consistent(path):
    return all(math.dist(live[i], xyz) <= 0.01 for i, xyz in load_tether(path) if i in live)
if not consistent(sys.argv[3]):
    print("FAIL scaffold_fixed.tether indices do not match their own coordinates"); sys.exit(1)
if consistent(sys.argv[4]):
    print("FAIL the file-order file also matches, so this check proves nothing"); sys.exit(1)
print("OK probe reproduces %d atoms (worst %.4f A); fixed file consistent, file-order file not"
      % (len(live), worst))
PYE4
  if grep -q '^OK' "$WORK/e4_verdict.txt"; then
    echo "PASS"
  else
    echo "FAIL -- $(head -1 "$WORK/e4_verdict.txt")"
    fail=1
  fi
fi

echo ""
[ $fail -eq 0 ] && echo "  ENGINE: PASS (or skipped with reasons above)" || echo "  ENGINE: FAIL"
exit $fail
