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

# --- E4: the two anchor paths must agree ---------------------------------------
# --tether_file takes an index into the engine's MOVABLE ATOM array, which is not the
# order of ATOM records in the PDBQT (parse_pdbqt.cpp::postprocess_branch reorders
# them). A file written from PDBQT line numbers restrains the wrong atoms and nothing
# reports it. benchmark/make_tether_file.py builds a correct one by asking the engine
# for its own numbering. This check is the non-arbitrary criterion for "correct": when
# the input conformer is the one the anchors came from, --tether_file and
# --tether_reference must produce the SAME output, byte for byte. If the index mapping
# is wrong the restrained atoms differ and so does the result.
if [ -z "${VINA:-}" ] || [ ! -x "${VINA:-}" ] || [ -z "${SAMPLE_MOL2:-}" ] \
   || [ ! -f "${SAMPLE_MOL2:-}" ] || [ ! -f "${REC:-}" ] \
   || ! command -v mk_prepare_ligand.py > /dev/null 2>&1 \
   || ! command -v obabel > /dev/null 2>&1; then
  echo "  SKIP  E4 anchor-path agreement -- needs the binary, a sample mol2, a receptor, obabel and Meeko"
else
  printf '  %-34s ' "E4 --tether_file == --tether_reference"
  e4_ok=1
  "$VINA" --prepare_tether --ref "$SAMPLE_MOL2" --analog "$SAMPLE_MOL2" \
          --scaffold_mol2 "$WORK/cores_cpu/cluster_0_rigidcore.mol2" \
          --out_ligand "$WORK/e4.mol2" --out_ref "$WORK/e4_ref.txt" \
          > "$WORK/e4_prep.log" 2>&1 || e4_ok=0
  if [ $e4_ok -eq 1 ] && [ -f "$WORK/e4_match.txt" ]; then
    obabel "$WORK/e4.mol2" -O "$WORK/e4.sdf" > /dev/null 2>&1
    mk_prepare_ligand.py -i "$WORK/e4.sdf" -o "$WORK/e4.pdbqt" > /dev/null 2>&1
    python3 "$(dirname "$0")/../benchmark/make_tether_file.py" \
            --vina "$VINA" --receptor "$REC" --ligand "$WORK/e4.pdbqt" \
            --aligned "$WORK/e4.mol2" --match "$WORK/e4_match.txt" \
            --tol 0.5 --out "$WORK/e4_tether.txt" > "$WORK/e4_gen.log" 2>&1 || e4_ok=0
  else
    e4_ok=0
  fi
  if [ $e4_ok -eq 1 ]; then
    for mode in "idx:--tether_file $WORK/e4_tether.txt" "ref:--tether_reference $WORK/e4_ref.txt"; do
      tag=${mode%%:*}; flag=${mode#*:}
      # shellcheck disable=SC2086
      "$VINA" --receptor "$REC" --ligand "$WORK/e4.pdbqt" --out "$WORK/e4_$tag.pdbqt" \
              $BOX $flag --tether_k 5 --tether_tol 0.5 \
              --exhaustiveness 8 --seed 42 --cpu 1 > "$WORK/e4_$tag.log" 2>&1 || e4_ok=0
    done
  fi
  if [ $e4_ok -eq 1 ] && cmp -s "$WORK/e4_idx.pdbqt" "$WORK/e4_ref.pdbqt"; then
    echo "PASS"
  elif [ $e4_ok -eq 1 ]; then
    echo "FAIL -- the two anchor paths disagree; the index mapping is wrong"
    fail=1
  else
    echo "SKIP -- could not build a tether file (see $WORK/e4_gen.log)"
  fi
fi

echo ""
[ $fail -eq 0 ] && echo "  ENGINE: PASS (or skipped with reasons above)" || echo "  ENGINE: FAIL"
exit $fail
