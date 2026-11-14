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
#   STOCK_VINA  default /home/melih/OldAuto/AutoDock-Vina/build/linux/release/vina
# ============================================================================
set -u

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/.." && pwd)
VINA=${VINA:-$ROOT/build/linux/release/vina}
STOCK=${STOCK_VINA:-/home/melih/OldAuto/AutoDock-Vina/build/linux/release/vina}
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

echo ""
[ $fail -eq 0 ] && echo "  ENGINE: PASS (or skipped with reasons above)" || echo "  ENGINE: FAIL"
exit $fail
