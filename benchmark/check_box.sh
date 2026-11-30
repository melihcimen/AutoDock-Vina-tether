#!/bin/bash
# ============================================================================
# check_box.sh -- Rotational containment gate (Audit finding C-4).
#
# Checks that every ligand in a target series fits inside the cubic search box
# with full 3D rotational clearance around its root atom:
#
#   box_side >= max_interatomic + 2.085 A
#
# Why: Vina's randomize() places the root atom (node 0) inside [corner1, corner2]
# and picks a uniform random quaternion orientation; if box_side < max_span,
# peripheral atoms land outside the grid and suffer the 10^6 / A out-of-bounds
# penalty (the mechanism behind the 100% failure on sav1_2229 at 14.37 A).
#
# usage:
#   bash benchmark/check_box.sh <box_side_A> <ligand1.pdbqt> [<ligand2.pdbqt> ...]
#   bash benchmark/check_box.sh --dir <staged_target_dir> [<box_file>]
#
# Exit code: 0 if all ligands pass, 1 if any ligand violates the clearance gate.
# ============================================================================
set -u

HERE=$(cd "$(dirname "$0")" && pwd)
GEOM_AWK=$HERE/pdbqt_geom.awk
CLEARANCE=2.085

if [ ! -f "$GEOM_AWK" ]; then
  echo "ERROR: missing $GEOM_AWK" >&2
  exit 2
fi

if [ "${1:-}" = "--dir" ]; then
  D=${2:?usage: check_box.sh --dir <staged_target_dir> [box_file]}
  BFILE=${3:-$D/box.txt}
  if [ ! -f "$BFILE" ]; then
    echo "ERROR: box file not found: $BFILE" >&2
    exit 2
  fi
  BOX_SIDE=$(awk '{print $4}' "$BFILE")
  if [ -f "$D/c0_members.txt" ]; then
    LIG_ARGS=()
    for m in $(cat "$D/c0_members.txt"); do
      LIG_ARGS+=("$D/ligs/$m.pdbqt")
    done
    set -- "$BOX_SIDE" "${LIG_ARGS[@]}"
  else
    set -- "$BOX_SIDE" "$D"/ligs/*.pdbqt
  fi
fi

if [ $# -lt 2 ]; then
  echo "usage: check_box.sh <box_side_A> <ligand.pdbqt>..." >&2
  echo "   or: check_box.sh --dir <staged_target_dir> [box_file]" >&2
  exit 2
fi

BOX_SIDE=$1
shift

fail=0
checked=0
for lig in "$@"; do
  [ -f "$lig" ] || continue
  checked=$((checked + 1))
  geom=$(awk -f "$GEOM_AWK" "$lig")
  max_ia=$(printf '%s\n' "$geom" | awk -F= '{for(i=1;i<=NF;i++) if($i~/max_interatomic$/) print $(i+1)}' | awk '{print $1}')
  verdict=$(awk -v box="$BOX_SIDE" -v ia="$max_ia" -v clr="$CLEARANCE" 'BEGIN {
    req = ia + clr;
    if (box + 1e-6 >= req) printf "PASS (box %.3f >= req %.3f = span %.3f + %.3f)", box, req, ia, clr;
    else                   printf "FAIL (box %.3f <  req %.3f = span %.3f + %.3f)", box, req, ia, clr;
  }')
  printf '  %-28s %s\n' "$(basename "$lig")" "$verdict"
  case "$verdict" in FAIL*) fail=$((fail + 1));; esac
done

if [ $checked -eq 0 ]; then
  echo "ERROR: no ligand files found to check" >&2
  exit 2
fi

if [ $fail -gt 0 ]; then
  echo "BOX CHECK: FAIL ($fail of $checked ligand(s) exceed rotational clearance in ${BOX_SIDE} A box)"
  exit 1
else
  echo "BOX CHECK: PASS (all $checked ligand(s) fit in ${BOX_SIDE} A box with >= ${CLEARANCE} A clearance)"
  exit 0
fi
