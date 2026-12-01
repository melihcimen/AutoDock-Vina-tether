#!/bin/bash
# EMPIRICAL spot check of the symmetry-gate fix: hif2a/lig_156 and lig_167.
#
# Why: the fix brings the alignment to 0.22 and 0.11 A from the reference pose (it was
# 10.05 A). But the published number is a dock RESULT. This script re-runs the same
# recipe (armC_engine / armC_knobs) for those two ligands.
#
# A CONTROL ARM IS MANDATORY: the same pipeline also runs with the PUBLISHED
# it is impossible to tell whether a new number comes from the fix or from this
# pipeline. A pipeline that cannot reproduce the published number says nothing.
#
# usage: w6_sym_recheck.sh [config]     config: def | knob | both (default both)
set -u
# The staged hif2a inputs and the output directory live outside this repository.
R=${TETHER_ROOT:-}
[ -n "$R" ] || { echo "set TETHER_ROOT (the staged hif2a inputs are not part of this repo)" >&2; exit 2; }
HERE=$(cd "$(dirname "$0")" && pwd)
W=$R/forum/data/wave4
D=$W/stage15/hif2a
V=${VINA:-$HERE/../build/linux/release/vina}
E=${CHEM_BIN:-$HOME/vs6env/bin}
OUTD=$R/forum/data/wave6; mkdir -p "$OUTD"
CSV=$OUTD/w6_sym_recheck.csv
LIGS=${LIGS:-"lig_156 lig_167"}
SEEDS=${SEEDS:-"42 7 1234 99 2718"}
EXH=16; TK=5; TTOL=0.5; NCPU=4
CFG=${1:-both}
read -r _ CX CY CZ SZ < <(awk '$1=="hif2a"{print}' "$W/vs15/tight_boxes15.txt")
[ -n "${SZ:-}" ] || { echo "no box for this target"; exit 1; }
BOXA=(--center_x "$CX" --center_y "$CY" --center_z "$CZ" --size_x "$SZ" --size_y "$SZ" --size_z "$SZ")
M1=$(head -1 "$D/c0_members.txt")
DOCK=$(tail -n +2 "$D/c0_members.txt")
[ -s "$CSV" ] || echo "config,alignment,member_stem,seed,whole_molecule_rmsd,affinity,npos,nviol,penalty,status" > "$CSV"

WORK=$OUTD/w6_sym_work; mkdir -p "$WORK"

# prep: the NEW binary, with the symmetry gate on. The strict flag follows the config.
prep_new() {           # $1=config
  local cfg=$1 sf="" rd="$WORK/ref_new_$1"
  [ "$cfg" = knob ] && sf=--scaffold_strict
  [ -s "$rd/.done" ] && return 0
  rm -rf "$rd"; mkdir -p "$rd"
  local an="$WORK/an.mol2"; : > "$an"
  for m in $DOCK; do cat "$D/mol2/$m.mol2" >> "$an"; done
  "$V" --prepare_tether --prepare_batch --ref "$D/mol2/$M1.mol2" --analogs "$an" \
       --scaffold_mol2 "$D/cores/cluster_0_rigidcore.mol2" $sf --out_dir "$rd" > "$rd/prep.log" 2>&1
  touch "$rd/.done"
}

# ligand pdbqt generation (same recipe as the benchmark)
mk_pdbqt() {            # $1=ref_dir  $2=lig_dir
  mkdir -p "$2"
  for m in $LIGS; do
    [ -s "$2/$m.pdbqt" ] && continue
    [ -s "$1/$m.mol2" ] || continue
    $E/obabel "$1/$m.mol2" -O "$2/$m.sdf" >/dev/null 2>&1
    $E/python $E/mk_prepare_ligand.py -i "$2/$m.sdf" -o "$2/$m.pdbqt" >/dev/null 2>&1
    rm -f "$2/$m.sdf"
  done
}

run_case() {            # $1=config $2=alignment-label $3=ref_dir $4=lig_dir
  local cfg=$1 al=$2 rd=$3 ld=$4 rt=""
  [ "$cfg" = knob ] && rt="--tether_resolve_tol 0.5"
  for S in $SEEDS; do
    for m in $LIGS; do
      awk -F, -v c="$cfg" -v a="$al" -v m="$m" -v s="$S" \
          'NR>1 && $1==c && $2==a && $3==m && $4==s{f=1} END{exit !f}' "$CSV" && continue
      local o="$WORK/out_${cfg}_${al}_$S"; mkdir -p "$o"
      [ -s "$ld/$m.pdbqt" ] && [ -s "$rd/${m}_ref.txt" ] || {
        echo "$cfg,$al,$m,$S,NA,NA,NA,NA,NA,no_input" >> "$CSV"; continue; }
      "$V" --receptor "$D/receptor.pdbqt" --ligand "$ld/$m.pdbqt" --out "$o/${m}_out.pdbqt" \
           "${BOXA[@]}" --tether_reference "$rd/${m}_ref.txt" \
           --tether_k "$TK" --tether_tol "$TTOL" $rt \
           --exhaustiveness "$EXH" --seed "$S" --cpu "$NCPU" > "$o/$m.log" 2>&1
      local p="$o/${m}_out.pdbqt"
      if [ ! -s "$p" ]; then
        local st=engine_error
        grep -qE 'has no movable ligand atom within' "$o/$m.log" && st=skipped_unresolved
        grep -qiE 'is ambiguous' "$o/$m.log" && st=skipped_ambiguous
        echo "$cfg,$al,$m,$S,NA,NA,NA,NA,NA,$st" >> "$CSV"; continue
      fi
      local aff dev npos nviol pen wm
      aff=$(awk '/^REMARK VINA RESULT/{print $4; exit}' "$p")
      dev=$(grep -m1 'TETHER DEV total' "$p")
      npos=$(printf '%s' "$dev" | grep -oE 'npos [0-9]+' | awk '{print $2}')
      nviol=$(printf '%s' "$dev" | grep -oE 'nviol [0-9]+' | awk '{print $2}')
      pen=$(printf '%s' "$dev" | grep -oE 'penalty [0-9.]+' | awk '{print $2}')
      $E/obabel "$p" -O "$o/${m}_top.mol2" -f 1 -l 1 >/dev/null 2>&1
      wm=$($E/obrms -f "$D/sdf/${m}.sdf" "$o/${m}_top.mol2" 2>/dev/null | awk '{print $NF; exit}')
      echo "$cfg,$al,$m,$S,${wm:-NA},${aff:-NA},${npos:-NA},${nviol:-NA},${pen:-NA},ok" >> "$CSV"
    done
    echo "$cfg/$al seed=$S done"
  done
}

for cfg in def knob; do
  [ "$CFG" = both ] || [ "$CFG" = "$cfg" ] || continue
  prep_new "$cfg"
  mk_pdbqt "$WORK/ref_new_$cfg" "$WORK/lig_new_$cfg"
  run_case "$cfg" new "$WORK/ref_new_$cfg" "$WORK/lig_new_$cfg"
  # CONTROL: the published (wrong) alignment, same pipeline
  if [ "$cfg" = def ]; then PUB=$D/engC_ref_cpu; PLIG=$D/engC_lig_cpu
  else PUB=$D/knob_ref_t0.5_s1_k5; PLIG=$D/knob_lig_t0.5_s1_k5; fi
  run_case "$cfg" published "$PUB" "$PLIG"
done
echo "--- CSV: $CSV"
