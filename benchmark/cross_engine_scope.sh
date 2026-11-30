#!/bin/bash
# P1 -- cross-engine scope check on the PLB headline arms.
# Arm A (blind, K=8) and arm C (crystal-template tether, members 2..8), canonical
# tight box, seed 42 only: the question is ENGINE AGREEMENT, not effect size.
# CUDA rows are reused from the committed VS11/VS12 CSVs; this runs CPU + OpenCL.
# usage: scope.sh <engine cpu|opencl> <cluster>
set +u
HERE=$(cd "$(dirname "$0")" && pwd)
SP=${SP:-/tmp/claude-1000/-home-melih-AutoDock-Vina/dda0c0cf-efed-4622-9adb-8fa1e9e83746/scratchpad}
B=${B:-$SP/bench}; W=${W:-$SP/p1}
E=${CHEM_BIN:-$HOME/vs6env/bin}
V=${VINA:-$HERE/../build/linux/release/vina}
G=${GPU_VINA:-$HERE/../../Vina-CUDA/Vina-CUDA_v1.1/Vina-GPU-2-1-CUDA}
O_CL=${OPENCL_VINA:-$HERE/../../Vina-GPU-2.1/AutoDock-Vina-GPU-2.1/AutoDock-Vina-GPU-2-1}
S=42
CSV=$W/scope.csv
[ -s "$CSV" ] || echo "cluster,member_stem,arm,engine,seed,whole_molecule_rmsd,affinity,status" > "$CSV"

ENG=$1; T=$2; D=$B/$T
CORE=$D/cores/cluster_0_rigidcore.mol2
read -r _ CX CY CZ SZ < <(awk -v t="$T" '$1==t{print}' "$HERE/definitions/tight_boxes.txt")
M1=$(head -1 "$D/c0_members.txt"); DOCKSET=$(tail -n +2 "$D/c0_members.txt")

# ---- mandatory C-4 box containment gate: abort before docking if clearance fails ----
CHECK_LIGS=()
while read -r m; do CHECK_LIGS+=("$D/ligs/$m.pdbqt"); done < "$D/c0_members.txt"
bash "$HERE/check_box.sh" "$SZ" "${CHECK_LIGS[@]}" || exit 1

# ---- arm C inputs: aligned analogs (as VS11/VS12) + tether refs ---------------
RD=$D/p1_ref; LD=$D/p1_ligC
if [ ! -d "$RD" ]; then
  AN=$W/an_$T.mol2; : > "$AN"
  for m in $DOCKSET; do /bin/cat "$D/mol2/$m.mol2" >> "$AN"; done
  mkdir -p "$RD" "$LD"
  $V --prepare_tether --prepare_batch --ref "$D/mol2/$M1.mol2" --analogs "$AN" \
     --scaffold_mol2 "$CORE" --out_dir "$RD" > "$RD/prep.log" 2>&1
  for m in $DOCKSET; do
    [ -s "$RD/$m.mol2" ] || continue
    $E/obabel "$RD/$m.mol2" -O "$LD/$m.sdf" >/dev/null 2>&1
    $E/python $E/mk_prepare_ligand.py -i "$LD/$m.sdf" -o "$LD/$m.pdbqt" >/dev/null 2>&1
    rm -f "$LD/$m.sdf"; [ -s "$LD/$m.pdbqt" ] || rm -f "$LD/$m.pdbqt"
  done
fi

TMP=$D/p1_tmp_$ENG; mkdir -p "$TMP"
run_one() {                       # $1=arm $2=member $3=ligand pdbqt $4=ref|""
  local ARM=$1 m=$2 LIG=$3 REF=$4
  local have=$(awk -F, -v c="$T" -v a="$m" -v r="$ARM" -v e="$ENG" 'NR>1&&$1==c&&$2==a&&$3==r&&$4==e' "$CSV" | wc -l)
  [ "$have" -gt 0 ] && return
  local OUT=$TMP/${m}_${ARM}.pdbqt LOG=$TMP/${m}_${ARM}.log; rm -f "$OUT"
  local TE=(); [ -n "$REF" ] && TE=(--tether_reference "$REF" --tether_k 5 --tether_tol 0.5)
  local BOXA=(--center_x "$CX" --center_y "$CY" --center_z "$CZ" --size_x "$SZ" --size_y "$SZ" --size_z "$SZ")
  if [ "$ENG" = cuda ]; then
    "$G" --receptor "$D/receptor.pdbqt" --ligand "$LIG" \
         --out "$OUT" "${BOXA[@]}" "${TE[@]}" --seed "$S" --thread 8000 --rilc_bfgs 0 > "$LOG" 2>&1
  elif [ "$ENG" = cpu ]; then
    "$V" --receptor "$D/receptor.pdbqt" --ligand "$LIG" --out "$OUT" "${BOXA[@]}" "${TE[@]}" \
         --seed "$S" --cpu 8 > "$LOG" 2>&1
  else
    ( cd "$(dirname $O_CL)" && "$O_CL" --receptor "$D/receptor.pdbqt" --ligand "$LIG" --out "$OUT" \
         "${BOXA[@]}" "${TE[@]}" --seed "$S" --thread 8000 ) > "$LOG" 2>&1
  fi
  if [ ! -s "$OUT" ]; then
    local st=failed; grep -qi "within .* A (nearest\|ambiguous" "$LOG" && st=unresolved
    echo "$T,$m,$ARM,$ENG,$S,NA,NA,$st" >> "$CSV"; return
  fi
  local aff=$(awk '/^REMARK VINA RESULT/{print $4; exit}' "$OUT")
  $E/obabel "$OUT" -O "$TMP/${m}_${ARM}_top.mol2" -f 1 -l 1 >/dev/null 2>&1
  local r=$($E/obrms -f "$D/sdf/${m}.sdf" "$TMP/${m}_${ARM}_top.mol2" 2>/dev/null | awk '{print $NF; exit}')
  [ -n "$r" ] || r=NA
  echo "$T,$m,$ARM,$ENG,$S,$r,$aff,ok" >> "$CSV"
}

while read -r m; do run_one A "$m" "$D/ligs/$m.pdbqt" ""; done < "$D/c0_members.txt"
for m in $DOCKSET; do
  [ -s "$LD/$m.pdbqt" ] && [ -s "$RD/${m}_ref.txt" ] || { echo "$T,$m,C,$ENG,$S,NA,NA,no_input" >> "$CSV"; continue; }
  run_one C "$m" "$LD/$m.pdbqt" "$RD/${m}_ref.txt"
done
echo "$T $ENG done"
