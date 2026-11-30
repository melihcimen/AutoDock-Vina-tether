#!/bin/bash
# B6 -- converge the blind arm. Blind docking at increasing --exhaustiveness on CPU
# (the project's ground-truth engine, where the budget knob is well understood).
# Idempotent per (cluster, arm, engine, exhaustiveness, seed).
# usage: conv.sh <cluster> <arm A|C> <engine cpu|cuda|opencl> <budget> <seeds...>
set +u
HERE=$(cd "$(dirname "$0")" && pwd)
SP=${SP:-/tmp/claude-1000/-home-melih-AutoDock-Vina/dda0c0cf-efed-4622-9adb-8fa1e9e83746/scratchpad}
B=${B:-$SP/bench}; W=${W:-$SP/p2}
E=${CHEM_BIN:-$HOME/vs6env/bin}
V=${VINA:-$HERE/../build/linux/release/vina}
G=${GPU_VINA:-$HERE/../../Vina-CUDA/Vina-CUDA_v1.1/Vina-GPU-2-1-CUDA}
O_CL=${OPENCL_VINA:-$HERE/../../Vina-GPU-2.1/AutoDock-Vina-GPU-2.1/AutoDock-Vina-GPU-2-1}
CSV=$W/conv.csv
[ -s "$CSV" ] || echo "cluster,member_stem,arm,engine,budget,seed,whole_molecule_rmsd,affinity,status" > "$CSV"

T=$1; ARM=$2; ENG=$3; BUD=$4; shift 4; SEEDS="$@"
D=$B/$T; CORE=$D/cores/cluster_0_rigidcore.mol2
BOXFILE=${BOXFILE:-$HERE/definitions/tight_boxes.txt}
read -r _ CX CY CZ SZ < <(awk -v t="$T" '$1==t{print}' "$BOXFILE")
M1=$(head -1 "$D/c0_members.txt"); DOCKSET=$(tail -n +2 "$D/c0_members.txt")

# arm C inputs (aligned analogs + refs), built once -- same construction as P1
RD=$D/p1_ref; LD=$D/p1_ligC
if [ "$ARM" = C ] && [ ! -d "$RD" ]; then
  AN=$W/an_$T.mol2; : > "$AN"; for m in $DOCKSET; do /bin/cat "$D/mol2/$m.mol2" >> "$AN"; done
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

TMP=$D/p2_${ARM}_${ENG}_$BUD; mkdir -p "$TMP"
if [ "$ARM" = A ]; then MEMBERS="$(cat "$D/c0_members.txt")"; else MEMBERS="$DOCKSET"; fi

# ---- mandatory C-4 box containment gate: abort before docking if clearance fails ----
CHECK_LIGS=()
for m in $MEMBERS; do CHECK_LIGS+=("$D/ligs/$m.pdbqt"); done
bash "$HERE/check_box.sh" "$SZ" "${CHECK_LIGS[@]}" || exit 1

for S in $SEEDS; do
  for m in $MEMBERS; do
    have=$(awk -F, -v c="$T" -v a="$m" -v r="$ARM" -v e="$ENG" -v b="$BUD" -v s="$S" \
           'NR>1&&$1==c&&$2==a&&$3==r&&$4==e&&$5==b&&$6==s' "$CSV" | wc -l)
    [ "$have" -gt 0 ] && continue
    if [ "$ARM" = A ]; then LIG=$D/ligs/$m.pdbqt; REF=""
    else LIG=$LD/$m.pdbqt; REF=$RD/${m}_ref.txt
         [ -s "$LIG" ] && [ -s "$REF" ] || { echo "$T,$m,$ARM,$ENG,$BUD,$S,NA,NA,no_input" >> "$CSV"; continue; }
    fi
    OUT=$TMP/${m}_$S.pdbqt; LOG=$TMP/${m}_$S.log; rm -f "$OUT"
    TE=(); [ -n "$REF" ] && TE=(--tether_reference "$REF" --tether_k 5 --tether_tol 0.5)
    BOXA=(--center_x "$CX" --center_y "$CY" --center_z "$CZ" --size_x "$SZ" --size_y "$SZ" --size_z "$SZ")
    case "$ENG" in
      cpu)    "$V" --receptor "$D/receptor.pdbqt" --ligand "$LIG" --out "$OUT" "${BOXA[@]}" "${TE[@]}" \
                   --seed "$S" --cpu 8 --exhaustiveness "$BUD" > "$LOG" 2>&1 ;;
      cuda)   "$G" --receptor "$D/receptor.pdbqt" --ligand "$LIG" --out "$OUT" "${BOXA[@]}" "${TE[@]}" \
                   --seed "$S" --thread 8000 --rilc_bfgs 0 --search_depth "$BUD" > "$LOG" 2>&1 ;;
      opencl) ( cd "$(dirname $O_CL)" && "$O_CL" --receptor "$D/receptor.pdbqt" --ligand "$LIG" --out "$OUT" \
                   "${BOXA[@]}" "${TE[@]}" --seed "$S" --thread 8000 --search_depth "$BUD" ) > "$LOG" 2>&1 ;;
    esac
    if [ ! -s "$OUT" ]; then
      st=failed; grep -qi "within .* A (nearest\|ambiguous" "$LOG" && st=unresolved
      echo "$T,$m,$ARM,$ENG,$BUD,$S,NA,NA,$st" >> "$CSV"; continue
    fi
    aff=$(awk '/^REMARK VINA RESULT/{print $4; exit}' "$OUT")
    $E/obabel "$OUT" -O "$TMP/${m}_${S}_top.mol2" -f 1 -l 1 >/dev/null 2>&1
    r=$($E/obrms -f "$D/sdf/${m}.sdf" "$TMP/${m}_${S}_top.mol2" 2>/dev/null | awk '{print $NF; exit}')
    [ -n "$r" ] || r=NA
    echo "$T,$m,$ARM,$ENG,$BUD,$S,$r,$aff,ok" >> "$CSV"
  done
done
echo "$T arm=$ARM $ENG exh=$BUD done"
