#!/bin/bash
# W2-A6(b) -- box-side ladder on one tethered ligand, all three engines, 5 seeds.
#
# Why this exists as a script with a CSV: the published ladder (§5.5) had NO
# machine-readable backing file at all (audit finding R-4) -- it was a table typed
# from logs. This writes `box_size` as a column so the claim can be re-derived.
#
# The box CENTRE is held fixed at the union-box centre and only the SIDE grows, so
# the only variable is box volume. That is the point: §5.5 hypothesised a
# "box-coupled sampling deficiency" after CUDA returned 3.59 A at the smallest box
# and good poses at larger ones, with identical search_depth and bfgs_steps.
#
# usage: box_ladder.sh <target> <template> <analog> [<engine> ...]
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
SP=${SP:-/tmp/claude-1000/-home-melih-AutoDock-Vina/dda0c0cf-efed-4622-9adb-8fa1e9e83746/scratchpad}
R=${R:-$SP/b3/tierB}; W=${W:-$SP/b3}
E=${CHEM_BIN:-$HOME/vs6env/bin}
V=${VINA:-$HERE/../build/linux/release/vina}
# Optional GPU serialisation lock. It is not part of this repository: set GPULOCK to a
# wrapper of your own if you need to serialise concurrent GPU runs, or leave it unset
# and the engine is called directly.
GL=${GPULOCK:-}
[ -n "$GL" ] && [ -x "$GL" ] || GL=""
G=${GPU_VINA:-$HERE/../../Vina-CUDA/Vina-CUDA_v1.1/Vina-GPU-2-1-CUDA}
O_CL=${OPENCL_VINA:-$HERE/../../Vina-GPU-2.1/AutoDock-Vina-GPU-2.1/AutoDock-Vina-GPU-2-1}
K=${K:-10}; TOL=${TOL:-0.5}
SIDES=${SIDES:-"16.535 17.872 21.000 26.000 32.872"}
SEEDS=${SEEDS:-"42 7 1234 99 2718"}
CSV=${CSV:-$W/box_ladder.csv}

T=$1; TMPL=$2; B=$3; shift 3
ENGINES=${*:-"cpu cuda opencl"}
D=$R/$T; TMP=$D/_ladder; mkdir -p "$TMP"
read -r _ CX CY CZ _ < <(awk -v t="$T" '$1==t{print}' "$W/union_boxes.txt")
[ -n "${CZ:-}" ] || { echo "$T: not present in union_boxes.txt"; exit 1; }
REF=$D/${TMPL}_ref.txt; LIG=$D/${B}_dock.pdbqt
[ -s "$REF" ] || { echo "$T: $REF yok"; exit 1; }
[ -s "$LIG" ] || { echo "$T: $LIG yok"; exit 1; }

[ -s "$CSV" ] || echo "target,analog,arm,engine,seed,box_size,rmsd_to_own_ref,affinity,status" > "$CSV"

for ENG in $ENGINES; do
 for SZ in $SIDES; do
  for S in $SEEDS; do
   for ARM in untet teth; do
    have=$(awk -F, -v t="$T" -v a="$B" -v r="$ARM" -v e="$ENG" -v s="$S" -v z="$SZ" \
           'NR>1&&$1==t&&$2==a&&$3==r&&$4==e&&$5==s&&$6==z' "$CSV" | wc -l)
    [ "$have" -gt 0 ] && continue
    OUT=$TMP/${B}_${ARM}_${ENG}_${SZ}_${S}.pdbqt; LOG=${OUT%.pdbqt}.log; rm -f "$OUT"
    TE=(); [ "$ARM" = teth ] && TE=(--tether_reference "$REF" --tether_k "$K" --tether_tol "$TOL")
    BOXA=(--center_x "$CX" --center_y "$CY" --center_z "$CZ" --size_x "$SZ" --size_y "$SZ" --size_z "$SZ")
    case "$ENG" in
      cuda)   $GL "$G" --receptor "$D/receptor.pdbqt" --ligand "$LIG" --out "$OUT" "${BOXA[@]}" \
                   "${TE[@]}" --seed "$S" --thread 8000 --rilc_bfgs 0 > "$LOG" 2>&1 ;;
      cpu)    "$V" --receptor "$D/receptor.pdbqt" --ligand "$LIG" --out "$OUT" "${BOXA[@]}" \
                   "${TE[@]}" --seed "$S" --cpu "${NCPU:-6}" --exhaustiveness "${EXH:-16}" > "$LOG" 2>&1 ;;
      opencl) ( cd "$(dirname "$O_CL")" && $GL "$O_CL" --receptor "$D/receptor.pdbqt" --ligand "$LIG" \
                   --out "$OUT" "${BOXA[@]}" "${TE[@]}" --seed "$S" --thread 8000 ) > "$LOG" 2>&1 ;;
      *) echo "unknown engine: $ENG"; exit 2 ;;
    esac
    if [ ! -s "$OUT" ]; then
      st=failed; grep -qi "within .* A (nearest\|ambiguous" "$LOG" && st=unresolved
      if [ "$ENG" != cpu ] && grep -q 'completely within the search space' "$LOG" \
         && awk '/total runtime = /{t=$NF} END{exit !(t!="" && t+0 < 2.0)}' "$LOG"; then
        st=gpu_starved
      fi
      echo "$T,$B,$ARM,$ENG,$S,$SZ,NA,NA,$st" >> "$CSV"; continue
    fi
    aff=$(awk '/^REMARK VINA RESULT/{print $4; exit}' "$OUT")
    $E/obabel "$D/${B}.sdf" -O "$TMP/refh.mol2" -d >/dev/null 2>&1
    $E/obabel "$OUT" -O "$TMP/p.mol2" -d -f 1 -l 1 >/dev/null 2>&1
    r=$($E/obrms "$TMP/refh.mol2" "$TMP/p.mol2" 2>/dev/null | awk '{print $NF; exit}')
    [ -n "$r" ] || r=NA
    echo "$T,$B,$ARM,$ENG,$S,$SZ,$r,$aff,ok" >> "$CSV"
   done
  done
  echo "$T $B $ENG side=$SZ done"
 done
done
