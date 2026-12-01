#!/bin/bash
# B4 -- B1/B2 re-measured at a box built from THE MOLECULES BEING DOCKED.
# Box = analogs' union bbox centre, side = analogs' union longest extent + 5 A
# (B1 used the TEMPLATE's bbox + 20; B3 used the TEMPLATE's bbox + 5 -- both wrong
# reference set). Containment check passed on all 4 targets before running.
# usage: b4.sh <target> <template> <engine cuda|cpu|opencl> <seeds...>
set +u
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
K=10; TOL=0.5
CSV=${CSV:-$W/b4_results.csv}   # consistent with the other scripts: the output path can be overridden
[ -s "$CSV" ] || echo "target,analog,arm,engine,seed,box,size,rmsd_to_own_ref,affinity,status" > "$CSV"

T=$1; TMPL=$2; ENG=$3; shift 3; SEEDS="$@"
D=$R/$T; TMP=$D/_b4; mkdir -p "$TMP"
read -r _ CX CY CZ SZ < <(awk -v t="$T" '$1==t{print}' "$W/union_boxes.txt")
REF=$D/${TMPL}_ref.txt
[ -s "$REF" ] || { echo "$T: no template ref"; exit 1; }
# ANALOG_LIST pins them explicitly. The default `ls | head -8` depends on DIRECTORY
# depends on it: a target can have 22 .sdf files but only 9 with a _dock.pdbqt, and
# ORDER, which head -8 picks blindly. Reading back from the CSV which 8 analogs were
# the list is pinned at measurement time so it never has to be guessed later.
if [ -n "${ANALOG_LIST:-}" ]; then
  ANALOGS=$(printf '%s\n' $ANALOG_LIST)
else
  ANALOGS=$(ls "$D"/*.sdf | xargs -n1 basename | sed 's/\.sdf$//' | grep -v '_aligned$' | grep -v "^${TMPL}$" | head -8)
fi

for S in $SEEDS; do
  while read -r b; do
    [ -n "$b" ] || continue
    LIG=$D/${b}_dock.pdbqt
    [ -s "$LIG" ] || continue
    # C-4 gate: if one ligand fails, dropping the WHOLE cell with `exit 1` would make it
    # makes it INVISIBLE in the CSV, which is exactly the error criterion 7 catches.
    # Write the gate refusal as a row and move on to the next ligand.
    if ! bash "$HERE/check_box.sh" "$SZ" "$LIG" > /dev/null 2>&1; then
      for ARM in untet teth; do
        have=$(awk -F, -v t="$T" -v a="$b" -v r="$ARM" -v e="$ENG" -v s="$S" \
               'NR>1&&$1==t&&$2==a&&$3==r&&$4==e&&$5==s' "$CSV" | wc -l)
        [ "$have" -gt 0 ] && continue
        echo "$T,$b,$ARM,$ENG,$S,union,$SZ,NA,NA,box_gate_refused" >> "$CSV"
      done
      echo "$T $b seed=$S BOX GATE REFUSED -- row recorded, continuing"
      continue
    fi
    for ARM in untet teth; do
      have=$(awk -F, -v t="$T" -v a="$b" -v r="$ARM" -v e="$ENG" -v s="$S" \
             'NR>1&&$1==t&&$2==a&&$3==r&&$4==e&&$5==s' "$CSV" | wc -l)
      [ "$have" -gt 0 ] && continue
      OUT=$TMP/${b}_${ARM}_${ENG}_${S}.pdbqt; LOG=$TMP/${b}_${ARM}_${ENG}_${S}.log; rm -f "$OUT"
      TE=(); [ "$ARM" = teth ] && TE=(--tether_reference "$REF" --tether_k "$K" --tether_tol "$TOL")
      BOXA=(--center_x "$CX" --center_y "$CY" --center_z "$CZ" --size_x "$SZ" --size_y "$SZ" --size_z "$SZ")
      case "$ENG" in
        cuda)   $GL "$G" --receptor "$D/receptor.pdbqt" --ligand "$LIG" --out "$OUT" "${BOXA[@]}" \
                     "${TE[@]}" --seed "$S" --thread 8000 --rilc_bfgs 0 > "$LOG" 2>&1 ;;
        cpu)    "$V" --receptor "$D/receptor.pdbqt" --ligand "$LIG" --out "$OUT" "${BOXA[@]}" \
                     "${TE[@]}" --seed "$S" --cpu 8 > "$LOG" 2>&1 ;;
        opencl) ( cd "$(dirname $O_CL)" && $GL "$O_CL" --receptor "$D/receptor.pdbqt" --ligand "$LIG" --out "$OUT" \
                     "${BOXA[@]}" "${TE[@]}" --seed "$S" --thread 8000 ) > "$LOG" 2>&1 ;;
      esac
      if [ ! -s "$OUT" ]; then
        st=failed; grep -qi "within .* A (nearest\|ambiguous" "$LOG" && st=unresolved
        # GPU starvation signature: the run exits in under a second and reports
        # a run that reports "no conformations completely within the search space" was
        # not measured: the card was busy with another job. Do not conflate it with `failed`.
        if [ "$ENG" != cpu ] && grep -q 'completely within the search space' "$LOG" \
           && awk '/total runtime = /{t=$NF} END{exit !(t!="" && t+0 < 2.0)}' "$LOG"; then
          st=gpu_starved
        fi
        echo "$T,$b,$ARM,$ENG,$S,union,$SZ,NA,NA,$st" >> "$CSV"; continue
      fi
      aff=$(awk '/^REMARK VINA RESULT/{print $4; exit}' "$OUT")
      $E/obabel "$D/${b}.sdf" -O "$TMP/refh_$b.mol2" -d >/dev/null 2>&1
      $E/obabel "$OUT" -O "$TMP/ph_${b}_${ARM}_${ENG}_${S}.mol2" -d -f 1 -l 1 >/dev/null 2>&1
      r=$($E/obrms "$TMP/refh_$b.mol2" "$TMP/ph_${b}_${ARM}_${ENG}_${S}.mol2" 2>/dev/null | awk '{print $NF; exit}')
      [ -n "$r" ] || r=NA
      echo "$T,$b,$ARM,$ENG,$S,union,$SZ,$r,$aff,ok" >> "$CSV"
    done
  done < <(echo "$ANALOGS")
  echo "$T $ENG seed=$S done"
done
