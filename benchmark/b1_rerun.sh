#!/bin/bash
# B3 -- re-measure B1's TIER B analog-transfer arms at a DEFENSIBLE box.
# Same construction as the canonical PLB tight box: same centre, side = extent + 5 A
# (B1 used extent + 20). Same metric as B1 (obrms of docked analog to its OWN
# reference sdf, success @ 2.0 A), same seed 12345, canonical CUDA engine.
# Idempotent per (target, analog, arm, box).
set +u
HERE=$(cd "$(dirname "$0")" && pwd)
SP=${SP:-/tmp/claude-1000/-home-melih-AutoDock-Vina/dda0c0cf-efed-4622-9adb-8fa1e9e83746/scratchpad}
R=${R:-$SP/b3/tierB}; W=${W:-$SP/b3}
E=${CHEM_BIN:-$HOME/vs6env/bin}
V=${VINA:-$HERE/../build/linux/release/vina}
G=${GPU_VINA:-$HERE/../../Vina-CUDA/Vina-CUDA_v1.1/Vina-GPU-2-1-CUDA}
SEED=12345; K=10; TOL=0.5
CSV=$W/b3_results.csv
[ -s "$CSV" ] || echo "target,analog,arm,box,size,rmsd_to_own_ref,affinity,status" > "$CSV"

T=$1; TMPL=$2; BOXLBL=$3
D=$R/$T; TMP=$D/_b3; mkdir -p "$TMP"
SM=$(/bin/cat "$D/mcs.smarts")
read -r CX CY CZ S20 < "$D/${T}_box.txt"

# ---- box: B1's own centre; side = (S20 - 20) + 5, i.e. same extent, 5 A pad ----
if [ "$BOXLBL" = "tight" ]; then SZ=$(awk -v s="$S20" 'BEGIN{printf "%.3f", s-15}'); else SZ=$S20; fi

# ---- template scaffold reference (independent of analog), generated once -------
REF=$D/${TMPL}_ref.txt
ANALOGS=$(ls "$D"/*.sdf | xargs -n1 basename | sed 's/\.sdf$//' | grep -v '_aligned$' | grep -v "^${TMPL}$")
if [ ! -s "$REF" ]; then
  first=$(echo "$ANALOGS" | head -1)
  $V --prepare_tether --ref "$D/${TMPL}.mol2" --analog "$D/${first}.mol2" \
     --scaffold_smarts "$SM" --out_ligand "$TMP/al.mol2" --out_ref "$REF" > "$TMP/prep.log" 2>&1
fi
[ -s "$REF" ] || { echo "$T: no template ref"; exit 1; }

n=0
while read -r b; do
  [ -n "$b" ] || continue
  n=$((n+1)); [ "$n" -le 8 ] || break          # B1 capped analogs at 8/target
  LIG=$D/${b}_dock.pdbqt
  [ -s "$LIG" ] || $E/python $E/mk_prepare_ligand.py -i "$D/${b}.sdf" -o "$LIG" >/dev/null 2>&1
  [ -s "$LIG" ] || { echo "$T,$b,NA,$BOXLBL,$SZ,NA,NA,meeko_fail" >> "$CSV"; continue; }
  # Criterion C-4 gate: the refusal is written as a row and the remaining analogs continue (criterion 7).
  if ! bash "$HERE/check_box.sh" "$SZ" "$LIG" > /dev/null 2>&1; then
    for ARM in untet teth; do
      echo "$T,$b,$ARM,$BOXLBL,$SZ,NA,NA,box_gate_refused" >> "$CSV"
    done
    echo "$T $b BOX GATE REFUSED -- row recorded, continuing"
    continue
  fi
  for ARM in untet teth; do
    have=$(awk -F, -v t="$T" -v a="$b" -v r="$ARM" -v x="$BOXLBL" 'NR>1&&$1==t&&$2==a&&$3==r&&$4==x' "$CSV" | wc -l)
    [ "$have" -gt 0 ] && continue
    OUT=$TMP/${b}_${ARM}_${BOXLBL}.pdbqt; rm -f "$OUT"
    if [ "$ARM" = teth ]; then
      $G --receptor "$D/receptor.pdbqt" --ligand "$LIG" --out "$OUT" \
         --center_x "$CX" --center_y "$CY" --center_z "$CZ" --size_x "$SZ" --size_y "$SZ" --size_z "$SZ" \
         --tether_reference "$REF" --tether_k "$K" --tether_tol "$TOL" \
         --seed "$SEED" --thread 8000 --rilc_bfgs 0 > "$TMP/${b}_${ARM}_${BOXLBL}.log" 2>&1
    else
      $G --receptor "$D/receptor.pdbqt" --ligand "$LIG" --out "$OUT" \
         --center_x "$CX" --center_y "$CY" --center_z "$CZ" --size_x "$SZ" --size_y "$SZ" --size_z "$SZ" \
         --seed "$SEED" --thread 8000 --rilc_bfgs 0 > "$TMP/${b}_${ARM}_${BOXLBL}.log" 2>&1
    fi
    if [ ! -s "$OUT" ]; then
      st=failed; grep -qi "within .* A (nearest" "$TMP/${b}_${ARM}_${BOXLBL}.log" && st=unresolved
      echo "$T,$b,$ARM,$BOXLBL,$SZ,NA,NA,$st" >> "$CSV"; continue
    fi
    aff=$(awk '/^REMARK VINA RESULT/{print $4; exit}' "$OUT")
    # B1's metric: strip H from both sides, in-place symmetry-corrected obrms
    $E/obabel "$D/${b}.sdf" -O "$TMP/refh_$b.mol2" -d >/dev/null 2>&1
    $E/obabel "$OUT" -O "$TMP/poseh_${b}_${ARM}_${BOXLBL}.mol2" -d -f 1 -l 1 >/dev/null 2>&1
    r=$($E/obrms "$TMP/refh_$b.mol2" "$TMP/poseh_${b}_${ARM}_${BOXLBL}.mol2" 2>/dev/null | awk '{print $NF; exit}')
    [ -n "$r" ] || r=NA
    echo "$T,$b,$ARM,$BOXLBL,$SZ,$r,$aff,ok" >> "$CSV"
  done
done < <(echo "$ANALOGS")
echo "$T box=$BOXLBL size=$SZ done"
