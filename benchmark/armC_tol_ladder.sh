#!/bin/bash
# Arm C's three refusals: a `--tether_resolve_tol` ladder, CPU, 5 seeds.
#
# Why CPU: the GPU may be committed to another job, and arm C's decision is the same
# on all three engines (0 divergence over 63 ligands). The resolution decision is taken
# before the search and is deterministic, so the engine does not change the outcome.
# generated (same coordinate, same 0.314 A).
#
# Why this ladder: all three refusals miss the 0.3 A default by a hair (0.314/0.333/
# 0.446), and a margin analysis showed that for cdk8/lig_21 five of eleven reference
# and that the margin for two atoms is 0.188/0.065 A. The predictions were recorded
# BEFORE the measurement, in the project's pre-registration file.
#
# Controls are MANDATORY: the cluster siblings run at every tolerance too, because
# "we rescued three refusals" only holds if the rescue is shown not to break anything
# means something.
#
# usage: armC_tol_ladder.sh <cluster> <tol> <seeds...>
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
# Staged benchmark inputs and the result CSVs live outside this repository, in the
# author's working tree. Point TETHER_FORUM at a directory with the same layout, or
# set STAGE and CSV individually.
F=${TETHER_FORUM:-}
[ -n "$F" ] || { echo "set TETHER_FORUM (staged inputs are not part of this repo), or set STAGE and CSV" >&2; exit 2; }
S=${STAGE:-$F/data/wave4/stage}
V=${VINA:-$HERE/../build/linux/release/vina}
E=${CHEM_BIN:-$HOME/vs6env/bin}
CSV=${CSV:-$F/data/wave5/armC_tol_ladder.csv}
BOXFILE=${BOXFILE:-$HERE/definitions/tight_boxes.txt}
TMP=${TMPDIR_LADDER:-$F/data/wave5/_work}
mkdir -p "$(dirname "$CSV")" "$TMP"
[ -s "$CSV" ] || echo "cluster,member,seed,resolve_tol,status,rmsd,contact_recovery,polar_recovery,affinity,n_tethered,worst_d1,min_margin" > "$CSV"

T=$1; TOL=$2; shift 2; SEEDS="$@"
read -r _ CX CY CZ SZ < <(awk -v t="$T" '$1==t{print}' "$BOXFILE")
[ -n "${SZ:-}" ] || { echo "$T: no box for this target"; exit 1; }

for SD in $SEEDS; do
  RD=$S/$T/ref_C_$SD; LD=$S/$T/lig_C_$SD
  [ -d "$RD" ] || { echo "$T seed=$SD: ref dizini yok ($RD)"; continue; }
  for r in "$RD"/*_ref.txt; do
    m=$(basename "$r" _ref.txt); LG=$LD/$m.pdbqt
    [ -s "$LG" ] || continue
    have=$(awk -F, -v c="$T" -v a="$m" -v s="$SD" -v tl="$TOL" \
           'NR>1&&$1==c&&$2==a&&$3==s&&$4==tl' "$CSV" | wc -l)
    [ "$have" -gt 0 ] && continue
    # pure geometry: identical whatever the tolerance, since the input does not change
    MG=$(python3 -I "$F/bin/resolve_margin.py" "$r" "$LG" x 2>/dev/null | tail -1)
    WD=$(printf '%s' "$MG" | grep -oE 'WORST-D1 [0-9.]+' | awk '{print $2}')
    MM=$(printf '%s' "$MG" | grep -oE '(MIN-MARGIN|MIN-PAY) [0-9.]+' | awk '{print $2}')
    OUT=$TMP/${T}_${m}_${SD}_${TOL}.pdbqt; LOG=$TMP/${T}_${m}_${SD}_${TOL}.log; rm -f "$OUT"
    "$V" --receptor "$S/$T/receptor.pdbqt" --ligand "$LG" \
         --tether_reference "$r" --tether_k 5 --tether_tol 0.5 --tether_resolve_tol "$TOL" \
         --center_x "$CX" --center_y "$CY" --center_z "$CZ" \
         --size_x "$SZ" --size_y "$SZ" --size_z "$SZ" \
         --seed "$SD" --exhaustiveness 8 --cpu 4 --out "$OUT" > "$LOG" 2>&1
    NT=$(grep -c '^Tether added:' "$LOG")
    if [ ! -s "$OUT" ]; then
      # SEPARATE THE REFUSAL CLASSES: "within ... A (nearest" means it did not resolve;
      # "ambiguous" means the ambiguity guard fired. They are two different findings.
      st=failed
      grep -qE 'has no movable ligand atom within' "$LOG" && st=unresolved
      grep -qiE 'ambiguous|ambiguity' "$LOG" && st=ambiguous
      echo "$T,$m,$SD,$TOL,$st,NA,NA,NA,NA,$NT,${WD:-NA},${MM:-NA}" >> "$CSV"
      continue
    fi
    aff=$(awk '/^REMARK VINA RESULT/{print $4; exit}' "$OUT")
    $E/obabel "$OUT" -O "$TMP/top_${T}_${m}_${SD}_${TOL}.mol2" -f 1 -l 1 >/dev/null 2>&1
    rm=$($E/obrms -f "$S/$T/sdf/${m}.sdf" "$TMP/top_${T}_${m}_${SD}_${TOL}.mol2" 2>/dev/null | awk '{print $NF; exit}')
    [ -n "$rm" ] || rm=NA
    FP=$(python3 -I "$F/bin/contact_fp.py" --csv <(echo "x $S/$T/receptor.pdbqt $S/$T/sdf/${m}.sdf $TMP/top_${T}_${m}_${SD}_${TOL}.mol2") 2>/dev/null | tail -1)
    cr=$(printf '%s' "$FP" | cut -d, -f2); pr=$(printf '%s' "$FP" | cut -d, -f3)
    echo "$T,$m,$SD,$TOL,ok,$rm,${cr:-NA},${pr:-NA},$aff,$NT,${WD:-NA},${MM:-NA}" >> "$CSV"
  done
  echo "$T tol=$TOL seed=$SD done"
done
