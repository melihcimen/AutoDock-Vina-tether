#!/bin/bash
# arm C'nin uc reddi: `--tether_resolve_tol` merdiveni, CPU, 5 seed.
#
# Niye CPU: GPU kart baska bir ise ayrilmis olabilir ve arm C'nin karari uc motorda
# AYNI (HEADLINE §9.3.1: 63 ligandda 0 ayrisma). Cozumleme karari arama oncesi,
# belirlenimci; motor secimi sonucu degistirmez. Ret mesaji CPU'da birebir
# generated (same coordinate, same 0.314 A).
#
# Niye bu merdiven: uc ret de varsayilan 0.3 A'yi kil payi kaciriyor (0.314/0.333/
# 0.446) ama `bin/resolve_margin.py` cdk8/lig_21'de 11 referans atomunun 5'inin
# asildigini ve iki atomun payinin 0.188/0.065 A oldugunu gosterdi. Tahminler
# forum/data/wave5/armC_tol_prediction.md'de OLCUMDEN ONCE kayitli.
#
# Controls are MANDATORY: the cluster siblings run at every tolerance too, because
# "we rescued three refusals" only holds if the rescue is shown not to break anything
# bir sey ifade eder.
#
# usage: armC_tol_ladder.sh <cluster> <tol> <seeds...>
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
F=$HOME/Desktop/tether/forum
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
[ -n "${SZ:-}" ] || { echo "$T: kutu yok"; exit 1; }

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
    WD=$(printf '%s' "$MG" | grep -oE 'EN-KOTU-D1 [0-9.]+' | awk '{print $2}')
    MM=$(printf '%s' "$MG" | grep -oE 'MIN-PAY [0-9.]+' | awk '{print $2}')
    OUT=$TMP/${T}_${m}_${SD}_${TOL}.pdbqt; LOG=$TMP/${T}_${m}_${SD}_${TOL}.log; rm -f "$OUT"
    "$V" --receptor "$S/$T/receptor.pdbqt" --ligand "$LG" \
         --tether_reference "$r" --tether_k 5 --tether_tol 0.5 --tether_resolve_tol "$TOL" \
         --center_x "$CX" --center_y "$CY" --center_z "$CZ" \
         --size_x "$SZ" --size_y "$SZ" --size_z "$SZ" \
         --seed "$SD" --exhaustiveness 8 --cpu 4 --out "$OUT" > "$LOG" 2>&1
    NT=$(grep -c '^Tether added:' "$LOG")
    if [ ! -s "$OUT" ]; then
      # RET SINIFINI AYIR: "within ... A (nearest" = cozulemedi;
      # "ambiguous" = belirsizlik korumasi devreye girdi. Ikisi ayri bulgudur.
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
  echo "$T tol=$TOL seed=$SD bitti"
done
