#!/bin/bash
# ============================================================================
# verify_regen.sh -- prove that this checkout + the durable PLB data regenerate
# the frozen benchmark definitions. This is the kit's own self-test; run it after
# any change to stage_plb.sh, to the clusterer, or to the PLB source data.
#
#   usage: verify_regen.sh [<workdir>] [--plb <dir>]
#
# Compares, per target: box.txt (exact), c0_members.txt (exact), clusters.txt
# (ignoring line 1, which is a provenance header recording the absolute path of
# the input db.mol2 and is therefore machine-specific by construction).
# ============================================================================
set +u
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=${1:-$(mktemp -d)}
shift 2>/dev/null
PLBARG=""
[ "$1" = "--plb" ] && { PLBARG="--plb $2"; }

TARGETS="cdk8 eg5 mcl1 p38 pde2 pfkfb3 shp2 syk tnks2"
mkdir -p "$WORK" || { echo "cannot create workdir $WORK"; exit 1; }
echo "regenerating into $WORK ..."
bash "$HERE/stage_plb.sh" "$WORK" --prep meeko $PLBARG $TARGETS > "$WORK/stage.log" 2>&1

fail=0
printf "%-8s %-8s %-10s %-10s %-10s %-10s\n" target box tight middle members clusters
for T in $TARGETS; do
  D=$WORK/$T; DEF=$HERE/definitions
  bx=$(awk -v t=$T '$1==t{print $2,$3,$4,$5}' "$DEF/boxes.txt")
  [ "$bx" = "$(cat "$D/box.txt" 2>/dev/null)" ] && b=OK || { b=MISMATCH; fail=1; }
  tbx=$(awk -v t=$T '$1==t{print $2,$3,$4,$5}' "$DEF/tight_boxes.txt")
  [ "$tbx" = "$(cat "$D/tight_box.txt" 2>/dev/null)" ] && tb=OK || { tb=MISMATCH; fail=1; }
  mbx=$(awk -v t=$T '$1==t{print $2,$3,$4,$5}' "$DEF/middle_boxes.txt")
  [ "$mbx" = "$(cat "$D/middle_box.txt" 2>/dev/null)" ] && mb=OK || { mb=MISMATCH; fail=1; }
  cmp -s "$DEF/${T}_c0_members.txt" "$D/c0_members.txt" && m=OK || { m=MISMATCH; fail=1; }
  # skip line 1 (provenance path) on both sides
  if diff -q <(tail -n +2 "$DEF/${T}_clusters.txt") <(tail -n +2 "$D/clusters.txt") >/dev/null 2>&1
  then c=OK; else c=MISMATCH; fail=1; fi
  printf "%-8s %-8s %-10s %-10s %-10s %-10s\n" "$T" "$b" "$tb" "$mb" "$m" "$c"
done

echo
if [ $fail -eq 0 ]; then
  echo "VERIFY: PASS -- clean checkout + PLB data reproduces the frozen definitions exactly"
else
  echo "VERIFY: FAIL -- check plb_checksums.txt first (a changed input is the cheapest explanation)"
fi
exit $fail
