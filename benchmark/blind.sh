#!/bin/bash
# VS11 Phase 2 -- blind arm at one box, five seeds, one cluster per invocation.
# IDEMPOTENT: a (cluster,box,seed) whose rows are already in the CSV is skipped
# outright, and every run writes into a per-(box,seed) output dir so a partial
# run is simply redone. VS10's harness was not idempotent and two timeouts
# produced 88 duplicate rows; that cannot happen here.
#
# usage: blind.sh <box_label> <boxfile> <cluster>
set +u
HERE=$(cd "$(dirname "$0")" && pwd)
SP=${SP:-/tmp/claude-1000/-home-melih-AutoDock-Vina/dda0c0cf-efed-4622-9adb-8fa1e9e83746/scratchpad}
B=${B:-$SP/bench}
W=${W:-$SP/vs11}
E=${CHEM_BIN:-$HOME/vs6env/bin}
V=${VINA:-$HERE/../build/linux/release/vina}
G=${GPU_VINA:-$HERE/../../Vina-CUDA/Vina-CUDA_v1.1/Vina-GPU-2-1-CUDA}
CSV=$W/${1}_blind.csv
SEEDS=${SEEDS:-"42 7 1234 99 2718"}

LABEL=$1; BOXFILE=$2; T=$3
D=$B/$T
[ -d "$D" ] || { echo "$T: not staged"; exit 1; }

read -r _ CX CY CZ SZ < <(awk -v t="$T" '$1==t{print}' "$BOXFILE")
[ -n "$SZ" ] || { echo "$T: no box in $BOXFILE"; exit 1; }

CORE=$D/cores/cluster_0_rigidcore.mol2

# ---- one-time per cluster: K=8 ligand dir + crystal rigid-core references ----
mkdir -p "$D/k8" "$D/xref"
while read -r m; do
  [ -f "$D/k8/$m.pdbqt" ] || cp "$D/ligs/$m.pdbqt" "$D/k8/$m.pdbqt"
  if [ ! -s "$D/xref/${m}_ref.txt" ]; then
    $V --prepare_tether --prepare_batch --ref "$D/mol2/$m.mol2" --analogs "$D/mol2/$m.mol2" \
       --scaffold_mol2 "$CORE" --out_dir "$D/xref" >/dev/null 2>&1
  fi
done < "$D/c0_members.txt"

# ---- mandatory C-4 box containment gate: abort before docking if clearance fails ----
bash "$HERE/check_box.sh" "$SZ" "$D"/k8/*.pdbqt || exit 1

[ -s "$CSV" ] || echo "cluster,member_stem,box,depth,seed,whole_molecule_rmsd,rigid_core_rmsd,affinity,status" > "$CSV"

for S in $SEEDS; do
  # ---- idempotency gate: already have all 8 rows for this (cluster,box,seed)? --
  have=$(awk -F, -v c="$T" -v b="$LABEL" -v s="$S" 'NR>1 && $1==c && $3==b && $5==s' "$CSV" | wc -l)
  if [ "$have" -ge 8 ]; then echo "$T box=$LABEL seed=$S already complete ($have rows) -- skip"; continue; fi
  # partial -> drop whatever is there and redo the whole cell
  if [ "$have" -gt 0 ]; then
    awk -F, -v c="$T" -v b="$LABEL" -v s="$S" 'NR==1 || !($1==c && $3==b && $5==s)' "$CSV" > "$CSV.tmp" && mv "$CSV.tmp" "$CSV"
    echo "$T box=$LABEL seed=$S was PARTIAL ($have rows) -- dropped and redone"
  fi

  O=$D/out_${LABEL}_$S
  rm -rf "$O"; mkdir -p "$O"
  $G --receptor "$D/receptor.pdbqt" --ligand_directory "$D/k8" --output_directory "$O" \
     --center_x "$CX" --center_y "$CY" --center_z "$CZ" \
     --size_x "$SZ" --size_y "$SZ" --size_z "$SZ" \
     --thread 8000 --rilc_bfgs 0 --seed "$S" > "$O/dock.log" 2>&1

  while read -r m; do
    P=$O/${m}_out.pdbqt
    if [ ! -s "$P" ]; then
      echo "$T,$m,$LABEL,default,$S,NA,NA,NA,no_output" >> "$CSV"; continue
    fi
    aff=$(awk '/^REMARK VINA RESULT/{print $4; exit}' "$P")
    # model 1 only -> mol2
    $E/obabel "$P" -O "$O/${m}_top.mol2" -f 1 -l 1 >/dev/null 2>&1
    # PRIMARY: whole-molecule heavy-atom RMSD, in place, no -m
    wm=$($E/obrms -f "$D/sdf/${m}.sdf" "$O/${m}_top.mol2" 2>/dev/null | awk '{print $NF; exit}')
    [ -n "$wm" ] || wm=NA
    # SECONDARY: rigid-core RMSD in the absolute receptor frame
    # NOTE: --prepare_batch names its outputs after the mol2 MOLECULE NAME, which
    # obabel sets to the full input path for a pdbqt-derived pose. So give each
    # ligand its own out_dir and glob, rather than guessing the filename.
    rc=NA
    rm -rf "$O/pref/$m"; mkdir -p "$O/pref/$m"
    $V --prepare_tether --prepare_batch --ref "$O/${m}_top.mol2" --analogs "$O/${m}_top.mol2" \
       --scaffold_mol2 "$CORE" --out_dir "$O/pref/$m" >/dev/null 2>&1
    PR=$(ls "$O/pref/$m"/*_ref.txt 2>/dev/null | head -1)
    if [ -n "$PR" ] && [ -s "$PR" ] && [ -s "$D/xref/${m}_ref.txt" ]; then
      rc=$(paste <(awk 'NF>=3&&$1!~/^#/{print $1,$2,$3}' "$D/xref/${m}_ref.txt") \
                 <(awk 'NF>=3&&$1!~/^#/{print $1,$2,$3}' "$PR") | \
           awk '{dx=$1-$4;dy=$2-$5;dz=$3-$6;s+=dx*dx+dy*dy+dz*dz;n++}
                END{if(n)printf "%.3f",sqrt(s/n); else printf "NA"}')
    fi
    echo "$T,$m,$LABEL,default,$S,$wm,$rc,$aff,ok" >> "$CSV"
  done < "$D/c0_members.txt"
  echo "$T box=$LABEL seed=$S done"
done
