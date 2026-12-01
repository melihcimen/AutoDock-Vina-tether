#!/bin/bash
# VS13 -- pose-dispersion ratio at the CANONICAL TIGHT box.
# Exactly VS7 Phase E's design so the ONLY variable is the box:
#   3 pilot clusters, members 2..8, blind vs crystal-template tether, --seed 1..5,
#   metric = per-ligand MEAN PAIRWISE IN-PLACE core RMSD over the 10 seed pairs.
# Idempotent per (cluster, arm, seed): a cell whose core-coord files exist is skipped.
# usage: disp.sh <cluster>
set +u
HERE=$(cd "$(dirname "$0")" && pwd)
SP=${SP:-/tmp/claude-1000/-home-melih-AutoDock-Vina/dda0c0cf-efed-4622-9adb-8fa1e9e83746/scratchpad}
B=${B:-$SP/bench}; W=${W:-$SP/vs13}
E=${CHEM_BIN:-$HOME/vs6env/bin}
V=${VINA:-$HERE/../build/linux/release/vina}
G=${GPU_VINA:-$HERE/../../Vina-CUDA/Vina-CUDA_v1.1/Vina-GPU-2-1-CUDA}
# GPU lock: a measurement that ran while the card was busy with another job reported
# produced a RESOURCE STARVATION that looked like "the box is too big" and had to be
# discarded. Harness runs and hand-run tests take the SAME flock.
# Optional GPU serialisation lock. It is not part of this repository: set GPULOCK to a
# wrapper of your own if you need to serialise concurrent GPU runs, or leave it unset
# and the engine is called directly.
GL=${GPULOCK:-}
[ -n "$GL" ] && [ -x "$GL" ] || GL=""
SEEDS="1 2 3 4 5"
T=$1; D=$B/$T
CORE=$D/cores/cluster_0_rigidcore.mol2
BOXFILE=${BOXFILE:-$SP/vs11/tight_boxes.txt}
[ -f "$BOXFILE" ] || BOXFILE="$HERE/definitions/tight_boxes.txt"
read -r _ CX CY CZ SZ < <(awk -v t="$T" '$1==t{print}' "$BOXFILE")
M1=$(head -1 "$D/c0_members.txt"); DOCKSET=$(tail -n +2 "$D/c0_members.txt")

# ---- mandatory C-4 box containment gate: abort before docking if clearance fails ----
CHECK_LIGS=()
for m in $DOCKSET; do CHECK_LIGS+=("$D/ligs/$m.pdbqt"); done
# would have been `|| exit 1`, making the refused (cluster, seed) cell INVISIBLE in the
# output. That is exactly how 28 rows of arm D cdk8 were lost (criterion 7). A refusal
# is written and the cluster is skipped; the analysis tools drop it from the denominator.
mkdir -p "$W/cores/$T"
if ! bash "$HERE/check_box.sh" "$SZ" "${CHECK_LIGS[@]}" > "$W/cores/$T/boxgate.log" 2>&1; then
  echo "BOX_GATE_REFUSED $T size=$SZ" > "$W/cores/$T/BOX_GATE_REFUSED"
  echo "$T BOX GATE REFUSED -- row recorded ($W/cores/$T/BOX_GATE_REFUSED), cluster skipped"
  grep -E 'FAIL|BOX CHECK' "$W/cores/$T/boxgate.log" | tail -2
  exit 0
fi
rm -f "$W/cores/$T/BOX_GATE_REFUSED"

for ARM in blind C; do
  # ---- ligand dir + (for C) tether references, built once per arm ----------
  LD=$D/disp_lig_$ARM; RD=$D/disp_ref_$ARM
  if [ ! -d "$LD" ]; then
    mkdir -p "$LD"
    if [ "$ARM" = blind ]; then
      for m in $DOCKSET; do cp "$D/ligs/$m.pdbqt" "$LD/"; done
    else
      AN=$W/an_$T.mol2; : > "$AN"
      for m in $DOCKSET; do /bin/cat "$D/mol2/$m.mol2" >> "$AN"; done
      rm -rf "$RD"; mkdir -p "$RD"
      $V --prepare_tether --prepare_batch --ref "$D/mol2/$M1.mol2" --analogs "$AN" \
         --scaffold_mol2 "$CORE" --out_dir "$RD" > "$RD/prep.log" 2>&1
      # dock the ALIGNED analog (tether resolves by coordinate); Meeko via SDF
      for m in $DOCKSET; do
        [ -s "$RD/$m.mol2" ] || continue
        $E/obabel "$RD/$m.mol2" -O "$LD/$m.sdf" >/dev/null 2>&1
        $E/python $E/mk_prepare_ligand.py -i "$LD/$m.sdf" -o "$LD/$m.pdbqt" >/dev/null 2>&1
        rm -f "$LD/$m.sdf"; [ -s "$LD/$m.pdbqt" ] || rm -f "$LD/$m.pdbqt"
      done
    fi
  fi

  for S in $SEEDS; do
    CD=$W/cores/$T/$ARM/$S
    if [ -d "$CD" ] && [ "$(ls "$CD" 2>/dev/null | wc -l)" -gt 0 ]; then
      echo "$T $ARM seed=$S already done -- skip"; continue
    fi
    O=$D/disp_out_${ARM}_$S; rm -rf "$O"; mkdir -p "$O"
    if [ "$ARM" = blind ]; then
      $GL $G --receptor "$D/receptor.pdbqt" --ligand_directory "$LD" --output_directory "$O" \
         --center_x "$CX" --center_y "$CY" --center_z "$CZ" \
         --size_x "$SZ" --size_y "$SZ" --size_z "$SZ" \
         --thread 8000 --rilc_bfgs 0 --seed "$S" > "$O/dock.log" 2>&1
    else
      $GL $G --receptor "$D/receptor.pdbqt" --ligand_directory "$LD" --output_directory "$O" \
         --ref_dir "$RD" --center_x "$CX" --center_y "$CY" --center_z "$CZ" \
         --size_x "$SZ" --size_y "$SZ" --size_z "$SZ" \
         --thread 8000 --rilc_bfgs 0 --seed "$S" > "$O/dock.log" 2>&1
    fi
    mkdir -p "$CD"
    for m in $DOCKSET; do
      P=$O/${m}_out.pdbqt; [ -s "$P" ] || continue
      $E/obabel "$P" -O "$O/${m}_top.mol2" -f 1 -l 1 >/dev/null 2>&1
      rm -rf "$O/pref/$m"; mkdir -p "$O/pref/$m"
      $V --prepare_tether --prepare_batch --ref "$O/${m}_top.mol2" --analogs "$O/${m}_top.mol2" \
         --scaffold_mol2 "$CORE" --out_dir "$O/pref/$m" >/dev/null 2>&1
      PR=$(ls "$O/pref/$m"/*_ref.txt 2>/dev/null | head -1)
      [ -n "$PR" ] && [ -s "$PR" ] && awk 'NF>=3&&$1!~/^#/{print $1,$2,$3}' "$PR" > "$CD/$m"
    done
    echo "$T $ARM seed=$S done ($(ls "$CD" | wc -l) cores)"
  done
done
