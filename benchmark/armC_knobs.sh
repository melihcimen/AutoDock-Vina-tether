#!/bin/bash
# Arm C with its two KNOBS: `--tether_resolve_tol` and `--scaffold_strict`.
# CPU engine, the SAME recipe as `armC_engine.sh cpu` (exhaustiveness 16,
# --cpu 6, tether_k 5, tether_tol 0.5), because the control measurement is already
# present in the published arm C CSV (315 cells, 300 ok + 15 refused).
# Using the same recipe makes the comparison exact.
#
# Why CPU: the machine was rebooted onto a new kernel (7.0.0-44) and the NVIDIA
# the NVIDIA driver is not installed for that kernel, so `nvidia-smi` cannot reach it,
# /dev/dxg and libcuda.so are absent, so the engine exits with `cudaErrorNoDevice`.
# driver was absent. Arm C's decision is IDENTICAL on all three engines anyway
# the resolution decision is deterministic and taken BEFORE the search, so the CPU
# is a valid environment for this measurement.
#
# Why a separate script: `armC_engine.sh` does not pass either knob, and changing
# it would suspend more than 40 recorded claims. This script writes to its OWN
# CSV and carries the knob values as COLUMNS, so the results stay separable from
# varsayilan kosuyla karisamaz.
#
# usage: RESOLVE_TOL=0.5 SCAFFOLD_STRICT=1 armC_knobs.sh <cluster>
set +u
HERE=$(cd "$(dirname "$0")" && pwd)
# Staged benchmark inputs and the result CSVs live outside this repository, in the
# author's working tree. Point TETHER_FORUM at a directory with the same layout, or
# set STAGE and CSV individually.
F=${TETHER_FORUM:-}
[ -n "$F" ] || { echo "set TETHER_FORUM (staged inputs are not part of this repo), or set STAGE and CSV" >&2; exit 2; }
SP=${SP:-$F/data/wave4}
B=${B:-$SP/stage}; W=${W:-$SP/vs14}
E=${CHEM_BIN:-$HOME/vs6env/bin}
V=${VINA:-$HERE/../build/linux/release/vina}
EXH=${EXH:-16}
TK=${TK:-5}; TTOL=${TTOL:-0.5}
NCPU=${NCPU:-6}
RESOLVE_TOL=${RESOLVE_TOL:-0.3}
SCAFFOLD_STRICT=${SCAFFOLD_STRICT:-0}
TAG="t${RESOLVE_TOL}_s${SCAFFOLD_STRICT}_k${TK}"
mkdir -p "$W"
CSV=${CSV:-$W/armC_knobs.csv}
SEEDS=${SEEDS:-"42 7 1234 99 2718"}
T=$1
D=$B/$T
CORE=$D/cores/cluster_0_rigidcore.mol2
BOXFILE=${BOXFILE:-$HERE/definitions/tight_boxes.txt}
read -r _ CX CY CZ SZ < <(awk -v t="$T" '$1==t{print}' "$BOXFILE")
[ -n "$SZ" ] || { echo "$T: no box for this target"; exit 1; }

M1=$(head -1 "$D/c0_members.txt")
DOCKSET=$(tail -n +2 "$D/c0_members.txt")
STRICT_FLAG=""
[ "$SCAFFOLD_STRICT" = "1" ] && STRICT_FLAG="--scaffold_strict"

# SCHEMA GUARD: the `tether_k` column was added later. Appending to an OLDER CSV
# writing to one CSV would append 12-column rows under an 11-column header, corrupting
# would corrupt it. The header is checked and a mismatch is refused.
HDR="cluster,member_stem,seed,whole_molecule_rmsd,affinity,resolved,status,resolve_tol,scaffold_strict,scaffold_rmsd,matched_atoms,tether_k"

# --- CSV WRITES ARE NOW LOCKED --------------------------------------------------
# The defect: the `flock` below guarded ONLY the prep step ($RD/.done).
# The header write, the `>> "$CSV"` appends and, most dangerous of all,
# The `awk ... > "$CSV.tmp" && mv "$CSV.tmp" "$CSV"` rewrite was UNLOCKED. Two
# instance runs against the same CSV in parallel, that `mv` discards the rows the
# instances racing on it delete each other's rows SILENTLY, which is exactly the
# Also `$CSV.tmp` was a FIXED path, so two instances shared one temporary file.
CSVLOCK="$CSV.lock"
: > "$CSVLOCK" 2>/dev/null || true

csv_append() {  # csv_append <row>
  ( flock 8; printf '%s\n' "$1" >> "$CSV" ) 8>"$CSVLOCK"
}

csv_drop_cell() {  # csv_drop_cell <cluster> <seed> <tol> <strict> <tk>
  # Used to drop a partial cell and measure it again. The temp file is PROCESS-SPECIFIC.
  local tmp="$CSV.tmp.$$"
  ( flock 8
    awk -F, -v c="$1" -v s="$2" -v tl="$3" -v st="$4" -v tk="$5" \
      'NR==1 || !($1==c && $3==s && $8==tl && $9==st && $12==tk)' "$CSV" > "$tmp" \
      && mv "$tmp" "$CSV" || rm -f "$tmp"
  ) 8>"$CSVLOCK"
}

# The header check and write are locked too, and re-checked INSIDE the lock:
# so two instances cannot both see "no file" and write two headers.
( flock 8
  if [ -s "$CSV" ]; then
    if [ "$(head -1 "$CSV")" != "$HDR" ]; then
      echo "REFUSED: $CSV carries the old schema (no tether_k column)." >&2
      echo "     Point CSV at a different file: CSV=<path> ... armC_knobs.sh" >&2
      exit 2
    fi
  else
    echo "$HDR" > "$CSV"
  fi
) 8>"$CSVLOCK" || exit 2

# --- references: built ONCE per knob setting, independent of the seed -----------
# SCAFFOLD_STRICT changes the alignment match, so it can affect EVERY ligand and not
# only lig_21. The alignment RMSD and the matched atom count are written to the CSV so
# so the cost can be measured; prediction T5 tests exactly this.
RD=$D/knob_ref_$TAG; LD=$D/knob_lig_$TAG
if [ ! -s "$RD/.done" ]; then
  mkdir -p "$D/.locks"
  (
    flock 9
    if [ ! -s "$RD/.done" ]; then
      rm -rf "$RD" "$LD"; mkdir -p "$RD" "$LD"
      AN=$W/an_${T}_$TAG.mol2; : > "$AN"
      for m in $DOCKSET; do /bin/cat "$D/mol2/$m.mol2" >> "$AN"; done
      $V --prepare_tether --prepare_batch --ref "$D/mol2/$M1.mol2" --analogs "$AN" \
         --scaffold_mol2 "$CORE" $STRICT_FLAG --out_dir "$RD" > "$RD/prep.log" 2>&1
      for m in $DOCKSET; do
        [ -s "$RD/$m.mol2" ] || continue
        $E/obabel "$RD/$m.mol2" -O "$LD/$m.sdf" >/dev/null 2>&1
        $E/python $E/mk_prepare_ligand.py -i "$LD/$m.sdf" -o "$LD/$m.pdbqt" >/dev/null 2>&1
        rm -f "$LD/$m.sdf"; [ -s "$LD/$m.pdbqt" ] || rm -f "$LD/$m.pdbqt"
      done
      touch "$RD/.done"
    fi
  ) 9>"$D/.locks/knob_$TAG.lock"
fi

# C-4 gate: a refusal must not make the WHOLE cell invisible (criterion 7).
if ! bash "$HERE/check_box.sh" "$SZ" "$LD"/*.pdbqt > "$D/boxgate_$TAG.log" 2>&1; then
  for S in $SEEDS; do
    have=$(awk -F, -v c="$T" -v s="$S" -v tl="$RESOLVE_TOL" -v st="$SCAFFOLD_STRICT" -v tk="$TK" \
           'NR>1 && $1==c && $3==s && $8==tl && $9==st && $12==tk' "$CSV" | wc -l)
    [ "$have" -gt 0 ] && continue
    for m in $DOCKSET; do
      csv_append "$T,$m,$S,NA,NA,NA,box_gate_refused,$RESOLVE_TOL,$SCAFFOLD_STRICT,NA,NA,$TK"
    done
  done
  echo "$T $TAG BOX GATE REFUSED -- row recorded"
  exit 0
fi

BOXA=(--center_x "$CX" --center_y "$CY" --center_z "$CZ" --size_x "$SZ" --size_y "$SZ" --size_z "$SZ")

for S in $SEEDS; do
  have=$(awk -F, -v c="$T" -v s="$S" -v tl="$RESOLVE_TOL" -v st="$SCAFFOLD_STRICT" -v tk="$TK" \
         'NR>1 && $1==c && $3==s && $8==tl && $9==st && $12==tk' "$CSV" | wc -l)
  if [ "$have" -ge 7 ]; then echo "$T $TAG seed=$S complete -- skip"; continue; fi
  if [ "$have" -gt 0 ]; then
    csv_drop_cell "$T" "$S" "$RESOLVE_TOL" "$SCAFFOLD_STRICT" "$TK"
    echo "$T $TAG seed=$S PARTIAL ($have) -- dropped, redoing"
  fi
  O=$D/knob_out_${TAG}_$S; rm -rf "$O"; mkdir -p "$O"

  for m in $DOCKSET; do
    # alignment residual and matched atom count, taken from prep.log
    PL=$(grep -oE "\[ok\] +$m +scaffold RMSD [0-9.]+ A( \(partial [0-9]+/[0-9]+\))?" "$RD/prep.log" | head -1)
    SR=$(printf '%s' "$PL" | grep -oE 'RMSD [0-9.]+' | awk '{print $2}'); [ -n "$SR" ] || SR=NA
    MA=$(printf '%s' "$PL" | grep -oE 'partial [0-9]+/[0-9]+' | awk '{print $2}'); [ -n "$MA" ] || MA=full
    RES=no; [ -s "$RD/${m}_ref.txt" ] && RES=yes
    LG=$LD/$m.pdbqt
    if [ ! -s "$LG" ] || [ ! -s "$RD/${m}_ref.txt" ]; then
      csv_append "$T,$m,$S,NA,NA,$RES,unaligned_scaffold,$RESOLVE_TOL,$SCAFFOLD_STRICT,$SR,$MA,$TK"
      continue
    fi
    LOG=$O/${m}.log
    "$V" --receptor "$D/receptor.pdbqt" --ligand "$LG" --out "$O/${m}_out.pdbqt" \
         "${BOXA[@]}" --tether_reference "$RD/${m}_ref.txt" \
         --tether_k "$TK" --tether_tol "$TTOL" --tether_resolve_tol "$RESOLVE_TOL" \
         --exhaustiveness "$EXH" --seed "$S" --cpu "$NCPU" > "$LOG" 2>&1
    P=$O/${m}_out.pdbqt
    if [ ! -s "$P" ]; then
      # ERROR and FAIL must be SEPARATED (criterion C-1). An earlier version wrote a
      # CUDA driver error as `skipped_unresolved`, that is, it recorded an infrastructure
      # as if it were a measurement. An anchor refusal is recognised ONLY by its own
      # every other error is an `engine_error`, which the analysis tools drop.
      st=engine_error
      if grep -qE 'has no movable ligand atom within' "$LOG"; then st=skipped_unresolved
      elif grep -qiE 'is ambiguous' "$LOG"; then st=skipped_ambiguous
      elif grep -qE 'CUDA|cudaError|OpenCL|clCreate' "$LOG"; then st=engine_error
      elif grep -qE 'Could not find any conformations completely within the search space' "$LOG"; then st=no_conformation
      fi
      csv_append "$T,$m,$S,NA,NA,$RES,$st,$RESOLVE_TOL,$SCAFFOLD_STRICT,$SR,$MA,$TK"
      continue
    fi
    aff=$(awk '/^REMARK VINA RESULT/{print $4; exit}' "$P")
    $E/obabel "$P" -O "$O/${m}_top.mol2" -f 1 -l 1 >/dev/null 2>&1
    wm=$($E/obrms -f "$D/sdf/${m}.sdf" "$O/${m}_top.mol2" 2>/dev/null | awk '{print $NF; exit}')
    [ -n "$wm" ] || wm=NA
    # --- obrms 'inf'/'nan' IS NOT A MEASUREMENT -----------------------------------
    # The defect: when `obrms` cannot match the molecular graph it prints "inf" and
    # still EXITS 0. ptp1b/lig_23476 is a macrocycle; Meeko writes two virtual
    # ring-closure atoms (G0), obabel turns them into Du, and obrms cannot match the
    # graph. This line used to write `status=ok` with `rmsd=inf`, and every analysis
    # tool then read `inf <= 2.0 -> False` and counted a FORMAT error as a docking
    # failure (criterion C-1: ERROR is not FAIL). That was 20 cells across four
    # published CSVs. The status no longer lies. Note that `rmsd_error` was NOT added
    # to the analysis tools' DROP sets, so these cells stay in the denominator and
    # still count as failures; what changed is that they are now VISIBLE. Removing them
    # from the denominator would be a separate, deliberate decision (benchmark/HEADLINE.md).
    ST_RMSD=ok
    case "$wm" in
      inf|-inf|nan|NaN|INF|NA) ST_RMSD=rmsd_error;;
    esac
    csv_append "$T,$m,$S,$wm,$aff,$RES,$ST_RMSD,$RESOLVE_TOL,$SCAFFOLD_STRICT,$SR,$MA,$TK"
  done
  echo "$T $TAG seed=$S done"
done
