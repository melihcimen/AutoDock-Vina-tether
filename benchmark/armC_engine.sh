#!/bin/bash
# W2-A5 / W2-A10 engine row -- ARM C (crystal-template tether, members 2..8) at the
# CANONICAL tight box, five seeds, one engine per invocation, one cluster per call.
# Arm C's template is the CRYSTAL pose of member 1, so the aligned-analog set and the
# tether references are SEED-INDEPENDENT and are built once per cluster. That is the
# only difference from armcd.sh, which rebuilds them per seed because arm D's template
# pose is itself a per-seed docking result.
#
# usage: armC_engine.sh <cpu|cuda|opencl> <cluster>
set +u
HERE=$(cd "$(dirname "$0")" && pwd)
SP=${SP:-/tmp/claude-1000/-home-melih-AutoDock-Vina/dda0c0cf-efed-4622-9adb-8fa1e9e83746/scratchpad}
B=${B:-$SP/bench}; W=${W:-$SP/vs11}
E=${CHEM_BIN:-$HOME/vs6env/bin}
V=${VINA:-$HERE/../build/linux/release/vina}
G=${GPU_VINA:-$HERE/../../Vina-CUDA/Vina-CUDA_v1.1/Vina-GPU-2-1-CUDA}
O_CL=${OPENCL_VINA:-$HERE/../../Vina-GPU-2.1/AutoDock-Vina-GPU-2.1/AutoDock-Vina-GPU-2-1}
EXH=${EXH:-16}
TK=${TK:-5}; TTOL=${TTOL:-0.5}
SEEDS=${SEEDS:-"42 7 1234 99 2718"}
BOXFILE=${BOXFILE:-$HERE/definitions/tight_boxes.txt}

ENG=$1; T=$2
CSV=${CSV:-$W/engine_armC_${ENG}.csv}
D=$B/$T
[ -d "$D" ] || { echo "$T: not staged"; exit 1; }
CORE=$D/cores/cluster_0_rigidcore.mol2
read -r _ CX CY CZ SZ < <(awk -v t="$T" '$1==t{print}' "$BOXFILE")
[ -n "$SZ" ] || { echo "$T: no box in $BOXFILE"; exit 1; }
M1=$(head -1 "$D/c0_members.txt"); DOCKSET=$(tail -n +2 "$D/c0_members.txt")

# ---- one-time per cluster: aligned analogs + crystal-template tether refs ----
# PER-ENGINE directories, deliberately NOT shared between engines. An earlier
# version used $D/engC_ref and $D/engC_lig for all three engines; running two
# engines concurrently then had one process `rm -rf` the input directory while
# the other was enumerating it, and the CUDA front-end silently docked whatever
# subset it happened to see (2 of 7 ligands, no error on stderr). That produced
# 6 fabricated `skipped_unresolved` rows across two targets. Per-engine paths
# plus the build lock below make the harness safe to run in parallel.
RD=$D/engC_ref_$ENG; LD=$D/engC_lig_$ENG
if [ ! -s "$RD/.done" ]; then
  mkdir -p "$D/.locks"
  (
    flock 9
    if [ ! -s "$RD/.done" ]; then
      rm -rf "$RD" "$LD"; mkdir -p "$RD" "$LD"
      AN=$W/engC_an_${T}_$ENG.mol2; : > "$AN"
      for m in $DOCKSET; do /bin/cat "$D/mol2/$m.mol2" >> "$AN"; done
      $V --prepare_tether --prepare_batch --ref "$D/mol2/$M1.mol2" --analogs "$AN" \
         --scaffold_mol2 "$CORE" --out_dir "$RD" > "$RD/prep.log" 2>&1
      for m in $DOCKSET; do
        [ -s "$RD/$m.mol2" ] || continue
        $E/obabel "$RD/$m.mol2" -O "$LD/$m.sdf" >/dev/null 2>&1
        $E/python $E/mk_prepare_ligand.py -i "$LD/$m.sdf" -o "$LD/$m.pdbqt" >/dev/null 2>&1
        rm -f "$LD/$m.sdf"; [ -s "$LD/$m.pdbqt" ] || rm -f "$LD/$m.pdbqt"
      done
      touch "$RD/.done"
    fi
  ) 9>"$D/.locks/engC_$ENG.lock"
fi
# In arm C the alignment is seed-independent, so the gate decides at cluster level;
# a refusal must still stay visible as a row (criterion 7).
if ! bash "$HERE/check_box.sh" "$SZ" "$LD"/*.pdbqt > "$D/boxgate_$ENG.log" 2>&1; then
  for S in $SEEDS; do
    have=$(awk -F, -v c="$T" -v e="$ENG" -v s="$S" 'NR>1 && $1==c && $3==e && $5==s' "$CSV" | wc -l)
    [ "$have" -gt 0 ] && continue
    for m in $DOCKSET; do echo "$T,$m,$ENG,$EXH,$S,NA,NA,NA,box_gate_refused" >> "$CSV"; done
  done
  echo "$T armC $ENG BOX GATE REFUSED -- row recorded"
  grep -E 'FAIL|BOX CHECK' "$D/boxgate_$ENG.log" | tail -2
  exit 0
fi

[ -s "$CSV" ] || echo "cluster,member_stem,engine,exh,seed,whole_molecule_rmsd,affinity,resolved,status" > "$CSV"

BOXA=(--center_x "$CX" --center_y "$CY" --center_z "$CZ" --size_x "$SZ" --size_y "$SZ" --size_z "$SZ")

for S in $SEEDS; do
  have=$(awk -F, -v c="$T" -v e="$ENG" -v s="$S" 'NR>1 && $1==c && $3==e && $5==s' "$CSV" | wc -l)
  if [ "$have" -ge 7 ]; then echo "$T armC $ENG seed=$S already complete -- skip"; continue; fi
  if [ "$have" -gt 0 ]; then
    awk -F, -v c="$T" -v e="$ENG" -v s="$S" 'NR==1 || !($1==c && $3==e && $5==s)' "$CSV" > "$CSV.tmp" && mv "$CSV.tmp" "$CSV"
    echo "$T armC $ENG seed=$S was PARTIAL ($have) -- dropped and redone"
  fi
  O=$D/engC_out_${ENG}_$S; rm -rf "$O"; mkdir -p "$O"
  case "$ENG" in
    cuda)   "$G" --receptor "$D/receptor.pdbqt" --ligand_directory "$LD" --output_directory "$O" \
                 --ref_dir "$RD" --out_table "$O/table.csv" "${BOXA[@]}" \
                 --thread 8000 --rilc_bfgs 0 --seed "$S" > "$O/dock.log" 2>&1 ;;
    opencl) ( cd "$(dirname "$O_CL")" && "$O_CL" --receptor "$D/receptor.pdbqt" \
                 --ligand_directory "$LD" --output_directory "$O" \
                 --ref_dir "$RD" --out_table "$O/table.csv" "${BOXA[@]}" \
                 --thread 8000 --seed "$S" ) > "$O/dock.log" 2>&1 ;;
    cpu)    for m in $DOCKSET; do
              [ -s "$LD/$m.pdbqt" ] && [ -s "$RD/${m}_ref.txt" ] || continue
              "$V" --receptor "$D/receptor.pdbqt" --ligand "$LD/$m.pdbqt" --out "$O/${m}_out.pdbqt" \
                   "${BOXA[@]}" --tether_reference "$RD/${m}_ref.txt" \
                   --tether_k "$TK" --tether_tol "$TTOL" \
                   --exhaustiveness "$EXH" --seed "$S" --cpu "${NCPU:-6}" \
                   >> "$O/dock.log" 2>&1
            done ;;
    *) echo "unknown engine: $ENG"; exit 2 ;;
  esac

  for m in $DOCKSET; do
    RES=no; [ -s "$RD/${m}_ref.txt" ] && RES=yes
    TETH=$(awk -F, -v i="$m" '$1==i{print $2; exit}' "$O/table.csv" 2>/dev/null)
    [ "$TETH" = "1" ] && RES=yes
    [ "$TETH" = "0" ] && RES=no
    P=$O/${m}_out.pdbqt
    if [ ! -s "$P" ]; then
      if [ ! -s "$RD/$m.mol2" ]; then echo "$T,$m,$ENG,$EXH,$S,NA,NA,unaligned,unaligned_scaffold" >> "$CSV"
      elif [ "$RES" = yes ]; then     echo "$T,$m,$ENG,$EXH,$S,NA,NA,refused,skipped_unresolved" >> "$CSV"
      else                            echo "$T,$m,$ENG,$EXH,$S,NA,NA,NA,no_output" >> "$CSV"; fi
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
    echo "$T,$m,$ENG,$EXH,$S,$wm,$aff,$RES,$ST_RMSD" >> "$CSV"
  done
  echo "$T armC $ENG seed=$S done"
done
