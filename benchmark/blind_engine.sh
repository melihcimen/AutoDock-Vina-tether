#!/bin/bash
# W2-A5 engine row -- BLIND arm (K=8, no tether) at the CANONICAL tight box,
# five seeds, one engine per invocation, one cluster per invocation.
# blind.sh is CUDA-only and its CSVs are already in the ledger; this is a
# separate harness so those files stay untouched. Same success criterion
# (status==ok and whole-molecule heavy-atom RMSD <= 2.0 A), same K=8 set,
# same box, so the three engines are directly comparable.
#
# usage: blind_engine.sh <cpu|cuda|opencl> <cluster>
set +u
HERE=$(cd "$(dirname "$0")" && pwd)
SP=${SP:-/tmp/claude-1000/-home-melih-AutoDock-Vina/dda0c0cf-efed-4622-9adb-8fa1e9e83746/scratchpad}
B=${B:-$SP/bench}; W=${W:-$SP/vs11}
E=${CHEM_BIN:-$HOME/vs6env/bin}
V=${VINA:-$HERE/../build/linux/release/vina}
G=${GPU_VINA:-$HERE/../../Vina-CUDA/Vina-CUDA_v1.1/Vina-GPU-2-1-CUDA}
O_CL=${OPENCL_VINA:-$HERE/../../Vina-GPU-2.1/AutoDock-Vina-GPU-2.1/AutoDock-Vina-GPU-2-1}
EXH=${EXH:-16}
SEEDS=${SEEDS:-"42 7 1234 99 2718"}
BOXFILE=${BOXFILE:-$HERE/definitions/tight_boxes.txt}

ENG=$1; T=$2
CSV=${CSV:-$W/engine_blind_${ENG}.csv}
D=$B/$T
[ -d "$D" ] || { echo "$T: not staged"; exit 1; }
read -r _ CX CY CZ SZ < <(awk -v t="$T" '$1==t{print}' "$BOXFILE")
[ -n "$SZ" ] || { echo "$T: no box in $BOXFILE"; exit 1; }

# $D/k8 is shared with blind.sh and with the other engines by design (identical
# content), but a concurrent run must not read a half-written file: copy to a
# temporary name in the same directory and rename, under a per-cluster lock.
mkdir -p "$D/k8" "$D/.locks"
(
  flock 9
  while read -r m; do
    [ -s "$D/k8/$m.pdbqt" ] && continue
    cp "$D/ligs/$m.pdbqt" "$D/k8/.$m.tmp" && mv -f "$D/k8/.$m.tmp" "$D/k8/$m.pdbqt"
  done < "$D/c0_members.txt"
) 9>"$D/.locks/k8.lock"
bash "$HERE/check_box.sh" "$SZ" "$D"/k8/*.pdbqt || exit 1

[ -s "$CSV" ] || echo "cluster,member_stem,engine,exh,seed,whole_molecule_rmsd,affinity,status" > "$CSV"

for S in $SEEDS; do
  have=$(awk -F, -v c="$T" -v e="$ENG" -v s="$S" 'NR>1 && $1==c && $3==e && $5==s' "$CSV" | wc -l)
  if [ "$have" -ge 8 ]; then echo "$T $ENG seed=$S already complete -- skip"; continue; fi
  if [ "$have" -gt 0 ]; then
    awk -F, -v c="$T" -v e="$ENG" -v s="$S" 'NR==1 || !($1==c && $3==e && $5==s)' "$CSV" > "$CSV.tmp" && mv "$CSV.tmp" "$CSV"
    echo "$T $ENG seed=$S was PARTIAL ($have) -- dropped and redone"
  fi
  O=$D/eng_${ENG}_$S; rm -rf "$O"; mkdir -p "$O"
  BOXA=(--center_x "$CX" --center_y "$CY" --center_z "$CZ" --size_x "$SZ" --size_y "$SZ" --size_z "$SZ")
  case "$ENG" in
    cuda)   "$G" --receptor "$D/receptor.pdbqt" --ligand_directory "$D/k8" --output_directory "$O" \
                 "${BOXA[@]}" --thread 8000 --rilc_bfgs 0 --seed "$S" > "$O/dock.log" 2>&1 ;;
    opencl) ( cd "$(dirname "$O_CL")" && "$O_CL" --receptor "$D/receptor.pdbqt" \
                 --ligand_directory "$D/k8" --output_directory "$O" \
                 "${BOXA[@]}" --thread 8000 --seed "$S" ) > "$O/dock.log" 2>&1 ;;
    cpu)    while read -r m; do
              "$V" --receptor "$D/receptor.pdbqt" --ligand "$D/k8/$m.pdbqt" --out "$O/${m}_out.pdbqt" \
                   "${BOXA[@]}" --exhaustiveness "$EXH" --seed "$S" --cpu "${NCPU:-8}" \
                   >> "$O/dock.log" 2>&1
            done < "$D/c0_members.txt" ;;
    *) echo "unknown engine: $ENG"; exit 2 ;;
  esac

  while read -r m; do
    P=$O/${m}_out.pdbqt
    if [ ! -s "$P" ]; then echo "$T,$m,$ENG,$EXH,$S,NA,NA,no_output" >> "$CSV"; continue; fi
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
    echo "$T,$m,$ENG,$EXH,$S,$wm,$aff,$ST_RMSD" >> "$CSV"
  done < "$D/c0_members.txt"
  echo "$T $ENG seed=$S done"
done
