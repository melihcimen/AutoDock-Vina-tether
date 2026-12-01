#!/bin/bash
# VS11 Phase 3 -- template-tether arms at the CANONICAL (tight) box, five seeds.
#   arm C  : template = the CRYSTAL pose of member 1
#   arm D  : template = the pose of the per-seed consensus-rule pick, blind-docked
#            at THIS seed and THIS box (the honest full-pipeline measurement)
#   arm Df : template identity fixed to VS9's frozen-box selection (like-for-like
#            with VS10's single-seed arm D), pose still this seed's blind pose
# Docked set for all three = members 2..8, matching the VS9/VS10 protocol so the
# arms are paired against the same ligands.
#
# usage: armcd.sh <arm C|D|Df> <cluster>
set +u
HERE=$(cd "$(dirname "$0")" && pwd)
SP=${SP:-/tmp/claude-1000/-home-melih-AutoDock-Vina/dda0c0cf-efed-4622-9adb-8fa1e9e83746/scratchpad}
B=${B:-$SP/bench}; W=${W:-$SP/vs11}
W2=${W2:-$SP/vs12}
E=${CHEM_BIN:-$HOME/vs6env/bin}
V=${VINA:-$HERE/../build/linux/release/vina}
G=${GPU_VINA:-$HERE/../../Vina-CUDA/Vina-CUDA_v1.1/Vina-GPU-2-1-CUDA}
CSV=$W2/sweep.csv
SEEDS=${SEEDS:-"42 7 1234 99 2718"}
ARM=$1; T=$2; TOL=$3
D=$B/$T
CORE=$D/cores/cluster_0_rigidcore.mol2
BOXFILE=${BOXFILE:-$W/tight_boxes.txt}
[ -f "$BOXFILE" ] || BOXFILE="$HERE/definitions/tight_boxes.txt"
read -r _ CX CY CZ SZ < <(awk -v t="$T" '$1==t{print}' "$BOXFILE")

M1=$(head -1 "$D/c0_members.txt")
DOCKSET=$(tail -n +2 "$D/c0_members.txt")

# ---- mandatory C-4 box containment gate: abort before docking if clearance fails ----
CHECK_LIGS=()
for m in $DOCKSET; do CHECK_LIGS+=("$D/ligs/$m.pdbqt"); done
bash "$HERE/check_box.sh" "$SZ" "${CHECK_LIGS[@]}" || exit 1

[ -s "$CSV" ] || echo "cluster,member_stem,arm,seed,whole_molecule_rmsd,rigid_core_rmsd,affinity,resolved,status,template,resolve_tol" > "$CSV"

for S in $SEEDS; do
  have=$(awk -F, -v c="$T" -v a="$ARM" -v s="$S" -v tl="$TOL" 'NR>1 && $1==c && $3==a && $4==s && $11==tl' "$CSV" | wc -l)
  if [ "$have" -ge 7 ]; then echo "$T arm=$ARM seed=$S complete -- skip"; continue; fi
  if [ "$have" -gt 0 ]; then
    awk -F, -v c="$T" -v a="$ARM" -v s="$S" -v tl="$TOL" 'NR==1 || !($1==c && $3==a && $4==s && $11==tl)' "$CSV" > "$CSV.tmp" && mv "$CSV.tmp" "$CSV"
    echo "$T arm=$ARM seed=$S PARTIAL ($have) -- dropped, redoing"
  fi

  # ---- pick template member + its pose ------------------------------------
  case "$ARM" in
    C)  TM=$M1; TP=$D/mol2/$TM.mol2 ;;
    D)  TM=$(awk -v t="$T" '$1==t{print $2}' "$W/vs11_templates_$S.txt"); TP=$D/out_tight_$S/${TM}_top.mol2 ;;
    Df) TM=$(awk -v t="$T" '/rule-selected template/{if($1==t)print $NF}' "$HERE/results/vs9_arm_d_templates.txt"); TP=$D/out_tight_$S/${TM}_top.mol2 ;;
  esac
  if [ -z "$TM" ] || [ ! -s "$TP" ]; then
    for m in $DOCKSET; do echo "$T,$m,$ARM,$S,NA,NA,NA,NA,no_template,${TM:-none},$TOL" >> "$CSV"; done
    echo "$T arm=$ARM seed=$S NO TEMPLATE POSE"; continue
  fi

  # ---- build the tether references for the 7 analogs ----------------------
  # TOLERANCE-INDEPENDENT PREP. `--tether_resolve_tol` is passed only to the DOCKING
  # call below, and `--prepare_tether --prepare_batch` never sees it, so the
  # the aligned analogs and references are IDENTICAL across the five tol values.
  # (prep now ACCEPTS the tolerance, but only for its DIAGNOSTIC text;
  #  .mol2 and _ref.txt that get written stay tolerance-independent, so sharing is valid.
  #  See the `resolve_tol` comment in prepare_tether.h.) It used to be
  # because the directory names carried TOL, the same preparation ran five times
  # (obabel + Meeko, about 60 s per cell): a fivefold waste that changed no measurement.
  # built once per (arm, seed) and shared; the build runs under a flock,
  # because two processes racing on a shared scratch directory corrupted a CUDA run.
  # silently docked 2 of 7 ligands against a half-written prep directory.
  RD=$D/sweep_ref_${ARM}_$S; LD=$D/sweep_lig_${ARM}_$S
  if [ ! -s "$RD/.done" ]; then
    mkdir -p "$D/.locks"
    (
      flock 9
      if [ ! -s "$RD/.done" ]; then
        AN=$W/an_${T}_${ARM}_${S}.mol2; : > "$AN"
        for m in $DOCKSET; do /bin/cat "$D/mol2/$m.mol2" >> "$AN"; done
        rm -rf "$RD" "$LD"; mkdir -p "$RD" "$LD"
        $V --prepare_tether --prepare_batch --ref "$TP" --analogs "$AN" \
           --scaffold_mol2 "$CORE" --out_dir "$RD" > "$RD/prep.log" 2>&1
        # The docked ligand must be the ALIGNED analog that prepare_batch wrote: the
        # tether reference is resolved by COORDINATE against the input pose, so an
        # un-aligned input refuses as soon as the template pose leaves the crystal
        # position (which is every arm-D case). Meeko cannot kekulize the ar-bond mol2
        # directly, so round-trip through SDF -- this keeps the CANONICAL Meeko prep
        # and changes only the coordinates.
        for m in $DOCKSET; do
          [ -s "$RD/$m.mol2" ] || continue
          $E/obabel "$RD/$m.mol2" -O "$LD/$m.sdf" >/dev/null 2>&1
          $E/python $E/mk_prepare_ligand.py -i "$LD/$m.sdf" -o "$LD/$m.pdbqt" >/dev/null 2>&1
          rm -f "$LD/$m.sdf"
          [ -s "$LD/$m.pdbqt" ] || rm -f "$LD/$m.pdbqt"
        done
        touch "$RD/.done"
      fi
    ) 9>"$D/.locks/sweep_${ARM}_$S.lock"
  fi
  # C-4 gate, on the aligned analogs: a refusal must not make the WHOLE cell invisible
  # (criterion 7; the same gate in armcd.sh silently destroyed 28 rows of arm D cdk8).
  if ! bash "$HERE/check_box.sh" "$SZ" "$LD"/*.pdbqt > "$LD/boxgate.log" 2>&1; then
    for m in $DOCKSET; do echo "$T,$m,$ARM,$S,NA,NA,NA,NA,box_gate_refused,$TM,$TOL" >> "$CSV"; done
    echo "$T arm=$ARM seed=$S tol=$TOL BOX GATE REFUSED -- row recorded, continuing"
    continue
  fi
  O=$D/out_${ARM}_${S}_${TOL}; rm -rf "$O"; mkdir -p "$O"
  $G --receptor "$D/receptor.pdbqt" --ligand_directory "$LD" --output_directory "$O" \
     --ref_dir "$RD" --out_table "$O/table.csv" \
     --center_x "$CX" --center_y "$CY" --center_z "$CZ" \
     --size_x "$SZ" --size_y "$SZ" --size_z "$SZ" \
     --thread 8000 --rilc_bfgs 0 --seed "$S" --tether_resolve_tol "$TOL" > "$O/dock.log" 2>&1

  for m in $DOCKSET; do
    HASREF=no; [ -s "$RD/${m}_ref.txt" ] && HASREF=yes
    # prefer the engine's own verdict: out_table column 2 is `tethered`
    TETH=$(awk -F, -v i="$m" '$1==i{print $2; exit}' "$O/table.csv" 2>/dev/null)
    [ "$TETH" = "1" ] && HASREF=yes
    [ "$TETH" = "0" ] && HASREF=no
    P=$O/${m}_out.pdbqt
    if [ ! -s "$P" ]; then
      if [ ! -s "$RD/$m.mol2" ]; then echo "$T,$m,$ARM,$S,NA,NA,NA,unaligned,unaligned_scaffold,$TM,$TOL" >> "$CSV"
      elif [ "$HASREF" = yes ]; then  echo "$T,$m,$ARM,$S,NA,NA,NA,refused,skipped_unresolved,$TM,$TOL" >> "$CSV"
      else                            echo "$T,$m,$ARM,$S,NA,NA,NA,NA,no_output,$TM,$TOL" >> "$CSV"; fi
      continue
    fi
    aff=$(awk '/^REMARK VINA RESULT/{print $4; exit}' "$P")
    $E/obabel "$P" -O "$O/${m}_top.mol2" -f 1 -l 1 >/dev/null 2>&1
    wm=$($E/obrms -f "$D/sdf/${m}.sdf" "$O/${m}_top.mol2" 2>/dev/null | awk '{print $NF; exit}')
    [ -n "$wm" ] || wm=NA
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
    # obrms 'inf'/'nan'/empty IS NOT A MEASUREMENT; see the same block in armC_knobs.sh
    # and benchmark/HEADLINE.md. Every script carries the SAME classification for it;
    # the same condition classified differently by different scripts is this
    ST_RMSD=ok
    case "$wm" in
      inf|-inf|nan|NaN|INF|NA) ST_RMSD=rmsd_error;;
    esac
    echo "$T,$m,$ARM,$S,$wm,$rc,$aff,$HASREF,$ST_RMSD,$TM,$TOL" >> "$CSV"
  done
  echo "$T arm=$ARM seed=$S done (template $TM)"
done
