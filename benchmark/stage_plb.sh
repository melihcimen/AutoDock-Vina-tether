#!/bin/bash
# ============================================================================
# stage_plb.sh -- regenerate the PLB congeneric-series benchmark from durable
# sources. This exists because the working scratchpad has been wiped three times
# (VS5, VS7, VS8); everything needed to rebuild the benchmark must live in git.
#
# A clean checkout of this repo + the PLB data directory is sufficient. Nothing
# here depends on a scratchpad.
#
# ZERO Python in the pipeline. obabel/obrms (C++) do the conversions and scoring.
# Meeko (mk_prepare_ligand.py) is the project's STANDING EXCEPTION: it is the
# user's manual sdf -> pdbqt conversion, invoked OUTSIDE the cluster/dock path.
# It is the DEFAULT here because it is what the VS6 benchmark used; --prep obabel
# reproduces the VS7 configuration (see BENCHMARK.md, "the prep confound").
#
# usage: stage_plb.sh <outdir> [--prep meeko|obabel] [--plb <dir>] <target>...
# ============================================================================
set +u

HERE=$(cd "$(dirname "$0")" && pwd)
PREP=meeko
PLB=$HOME/tether_benchmarks/plb/data
E=${CHEM_BIN:-$HOME/vs6env/bin}           # obabel/obrms + Meeko entry points
V=${VINA:-$HERE/../build/linux/release/vina}

OUT=$1; shift
while [ $# -gt 0 ]; do
  case "$1" in
    --prep) PREP=$2; shift 2;;
    --plb)  PLB=$2;  shift 2;;
    *) break;;
  esac
done
[ -n "$OUT" ] || { echo "usage: stage_plb.sh <outdir> [--prep meeko|obabel] [--plb dir] <target>..."; exit 1; }

for T in "$@"; do
  P=$PLB/$T/01_protein/crd/protein.pdb
  L=$PLB/$T/02_ligands/ligands.sdf
  D=$OUT/$T
  [ -f "$P" ] && [ -f "$L" ] || { echo "$T: MISSING inputs ($P / $L)"; continue; }
  mkdir -p "$D/ligs" "$D/sdf" "$D/mol2" "$D/cores"     # --core_dir must pre-exist

  # ---- receptor: protein ATOM records only, rigid pdbqt at pH 7.4 -----------
  awk '/^ATOM/' "$P" > "$D/protein_atoms.pdb"
  $E/obabel -ipdb "$D/protein_atoms.pdb" -O "$D/receptor.pdbqt" -xr -p 7.4 >/dev/null 2>&1

  # ---- ligands: split multi-SDF by title, then mol2 (clustering) + pdbqt ----
  ( cd "$D/sdf" && $E/obabel "$L" -O lig.sdf --split >/dev/null 2>&1 )
  n=0
  for f in "$D"/sdf/*.sdf; do
    [ -f "$f" ] || continue
    b=$(basename "$f" .sdf)
    $E/obabel "$f" -O "$D/mol2/${b}.mol2" >/dev/null 2>&1
    case "$PREP" in
      meeko)  $E/python $E/mk_prepare_ligand.py -i "$f" -o "$D/ligs/${b}.pdbqt" >/dev/null 2>&1;;
      obabel) $E/obabel "$f" -O "$D/ligs/${b}.pdbqt" >/dev/null 2>&1;;
      *) echo "unknown --prep $PREP"; exit 1;;
    esac
    [ -s "$D/ligs/${b}.pdbqt" ] && n=$((n+1))
  done

  # ---- box: union bbox of all ligand heavy atoms, +20 A, cubic, capped 40 ---
  # (heavy-atom bbox is prep-independent: meeko and obabel give identical boxes)
  awk '/^ATOM|^HETATM/{x=substr($0,31,8)+0;y=substr($0,39,8)+0;z=substr($0,47,8)+0;
        if(!s){x0=x1=x;y0=y1=y;z0=z1=z;s=1}
        if(x<x0)x0=x; if(x>x1)x1=x; if(y<y0)y0=y; if(y>y1)y1=y; if(z<z0)z0=z; if(z>z1)z1=z}
      END{cx=(x0+x1)/2; cy=(y0+y1)/2; cz=(z0+z1)/2;
          e=x1-x0; if(y1-y0>e)e=y1-y0; if(z1-z0>e)e=z1-z0; sz=e+20; if(sz>40)sz=40;
          printf "%.3f %.3f %.3f %.3f\n", cx, cy, cz, sz}' "$D"/ligs/*.pdbqt > "$D/box.txt"

  # ---- cluster by shared rigid scaffold (engine, C++) ----------------------
  cat "$D"/mol2/*.mol2 > "$D/db.mol2" 2>/dev/null
  $V --cluster_ligands --rigid_core --sim 0.7 --database "$D/db.mol2" \
     --out_clusters "$D/clusters.txt" --core_dir "$D/cores" > "$D/cluster.log" 2>&1

  # ---- the benchmark set: first 8 members of cluster 0 ---------------------
  awk '/^# cluster 0 /{f=1;next} /^# cluster/{f=0} f&&/^member /{print $2}' \
      "$D/clusters.txt" | head -8 > "$D/c0_members.txt"

  # ---- tight_box.txt (K=8 union extent + 5 A) & middle_box.txt (max span + 10 A) ----
  C0_PDBQTS=$(awk -v d="$D/ligs" '{printf "%s/%s.pdbqt ", d, $1}' "$D/c0_members.txt")
  awk '/^ATOM|^HETATM/{x=substr($0,31,8)+0;y=substr($0,39,8)+0;z=substr($0,47,8)+0;
        if(!s){x0=x1=x;y0=y1=y;z0=z1=z;s=1}
        if(x<x0)x0=x; if(x>x1)x1=x; if(y<y0)y0=y; if(y>y1)y1=y; if(z<z0)z0=z; if(z>z1)z1=z}
      END{cx=(x0+x1)/2; cy=(y0+y1)/2; cz=(z0+z1)/2;
          e=x1-x0; if(y1-y0>e)e=y1-y0; if(z1-z0>e)e=z1-z0; sz=e+5;
          printf "%.3f %.3f %.3f %.3f\n", cx, cy, cz, sz}' $C0_PDBQTS > "$D/tight_box.txt"

  max_span=0
  for mf in $C0_PDBQTS; do
    [ -f "$mf" ] || continue
    ia=$(awk -f "$HERE/pdbqt_geom.awk" "$mf" | awk -F= '{for(i=1;i<=NF;i++) if($i~/max_interatomic$/) print $(i+1)}' | awk '{print $1}')
    max_span=$(awk -v a="$max_span" -v b="$ia" 'BEGIN{print (b+0>a+0)?b:a}')
  done
  awk -v s="$max_span" '{printf "%s %s %s %.3f\n", $1, $2, $3, s+10}' "$D/tight_box.txt" > "$D/middle_box.txt"

  echo "$T prep=$PREP ligands=$n box=$(cat "$D/box.txt") tight=$(cat "$D/tight_box.txt") middle=$(cat "$D/middle_box.txt") K=$(wc -l < "$D/c0_members.txt") $(grep -m1 '^# cluster 0 ' "$D/clusters.txt" | sed 's/^# //')"
done
