#!/bin/bash
# VS11 Phase 3 -- VS6's position-aware cross-docking consensus rule, applied per
# (cluster, seed) to THAT seed's tight-box blind poses.
#
# Rule (VS6 Phase 3, rule A): pairwise IN-PLACE, no-superposition rigid-core RMSD
# between independently blind-docked members; a candidate scores by how many other
# members land within 2.0 A of the same absolute core position. Tie-break: lowest
# mean core distance.
#
# usage: select.sh <seed>   -> writes vs11_templates_<seed>.txt
set +u
HERE=$(cd "$(dirname "$0")" && pwd)
SP=${SP:-/tmp/claude-1000/-home-melih-AutoDock-Vina/dda0c0cf-efed-4622-9adb-8fa1e9e83746/scratchpad}
B=${B:-$SP/bench}; W=${W:-$SP/vs11}
S=$1
OUT=$W/vs11_templates_$S.txt
: > "$OUT"

for T in cdk8 eg5 mcl1 p38 pde2 pfkfb3 shp2 syk tnks2; do
  D=$B/$T; O=$D/out_tight_$S
  # gather each member's docked rigid-core coords (absolute receptor frame)
  CD=$W/cores_${T}_$S; rm -rf "$CD"; mkdir -p "$CD"
  while read -r m; do
    PR=$(ls "$O/pref/$m"/*_ref.txt 2>/dev/null | head -1)
    [ -n "$PR" ] && [ -s "$PR" ] && awk 'NF>=3&&$1!~/^#/{print $1,$2,$3}' "$PR" > "$CD/$m"
  done < "$D/c0_members.txt"

  ls "$CD" > "$CD/.list"
  awk -v T="$T" -v CD="$CD" '
    { cand[++nc] = $0 }
    END{
      for (i=1;i<=nc;i++){
        f = CD"/"cand[i]; n=0
        while ((getline line < f) > 0){ split(line,a," "); n++; X[i,n]=a[1]; Y[i,n]=a[2]; Z[i,n]=a[3] }
        close(f); NA[i]=n
      }
      best=-1
      for (i=1;i<=nc;i++){
        cnt=0; tot=0; m=0
        for (j=1;j<=nc;j++){
          if (i==j || NA[i]!=NA[j] || NA[i]==0) continue
          s=0
          for (k=1;k<=NA[i];k++){
            dx=X[i,k]-X[j,k]; dy=Y[i,k]-Y[j,k]; dz=Z[i,k]-Z[j,k]; s+=dx*dx+dy*dy+dz*dz }
          d=sqrt(s/NA[i]); tot+=d; m++
          if (d < 2.0) cnt++
        }
        mean = (m? tot/m : 999)
        if (cnt > best || (cnt == best && mean < bmean)) { best=cnt; bmean=mean; barg=cand[i] }
      }
      printf "%s %s consensus=%d mean_core_dist=%.3f\n", T, barg, best, bmean
    }' "$CD/.list" >> "$OUT"
done
/bin/cat "$OUT"
