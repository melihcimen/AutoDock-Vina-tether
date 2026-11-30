#!/bin/bash
# Refutation probe for orch.capali-bayt: is md5 e8c1905e... a reproducible property
# of (ligand, receptor, seed=42, exh=8, cpu=4, scaffold.tether, k=10)?
set -u
V=${VINA:-/home/melih/Desktop/tether/final_claude/AutoDock-Vina/build/linux/release/vina}
FX=/home/melih/Desktop/tether/forum/fixtures
W=$(mktemp -d)
run() { # run <cpu> <tag>
  "$V" --receptor $FX/1iep_receptor.pdbqt --ligand $FX/1iep_ligand.pdbqt \
    --center_x 15.190 --center_y 53.903 --center_z 16.917 \
    --size_x 20 --size_y 20 --size_z 20 --seed 42 --exhaustiveness 8 --cpu "$1" \
    --tether_file $FX/scaffold.tether --tether_k 10 --out "$W/$2.pdbqt" >/dev/null 2>&1
  printf '%s cpu=%s %s\n' "$(md5sum < "$W/$2.pdbqt" | cut -d' ' -f1)" "$1" "$2"
}
N=${N:-6}; CPUS=${CPUS:-"1 2 3 8 16"}
REPS=$(seq 1 "$N")
for i in $REPS; do run 4 "c4_r$i"; done
for c in $CPUS; do run "$c" "c${c}_x"; done
D=$(for i in $REPS; do md5sum < "$W/c4_r$i.pdbqt" | cut -d' ' -f1; done | sort -u | wc -l)
ALL=$( { for i in $REPS; do md5sum < "$W/c4_r$i.pdbqt"; done; for c in $CPUS; do md5sum < "$W/c${c}_x.pdbqt"; done; } | cut -d' ' -f1 | sort -u | wc -l)
echo "distinct md5 over $N cpu=4 repeats: $D"
echo "distinct md5 over all runs (cpu 4 x $N, plus cpu $CPUS): $ALL"
if [ "$ALL" = "1" ]; then echo "DETERMINISTIC-AND-CPU-INVARIANT $(md5sum < "$W/c4_r1.pdbqt" | cut -d' ' -f1)"
else echo "NONDETERMINISTIC: $ALL distinct outputs"; fi
rm -rf "$W"
