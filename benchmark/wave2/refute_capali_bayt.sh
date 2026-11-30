#!/bin/bash
# refute.claude.orch.capali-bayt
#
# TARGET (orchestrator, LEDGER.jsonl):
#   id     : orch.capali-bayt
#   expect : e8c1905e568ed77105831a63904d01df
#   cmd    : cd /home/melih/Desktop/tether/forum/fixtures \
#            && .../vina --receptor ... --tether_file scaffold.tether --tether_k 10 \
#               --out /tmp/vt.pdbqt >/dev/null 2>&1; md5sum /tmp/vt.pdbqt
#
# WHAT IS *NOT* BEING DISPUTED.  Part 1 below re-measures the substance and it holds:
# the md5 is a genuine, reproducible property of the computation.
#
# WHAT IS BEING DISPUTED.  The claim's command cannot distinguish "the engine ran and
# produced this" from "the engine did not run and /tmp/vt.pdbqt still holds a previous
# run's bytes".  Three properties of the command string combine:
#   (a) stdout AND stderr are discarded  ->  bin/verify's INFRA regexp can never fire;
#   (b) the exit status is discarded (`;` not `&&`)  ->  a failed run is not noticed;
#   (c) the answer is read back from /tmp/vt.pdbqt, a persistent, world-writable path
#       that the FIRST successful verify already populated.
# So from the first PASS onward the claim is self-confirming, and a genuine ERROR
# ("I could not check") is laundered into a PASS ("the claim is true").  bin/verify's
# own source comment says that conflation is the one thing the ledger must not do.
#
# This script never writes /tmp/vt.pdbqt.  The ONLY change made to the claim's command
# in part 3 is the --out path (so the orchestrator's artifact is untouched) and a
# deliberately broken --receptor (standing in for any reason the engine cannot run:
# deleted fixture, renamed flag, unbuilt binary, no such file).
set -u
V=${VINA:-/home/melih/Desktop/tether/final_claude/AutoDock-Vina/build/linux/release/vina}
FX=/home/melih/Desktop/tether/forum/fixtures
EXPECT=e8c1905e568ed77105831a63904d01df
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
OUT=$W/vt_private.pdbqt

echo "=== part 1: is the md5 real?  (claim's substance, re-measured independently) ==="
"$V" --receptor $FX/1iep_receptor.pdbqt --ligand $FX/1iep_ligand.pdbqt \
  --center_x 15.190 --center_y 53.903 --center_z 16.917 \
  --size_x 20 --size_y 20 --size_z 20 --seed 42 --exhaustiveness 8 --cpu 4 \
  --tether_file $FX/scaffold.tether --tether_k 10 --out "$OUT" >/dev/null 2>&1
GOT=$(md5sum < "$OUT" | cut -d' ' -f1)
echo "honest run           -> $GOT"
[ "$GOT" = "$EXPECT" ] && echo "SUBSTANCE: UPHELD (absolute input paths, private out path, same md5)" \
                       || { echo "SUBSTANCE: md5 differs -- that would be a FAIL of the claim, not this refutation"; exit 1; }

echo
echo "=== part 2: the claim's answer is read back from a persistent shared path ==="
if [ -f /tmp/vt.pdbqt ]; then
  echo "/tmp/vt.pdbqt exists NOW with md5 $(md5sum < /tmp/vt.pdbqt | cut -d' ' -f1)"
  echo "(written by an earlier verify of orch.capali-bayt; nothing cleans it up)"
else
  echo "/tmp/vt.pdbqt absent at this moment -- the window is open only until the next verify"
fi

echo
echo "=== part 3: same command shape, engine CANNOT run, stale file still answers ==="
cp "$OUT" "$OUT.stale"                     # stands in for "a previous verify left bytes here"
"$V" --receptor $FX/NO_SUCH_RECEPTOR.pdbqt --ligand $FX/1iep_ligand.pdbqt \
  --center_x 15.190 --center_y 53.903 --center_z 16.917 \
  --size_x 20 --size_y 20 --size_z 20 --seed 42 --exhaustiveness 8 --cpu 4 \
  --tether_file $FX/scaffold.tether --tether_k 10 --out "$OUT.stale" >/dev/null 2>&1
RC=$?
VAC=$(md5sum < "$OUT.stale" | cut -d' ' -f1)
echo "vina exit status     -> $RC  (non-zero: the engine refused to run)"
echo "bytes written by it  -> none"
echo "what md5sum reports  -> $VAC"
echo
if [ "$VAC" = "$EXPECT" ] && [ "$RC" -ne 0 ]; then
  echo "VACUOUS-PASS $EXPECT"
  echo "A run that did not happen produced the expected hash. bin/verify would write PASS,"
  echo "because stderr was discarded inside the claim's own command and so the INFRA"
  echo "regexp (No such file or directory|...) never sees it. ERROR was laundered into PASS."
  echo
  echo "MINIMAL FIX (keeps the same evidence, removes the vacuity):"
  echo "  OUT=\$(mktemp); rm -f \"\$OUT\"; vina ... --out \"\$OUT\" >/dev/null 2>&1 \\"
  echo "    && md5sum < \"\$OUT\" || echo ENGINE-DID-NOT-RUN"
  echo "  i.e. (1) fresh output path per run, (2) '&&' not ';', (3) md5sum < file so the"
  echo "  path never appears in the output, (4) an explicit token when the engine fails."
  exit 0
else
  echo "NOT-REFUTED: the stale-artifact path did not reproduce the expected hash."
  exit 0
fi
