#!/bin/bash
# ============================================================================
# run_tests.sh -- the whole test suite, one command.
#
#   usage:  test/run_tests.sh [--engines]
#
# Added by the code audit (docs/CODE_AUDIT.md). Before it, the six unit-test
# files under src/lib/*_test.cpp were never compiled by anything: they are not
# in makefile_common's LIBOBJ (they each carry their own main(), so they cannot
# be) and no target built them. They were dead source.
#
# Layer 1 (always runs, no docking, seconds):
#   compiles and runs every src/lib/*_test.cpp against the real library sources.
# Layer 2 (always runs, no build):
#   flag_parity.sh -- every project CLI flag and default, compared across the
#   CPU, CUDA and OpenCL front-ends.
# Layer 3 (--engines only):
#   determinism and untethered-regression checks that need built binaries.
#   Skipped with a stated reason when a binary is missing, never silently.
#
# Exit code 0 = no regressions. Boundary cases that pin an OPEN audit finding
# report "OPEN" and do not fail the suite; see TESTING.md for that list.
# ============================================================================
set -u

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/.." && pwd)
LIB=$ROOT/src/lib
WORK=${TMPDIR:-/tmp}/vina_tests_$$
mkdir -p "$WORK" || { echo "cannot create $WORK"; exit 1; }
trap 'rm -rf "$WORK"' EXIT

CXX=${CXX:-g++}
CXXFLAGS=${CXXFLAGS:--std=c++14 -O1 -Wno-parentheses}
fail=0
ran=0
skipped=0

say() { printf '%s\n' "$*"; }
hr()  { say "------------------------------------------------------------"; }

# Each unit test, with the library sources it needs to link.
# (Kept explicit rather than globbing: these are the real dependencies, and a
#  wrong list shows up as a link error rather than as a silent skip.)
run_unit() {
  local name=$1; shift
  local srcs=""
  for s in "$@"; do srcs="$srcs $LIB/$s"; done
  printf '%-26s ' "$name"
  if ! $CXX $CXXFLAGS -I "$LIB" -o "$WORK/$name" "$LIB/${name}.cpp" $srcs > "$WORK/$name.build" 2>&1; then
    say "BUILD FAILED"; sed 's/^/    /' "$WORK/$name.build" | head -8; fail=1; return
  fi
  shift_args=""
  # mol2_test needs an input file and a scratch output path.
  if [ "$name" = "mol2_test" ]; then
    local m=$ROOT/example/docking_with_macrocycles/data/BACE_1_ligand.mol2
    if [ ! -f "$m" ]; then say "SKIP (no sample mol2 in example/)"; skipped=$((skipped+1)); return; fi
    shift_args="$m $WORK/roundtrip.mol2"
  fi
  if "$WORK/$name" $shift_args > "$WORK/$name.out" 2>&1; then
    local open
    open=$(grep -c '^  OPEN ' "$WORK/$name.out" || true)
    if [ "${open:-0}" -gt 0 ]; then say "PASS ($open open finding(s))"; else say "PASS"; fi
    ran=$((ran+1))
  else
    say "FAIL"; sed 's/^/    /' "$WORK/$name.out" | grep -E 'FAIL|OVERALL' | head -10; fail=1
  fi
}

hr; say "LAYER 1 -- unit tests (src/lib/*_test.cpp)"; hr
run_unit tether_test              tether.cpp
run_unit dihedral_tether_test     dihedral_tether.cpp
run_unit tether_boundary_test     tether.cpp dihedral_tether.cpp
run_unit kabsch_test              kabsch.cpp
run_unit mol2_test                mol2.cpp
run_unit subgraph_match_test      subgraph_match.cpp kabsch.cpp mol2.cpp
run_unit smarts_test              smarts.cpp subgraph_match.cpp mol2.cpp kabsch.cpp

say ""
hr; say "LAYER 2 -- cross-engine flag parity"; hr
if bash "$HERE/flag_parity.sh"; then ran=$((ran+1)); else fail=1; fi

if [ "${1:-}" = "--engines" ]; then
  say ""
  hr; say "LAYER 3 -- engine-level checks (built binaries)"; hr
  bash "$HERE/engine_checks.sh" || fail=1
else
  say ""
  say "LAYER 3 -- skipped (pass --engines to run determinism + regression checks)"
fi

say ""
hr
if [ $fail -eq 0 ]; then
  say "SUITE: PASS   ($ran group(s) ran, $skipped skipped)"
else
  say "SUITE: FAIL   -- see the FAIL lines above"
fi
hr
exit $fail
