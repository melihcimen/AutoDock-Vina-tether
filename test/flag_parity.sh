#!/bin/bash
# ============================================================================
# flag_parity.sh -- every project CLI flag and its default, compared across the
# three engine front-ends.
#
# Why this is a test and not a note: the same tether feature is implemented
# three times (CPU, CUDA, OpenCL) in three separate repositories. A flag that
# exists on one engine and not another, or carries a different default, means a
# measurement can silently run in a condition other than the one recorded. That
# is the single highest-consequence failure mode in this project's history.
#
# Engine repos are located by environment variable, else by the default paths.
# A missing repo is reported as SKIP with its path, never passed over silently.
#
#   CUDA_REPO    default <this repo's parent>/Vina-CUDA/Vina-CUDA_v1.1
#   OPENCL_REPO  default <this repo's parent>/Vina-GPU-2.1/AutoDock-Vina-GPU-2.1
#
# These defaults MUST stay relative to this repo. They used to be absolute
# ($HOME/Vina-*), which made the test compare the CPU front-end of the
# tree it lives in against the GPU front-ends of a DIFFERENT, older tree --
# precisely the 'runs in a condition other than the one recorded' failure the
# header above warns about. It reported dihedral_tether_dir as CPU-only long
# after that flag had been added to both GPU front-ends of this tree.
# ============================================================================
set -u

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/.." && pwd)
CPU_MAIN=$ROOT/src/main/main.cpp
PARENT=$(cd "$ROOT/.." && pwd)
CUDA_MAIN=${CUDA_REPO:-$PARENT/Vina-CUDA/Vina-CUDA_v1.1}/main/main.cpp
OPENCL_MAIN=${OPENCL_REPO:-$PARENT/Vina-GPU-2.1/AutoDock-Vina-GPU-2.1}/main/main.cpp

# Flags the project added. Engine-specific-by-design entries are listed in
# EXPECTED_CPU_ONLY / EXPECTED_GPU_ONLY and are reported as INFO, not failure.
FLAGS="tether_atom tether_x tether_y tether_z tether_k tether_tol tether_file
tether_reference tether_resolve_tol tether_ambiguity_tol dihedral_tether_file dihedral_tether_k
dihedral_tether_tol prepare_tether scaffold_smarts scaffold_strict scaffold_min_frac prepare_batch
cluster_ligands cluster_strict rigid_core core_dir out_dir out_ligand out_ref
ref ref_dir analog analogs screen batch dihedral_tether_dir ligand_directory
tether_rank database sim max_core min_core out_clusters out_table scaffold_mol2 ligand_dir"

# dihedral_tether_dir was later added to both GPU engines for CPU --screen parity,
# so it is no longer CPU-only: the parity test REQUIRES it in all three engines.
EXPECTED_CPU_ONLY="tether_atom tether_x tether_y tether_z screen batch ligand_dir"
# ligand_dir / ligand_directory: two NAMES for the same job. CPU takes --ligand_dir,
# the GPU engines take --ligand_directory, and each REJECTS the other's name rather
# than swallowing it silently: neither uses allow_unregistered, verified live with
# "Command line parse error: unrecognised option" and exit 1. So the hazard class is
# not "silently wrong condition" but an inconsistency in usability. It is recorded here
# so that whoever writes a driver script does not assume the two names are identical.
ALIAS_NOTE="ligand_dir(CPU) == ligand_directory(GPU) -- same function, different name"
EXPECTED_GPU_ONLY="ligand_directory"

# CAREFUL: this used to be `case " $2 " in *" $1 "*)`. FLAGS is a multi-line string, so
# a flag sitting at the end of a line (dihedral_tether_k, for example) carried a
# NEWLINE rather than a SPACE as its separator and was not found. Harmless while the
# list was one line, but the discovery gate then read eight flags as "not covered".
# Collapse every kind of whitespace to a single space.
in_list() {
  local hay; hay=$(printf '%s' "$2" | tr -s '[:space:]' ' ')
  case " $hay " in *" $1 "*) return 0;; *) return 1;; esac
}

has_flag() { grep -q "\"$1\"" "$2" 2>/dev/null; }

# Default value of a numeric flag, read from its C++ initialiser.
default_of() {
  sed -n -E "s/.*(double|int)[[:space:]]+$1[[:space:]]*=[[:space:]]*([-0-9.]+).*/\2/p" "$2" 2>/dev/null | head -1
}

fail=0
missing=0
for f in $CPU_MAIN $CUDA_MAIN $OPENCL_MAIN; do
  [ -f "$f" ] || { echo "  SKIP  engine front-end not found: $f"; missing=1; }
done
if [ ! -f "$CPU_MAIN" ]; then echo "  FAIL  CPU front-end missing, cannot compare"; exit 1; fi

# --- DISCOVERY GATE ---------------------------------------------------------
# A hand-maintained FLAGS list had fallen nine flags behind (tether_rank, database,
# sim, max_core, min_core, out_clusters, out_table, scaffold_mol2, ligand_dir). Eight
# of them were present in all three engines, so parity in fact held, but the test was
# not checking it at all; tether_rank meanwhile was genuinely broken on the CPU. Rather
# than trust a human to remember to add a flag to a list, every option that the CPU
# front end REGISTERS and stock Vina does NOT is discovered automatically and required
# to be present.
#
# REFERENCE BINARY. Calling it "stock Vina" was wrong and was corrected: the binary at
# $REF_V0 is revision `93cdc3d-mod`, it contains `tether.cpp`, and its --help_advanced
# lists eight tether flags (enable_tether, tether_atom, tether_file, tether_ref_x/y/z,
# tether_tolerance, tether_weight). It is an OLDER generation of this project, not
# upstream, and there is no pristine upstream copy on the machine this was developed on:
# all four copies are `-mod` and all four carry the tether source. The consequence is
# that if the reference itself carries a project flag, that flag counts as "stock" and
# escapes the discovery gate. AutoDock-Vina-v0, the same revision with the tether flags
# switched off, is the better reference and is therefore the default. The ALWAYS_PROJECT
# list below keeps the gate from depending on the reference being pristine.
#
# Both paths are machine-specific and have no default that works elsewhere. Set
# STOCK_VINA to a reference binary, or leave it unset: the layer then reports why it
# cannot compare instead of silently passing.
REF_V0=${REF_V0:-}
STOCK_BIN=${STOCK_VINA:-$REF_V0}
# Flags that count as PROJECT flags whatever the reference turns out to be:
ALWAYS_PROJECT="enable_tether tether_atom tether_file tether_ref_x tether_ref_y tether_ref_z
tether_tolerance tether_weight tether_k tether_tol tether_rank tether_reference"
if [ -x "$STOCK_BIN" ]; then
  _reg() { grep -oE '\("[a-z_0-9]+",[[:space:]]*(po::)?(value<|bool_switch)' "$1" \
           | sed -E 's/\("([a-z_0-9]+)".*/\1/' | LC_ALL=C sort -u; }
  _stock=$("$STOCK_BIN" --help_advanced 2>/dev/null | grep -oE '^ *--[a-z_0-9]+' \
           | tr -d ' -' | LC_ALL=C sort -u)
  _uncovered=""
  while IFS= read -r fl; do
    [ -n "$fl" ] || continue
    if ! in_list "$fl" "$ALWAYS_PROJECT"; then
      printf '%s\n' "$_stock" | grep -qx "$fl" && continue        # present in the reference: not a project flag
    fi
    in_list "$fl" "$FLAGS" && continue
    in_list "$fl" "$EXPECTED_CPU_ONLY" && continue
    in_list "$fl" "$EXPECTED_GPU_ONLY" && continue
    _uncovered="$_uncovered $fl"
  done <<< "$(_reg "$CPU_MAIN")"
  if [ -n "$_uncovered" ]; then
    echo "  FAIL  project flag(s) this test does not cover:$_uncovered"
    echo "        add them to FLAGS (or, with a reason, to one of the EXPECTED_* lists)."
    fail=1
  else
    echo "  discovery: every project flag in the CPU front end is covered by this test (reference: $STOCK_BIN)"
  fi
else
  echo "  SKIP  discovery gate: no reference binary -- point STOCK_VINA at one."
  gate_skipped=1
fi
echo ""

printf '  %-22s %-5s %-5s %-7s %s\n' flag CPU CUDA OpenCL note
for fl in $FLAGS; do
  c=$(has_flag "$fl" "$CPU_MAIN" && echo yes || echo "-")
  u=$([ -f "$CUDA_MAIN" ] && { has_flag "$fl" "$CUDA_MAIN" && echo yes || echo "-"; } || echo "?")
  o=$([ -f "$OPENCL_MAIN" ] && { has_flag "$fl" "$OPENCL_MAIN" && echo yes || echo "-"; } || echo "?")
  note=""
  if [ "$u" = "?" ] || [ "$o" = "?" ]; then
    note="(repo absent)"
  elif [ "$c$u$o" = "yesyesyes" ] || [ "$c$u$o" = "---" ]; then
    note=""
  elif [ "$c" = "yes" ] && [ "$u" = "-" ] && [ "$o" = "-" ]; then
    in_list "$fl" "$EXPECTED_CPU_ONLY" && note="CPU-only by design" \
      || { note="UNEXPECTED divergence"; fail=1; }
  elif [ "$c" = "-" ] && [ "$u" = "yes" ] && [ "$o" = "yes" ]; then
    in_list "$fl" "$EXPECTED_GPU_ONLY" && note="GPU-only by design" \
      || { note="UNEXPECTED divergence"; fail=1; }
  else
    note="UNEXPECTED divergence"; fail=1
  fi
  printf '  %-22s %-5s %-5s %-7s %s\n' "$fl" "$c" "$u" "$o" "$note"
done

echo ""
echo "  defaults (numeric flags present on all three):"
for fl in tether_k tether_tol tether_resolve_tol tether_ambiguity_tol dihedral_tether_k dihedral_tether_tol scaffold_min_frac; do
  dc=$(default_of "$fl" "$CPU_MAIN")
  du=$([ -f "$CUDA_MAIN" ] && default_of "$fl" "$CUDA_MAIN" || echo "?")
  do_=$([ -f "$OPENCL_MAIN" ] && default_of "$fl" "$OPENCL_MAIN" || echo "?")
  st="same"
  if [ "$du" != "?" ] && [ "$do_" != "?" ]; then
    [ "$dc" = "$du" ] && [ "$dc" = "$do_" ] || { st="MISMATCH"; fail=1; }
  else
    st="(repo absent)"
  fi
  printf '  %-22s CPU=%-7s CUDA=%-7s OpenCL=%-7s %s\n' "$fl" "${dc:-?}" "$du" "$do_" "$st"
done

echo ""
echo "  note: $ALIAS_NOTE"
echo ""
if [ $fail -eq 0 ]; then
  if [ $missing -eq 1 ]; then
    echo "  PARITY: PASS for the engines present -- one or more engine front ends absent"
  elif [ $gate_skipped -eq 1 ]; then
    echo "  PARITY: PASS -- all three engines agree on flags and defaults"
    echo "          (the discovery gate did not run; set STOCK_VINA to assert coverage too)"
  else
    echo "  PARITY: PASS -- all three engines agree on flags and defaults, coverage asserted"
  fi
else
  echo "  PARITY: FAIL -- see UNEXPECTED / MISMATCH rows"
fi
exit $fail
