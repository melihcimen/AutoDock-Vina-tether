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
#   CUDA_REPO    default /home/melih/Vina-CUDA/Vina-CUDA_v1.1
#   OPENCL_REPO  default /home/melih/Vina-GPU-2.1/AutoDock-Vina-GPU-2.1
# ============================================================================
set -u

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/.." && pwd)
CPU_MAIN=$ROOT/src/main/main.cpp
CUDA_MAIN=${CUDA_REPO:-/home/melih/Vina-CUDA/Vina-CUDA_v1.1}/main/main.cpp
OPENCL_MAIN=${OPENCL_REPO:-/home/melih/Vina-GPU-2.1/AutoDock-Vina-GPU-2.1}/main/main.cpp

# Flags the project added. Engine-specific-by-design entries are listed in
# EXPECTED_CPU_ONLY / EXPECTED_GPU_ONLY and are reported as INFO, not failure.
FLAGS="tether_atom tether_x tether_y tether_z tether_k tether_tol tether_file
tether_reference tether_resolve_tol dihedral_tether_file dihedral_tether_k
dihedral_tether_tol prepare_tether scaffold_smarts scaffold_strict prepare_batch
cluster_ligands cluster_strict rigid_core core_dir out_dir out_ligand out_ref
ref ref_dir analog analogs screen batch dihedral_tether_dir ligand_directory"

EXPECTED_CPU_ONLY="tether_atom tether_x tether_y tether_z screen batch dihedral_tether_dir"
EXPECTED_GPU_ONLY="ligand_directory"

in_list() { case " $2 " in *" $1 "*) return 0;; *) return 1;; esac; }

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
for fl in tether_k tether_tol tether_resolve_tol dihedral_tether_k dihedral_tether_tol; do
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
if [ $fail -eq 0 ]; then
  if [ $missing -eq 1 ]; then
    echo "  PARITY: PASS (for the engines present; one or more repos absent)"
  else
    echo "  PARITY: PASS -- all three engines agree on flags and defaults"
  fi
else
  echo "  PARITY: FAIL -- see UNEXPECTED / MISMATCH rows"
fi
exit $fail
