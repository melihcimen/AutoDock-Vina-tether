#!/usr/bin/env python3
"""
FitDock-Vina bridge: take an externally-aligned ligand pose and refine it
with Vina's local optimizer (--local_only) starting from that pose (not
randomized -- see model.cpp get_initial_conf / fitdock-vina-bridge-feasibility
memory), tethered toward a reference set of coordinates for a rigid,
non-collinear atom triad.

Two tethering modes, both supported via the (decoupled) tether_reference_path
vs eval_reference_path arguments to bridge_refine():
  - SELF-REFERENTIAL (Part B, real FitDock use): tether_reference_path ==
    aligned_ligand_path. There is no independent ground truth to tether
    toward -- the query's true pose is exactly what's unknown -- so the
    tether holds Vina's refinement close to FitDock's own proposed pose
    while letting it relax clashes. eval_reference_path (the query's real
    deposited crystal structure, when available) is used ONLY for RMSD
    scoring, never seen by the tether.
  - SEPARATE TEMPLATE (Part A stand-in demo): tether_reference_path is a
    different, known-correct crystal file, used to validate the Vina-side
    mechanism before real FitDock access existed.

Cross-file atom matching (aligned pose vs a separate reference file) is
fundamentally unsafe with FitDock output: FitDock preserves atom count and
type composition but NOT atom order, and MOL2 atom names are non-unique
element symbols (see fitdock-recon memory). This is the reason
build_bridge_tether() always harvests coordinates fresh from whichever file
is given as the reference -- for self-referential use that file IS the
aligned pose, so there is no cross-file mismatch to begin with.

Pipeline:
  1. normalize()           -- ensure a Vina-compatible PDBQT; routes FitDock's
                               .mol2 output through fitdock_to_pdbqt()
  2. build_bridge_tether()  -- harvest Vina's atom-index->coord map for the
                               aligned pose (to pick a rigid, non-collinear
                               triad using its topology) and for the tether
                               reference (to get the coordinates those same
                               atom indices should be pulled toward)
  3. run_local_only()       -- vina --local_only --tether_file ... from the
                               aligned pose
  4. RMSD of the refined pose vs the eval reference
"""
import argparse
import itertools
import json
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pick_scaffold_tether import harvest_vina_atom_coords, file_order_depths, pick_rigid_triad, triangle_area
from run_astex_structure import obrms_rmsd


def _parse_mol2_coords(mol2_path):
    coords = []
    in_atom = False
    for line in open(mol2_path):
        if line.startswith("@<TRIPOS>ATOM"):
            in_atom = True
            continue
        if line.startswith("@<TRIPOS>"):
            in_atom = False
            continue
        if in_atom and line.strip():
            parts = line.split()
            coords.append((float(parts[2]), float(parts[3]), float(parts[4])))
    return coords


def _parse_pdbqt_coords(pdbqt_path):
    coords = []
    for line in open(pdbqt_path):
        if line.startswith("ATOM") or line.startswith("HETATM"):
            coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return coords


def fitdock_to_pdbqt(fitdock_output_path, out_pdbqt_path, coord_check_tol=0.01):
    """
    Convert a FitDock output pose (MOL2, aligned 3D coordinates) into a
    Vina-compatible PDBQT, PRESERVING FitDock's coordinates -- obabel's MOL2
    -> PDBQT conversion is a straight format/atom-typing conversion (adds the
    ROOT/BRANCH torsion tree) and does not re-generate or re-optimize 3D
    geometry, verified empirically on FitDock's own bundled example
    (o.mol2 -> PDBQT: verified the SET of atom coordinates -- not the file
    order -- is unchanged). NOTE: obabel, like FitDock itself, does NOT
    necessarily preserve atom order during this conversion (found empirically
    -- a positional atom-by-atom comparison flagged a false mismatch here even
    though every coordinate was actually present in both files, just
    reordered). So this check compares coordinates as an order-independent
    multiset (each PDBQT atom must have a close match among the MOL2 atoms,
    each MOL2 atom used at most once), not position-by-position.

    Raises if any atom's coordinates can't be matched within coord_check_tol
    Angstrom, or if the atom counts differ -- either would mean obabel
    altered the geometry/composition for this input rather than just
    reformatting it.
    """
    result = subprocess.run(["obabel", fitdock_output_path, "-O", out_pdbqt_path, "-h"],
                             capture_output=True, text=True)
    if not os.path.exists(out_pdbqt_path):
        raise RuntimeError(f"obabel failed to convert {fitdock_output_path}:\n{result.stderr}")

    mol2_coords = _parse_mol2_coords(fitdock_output_path)
    pdbqt_coords = _parse_pdbqt_coords(out_pdbqt_path)
    if len(mol2_coords) != len(pdbqt_coords):
        raise RuntimeError(
            f"obabel conversion of {fitdock_output_path} changed atom count: "
            f"{len(mol2_coords)} (MOL2) vs {len(pdbqt_coords)} (PDBQT)."
        )

    remaining = list(mol2_coords)
    unmatched = []
    for p in pdbqt_coords:
        best_i, best_d = None, None
        for i, m in enumerate(remaining):
            d = max(abs(p[0] - m[0]), abs(p[1] - m[1]), abs(p[2] - m[2]))
            if best_d is None or d < best_d:
                best_i, best_d = i, d
        if best_d is None or best_d > coord_check_tol:
            unmatched.append((p, best_d))
        else:
            remaining.pop(best_i)

    if unmatched:
        raise RuntimeError(
            f"obabel conversion of {fitdock_output_path} produced {len(unmatched)} PDBQT atom(s) "
            f"with no matching MOL2 coordinate within {coord_check_tol} A (closest: "
            f"{unmatched[0][1]:.4f} A) -- geometry was NOT preserved, do not trust this conversion."
        )
    return out_pdbqt_path


def normalize(aligned_ligand_path, workdir=None):
    """Ensures a Vina-compatible PDBQT. Routes .mol2 (FitDock's output
    format) through fitdock_to_pdbqt(); passes .pdbqt straight through
    (used by the FitDock-independent stand-in demo)."""
    if aligned_ligand_path.endswith(".pdbqt"):
        return aligned_ligand_path
    if aligned_ligand_path.endswith(".mol2"):
        workdir = workdir or os.path.dirname(aligned_ligand_path)
        os.makedirs(workdir, exist_ok=True)
        base = os.path.splitext(os.path.basename(aligned_ligand_path))[0]
        out_path = os.path.join(workdir, f"{base}_normalized.pdbqt")
        return fitdock_to_pdbqt(aligned_ligand_path, out_path)
    raise ValueError(f"{aligned_ligand_path}: unsupported format (expected .pdbqt or .mol2)")


def build_bridge_tether(vina_bin, receptor, aligned_ligand, template_ligand, center, size,
                         out_tether_path, tol=0.5, depth_threshold=1):
    """Pick a rigid, non-collinear atom triad using the ALIGNED pose's
    topology (branch depth from root), but write the tether file with
    REFERENCE coordinates taken from the TEMPLATE/crystal pose -- so the
    tether pulls the aligned pose's atoms toward where the template says
    they should be, not toward wherever the (possibly imperfect) aligned
    pose currently has them.

    Assumes aligned_ligand and template_ligand share identical PDBQT
    topology (same ROOT/BRANCH structure) so that Vina's internal atom
    index for "the same" physical atom matches between the two files --
    true by construction for our stand-in demo (same file, perturbed
    coordinates only). This assumption must be re-verified for real
    FitDock output in Part B.
    """
    size3 = (size, size, size) if not isinstance(size, (tuple, list)) else size
    depth_map = file_order_depths(aligned_ligand)
    aligned_coords = harvest_vina_atom_coords(vina_bin, receptor, aligned_ligand, center, size3)
    template_coords = harvest_vina_atom_coords(vina_bin, receptor, template_ligand, center, size3)

    triad, area, used_threshold = pick_rigid_triad(aligned_coords, depth_map, depth_threshold)

    with open(out_tether_path, "w") as f:
        f.write(f"# bridge tether: rigid triad (depth<={used_threshold}, area={area:.2f} A^2) "
                "picked on aligned pose, referenced to template/crystal coords\n")
        f.write("# columns: atom_index  x  y  z  tolerance\n")
        for vi in sorted(triad):
            x, y, z = template_coords[vi]
            f.write(f"{vi}  {x:.3f}  {y:.3f}  {z:.3f}  {tol}\n")

    return triad, area, used_threshold


def run_local_only(vina_bin, receptor, ligand, center, size, out_path, tether_file=None, tether_k=None):
    cmd = [
        vina_bin, "--receptor", receptor, "--ligand", ligand,
        "--center_x", str(center[0]), "--center_y", str(center[1]), "--center_z", str(center[2]),
        "--size_x", str(size), "--size_y", str(size), "--size_z", str(size),
        "--local_only", "--out", out_path,
    ]
    if tether_file:
        cmd += ["--tether_file", tether_file, "--tether_k", str(tether_k)]
    subprocess.run(cmd, capture_output=True, text=True)


def run_global_search(vina_bin, receptor, ligand, center, size, exhaustiveness, seed, out_path,
                       tether_file=None, tether_k=None):
    cmd = [
        vina_bin, "--receptor", receptor, "--ligand", ligand,
        "--center_x", str(center[0]), "--center_y", str(center[1]), "--center_z", str(center[2]),
        "--size_x", str(size), "--size_y", str(size), "--size_z", str(size),
        "--exhaustiveness", str(exhaustiveness), "--seed", str(seed), "--out", out_path,
    ]
    if tether_file:
        cmd += ["--tether_file", tether_file, "--tether_k", str(tether_k)]
    subprocess.run(cmd, capture_output=True, text=True)


def bridge_refine(vina_bin, receptor, aligned_ligand_path, tether_reference_path, center, size,
                   workdir, tag="bridge", tol=0.5, tether_k=10.0, use_tether=True,
                   eval_reference_path=None):
    """Runs the full bridge: normalize -> build tether -> local_only refine.

    tether_reference_path is what the tether pulls the aligned pose's atoms
    toward. For the FitDock-independent stand-in demo (Part A) this was a
    separate crystal/template file. For real FitDock output (Part B) this
    should be SELF-REFERENTIAL -- pass the SAME (normalized) aligned pose
    path here, so the tether holds refinement close to FitDock's own
    proposed pose (there is no independent ground truth to tether toward;
    the query's true pose is exactly what's unknown). See
    fitdock-recon memory for why cross-file atom matching is unsafe.

    eval_reference_path is what RMSD is scored against (e.g. the query's
    true deposited crystal structure, for validation). Defaults to
    tether_reference_path if not given (Part A behavior, where they were
    the same file). These are DELIBERATELY decoupled: the tether never sees
    the ground truth, only the RMSD scoring does.

    Returns (refined_pdbqt_path, rmsd_to_eval_reference, triad)."""
    os.makedirs(workdir, exist_ok=True)
    aligned = normalize(aligned_ligand_path, workdir=workdir)
    tether_ref = normalize(tether_reference_path, workdir=workdir)
    eval_ref = normalize(eval_reference_path, workdir=workdir) if eval_reference_path else tether_ref

    triad = None
    tether_path = None
    if use_tether:
        tether_path = os.path.join(workdir, f"{tag}_tether.tether")
        triad, area, depth_used = build_bridge_tether(
            vina_bin, receptor, aligned, tether_ref, center, size, tether_path, tol=tol,
        )

    out_path = os.path.join(workdir, f"{tag}_refined.pdbqt")
    run_local_only(vina_bin, receptor, aligned, center, size, out_path,
                    tether_file=tether_path, tether_k=tether_k if use_tether else None)

    rmsd = obrms_rmsd(eval_ref, out_path)
    return out_path, rmsd, triad


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vina", default="build/linux/release/vina")
    ap.add_argument("--receptor", required=True)
    ap.add_argument("--aligned-ligand", required=True, help="the externally-aligned starting pose (.pdbqt or .mol2)")
    ap.add_argument("--tether-reference", required=True,
                     help="what the tether pulls toward -- pass the SAME path as --aligned-ligand for "
                          "self-referential tethering against FitDock's own output (Part B), or a "
                          "separate crystal/template file (Part A stand-in demo)")
    ap.add_argument("--eval-reference",
                     help="what RMSD is scored against, e.g. true deposited crystal structure "
                          "(defaults to --tether-reference if omitted)")
    ap.add_argument("--center", nargs=3, type=float, required=True)
    ap.add_argument("--size", type=float, required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--tag", default="bridge")
    ap.add_argument("--tol", type=float, default=0.5)
    ap.add_argument("--tether-k", type=float, default=10.0)
    ap.add_argument("--no-tether", action="store_true")
    args = ap.parse_args()

    out_path, rmsd, triad = bridge_refine(
        args.vina, args.receptor, args.aligned_ligand, args.tether_reference,
        tuple(args.center), args.size, args.workdir, tag=args.tag, tol=args.tol,
        tether_k=args.tether_k, use_tether=not args.no_tether,
        eval_reference_path=args.eval_reference,
    )
    print(f"triad: {triad}")
    print(f"refined pose: {out_path}")
    print(f"RMSD to eval reference: {rmsd:.3f} A")


if __name__ == "__main__":
    main()
