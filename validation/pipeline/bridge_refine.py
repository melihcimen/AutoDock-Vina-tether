#!/usr/bin/env python3
"""
FitDock-Vina bridge: take an externally-aligned ligand pose (in our current
FitDock-independent tests, a perturbed crystal pose standing in for a real
FitDock alignment), tether a rigid non-collinear atom triad toward the
TEMPLATE's (crystal/reference) coordinates, and refine with Vina's local
optimizer (--local_only) starting from the aligned pose (not randomized --
see validation/pipeline/fitdock-vina-bridge-feasibility memory / model.cpp
get_initial_conf).

Pipeline:
  1. normalize()       -- ensure the aligned pose is a Vina-compatible PDBQT
                           (currently a pass-through for our stand-in demo,
                           since make_aligned_standin.py already preserves a
                           valid PDBQT; real FitDock output would go through
                           fitdock_to_pdbqt() first, see stub below)
  2. build_bridge_tether() -- harvest Vina's atom-index->coord map for BOTH
                           the aligned pose (to pick a rigid, non-collinear
                           triad using its topology) and the template/
                           reference pose (to get the REFERENCE coordinates
                           those same atom indices should be pulled toward
                           -- not the aligned pose's own, possibly-imperfect,
                           coordinates)
  3. run_local_only() -- vina --local_only --tether_file ... from the
                           aligned pose
  4. RMSD of the refined pose vs the reference/crystal pose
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


def fitdock_to_pdbqt(fitdock_output_path, out_pdbqt_path):
    """
    STUB -- Part B. Convert a real FitDock output pose (format TBD -- likely
    SDF/MOL2/PDB with aligned 3D coordinates) into a Vina-compatible PDBQT,
    PRESERVING FitDock's coordinates (only atom typing / torsion-tree
    annotation should change, not the geometry FitDock produced).

    TODO(Part B): bind to the real FitDock output format once inspected.
    Expected implementation sketch:
        obabel <fitdock_output_path> -O <out_pdbqt_path> -h
    with a follow-up check that the written PDBQT's coordinates match the
    input file's coordinates (obabel format conversion should preserve 3D
    coordinates, not re-generate/re-optimize them -- verify this holds for
    FitDock's actual output format before trusting it, since some obabel
    conversions do run their own geometry cleanup).
    """
    raise NotImplementedError(
        "fitdock_to_pdbqt: not yet bound to a real FitDock output format (Part B)."
    )


def normalize(aligned_ligand_path):
    """Pass-through for PDBQT inputs (our stand-in demo). Real FitDock
    integration would call fitdock_to_pdbqt() here if the input isn't
    already a Vina-compatible PDBQT."""
    if not aligned_ligand_path.endswith(".pdbqt"):
        raise ValueError(
            f"{aligned_ligand_path} is not a .pdbqt file -- route it through "
            "fitdock_to_pdbqt() first (Part B, not yet implemented)."
        )
    return aligned_ligand_path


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


def bridge_refine(vina_bin, receptor, aligned_ligand_path, template_ligand_path, center, size,
                   workdir, tag="bridge", tol=0.5, tether_k=10.0, use_tether=True):
    """Runs the full bridge: normalize -> build tether (vs template) ->
    local_only refine. Returns (refined_pdbqt_path, rmsd_to_template, triad)."""
    os.makedirs(workdir, exist_ok=True)
    aligned = normalize(aligned_ligand_path)

    triad = None
    tether_path = None
    if use_tether:
        tether_path = os.path.join(workdir, f"{tag}_tether.tether")
        triad, area, depth_used = build_bridge_tether(
            vina_bin, receptor, aligned, template_ligand_path, center, size, tether_path, tol=tol,
        )

    out_path = os.path.join(workdir, f"{tag}_refined.pdbqt")
    run_local_only(vina_bin, receptor, aligned, center, size, out_path,
                    tether_file=tether_path, tether_k=tether_k if use_tether else None)

    rmsd = obrms_rmsd(template_ligand_path, out_path)
    return out_path, rmsd, triad


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vina", default="build/linux/release/vina")
    ap.add_argument("--receptor", required=True)
    ap.add_argument("--aligned-ligand", required=True, help="the externally-aligned starting pose")
    ap.add_argument("--template-ligand", required=True, help="the reference/crystal pose (tether target + RMSD reference)")
    ap.add_argument("--center", nargs=3, type=float, required=True)
    ap.add_argument("--size", type=float, required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--tag", default="bridge")
    ap.add_argument("--tol", type=float, default=0.5)
    ap.add_argument("--tether-k", type=float, default=10.0)
    ap.add_argument("--no-tether", action="store_true")
    args = ap.parse_args()

    out_path, rmsd, triad = bridge_refine(
        args.vina, args.receptor, args.aligned_ligand, args.template_ligand,
        tuple(args.center), args.size, args.workdir, tag=args.tag, tol=args.tol,
        tether_k=args.tether_k, use_tether=not args.no_tether,
    )
    print(f"triad: {triad}")
    print(f"refined pose: {out_path}")
    print(f"RMSD to template: {rmsd:.3f} A")


if __name__ == "__main__":
    main()
