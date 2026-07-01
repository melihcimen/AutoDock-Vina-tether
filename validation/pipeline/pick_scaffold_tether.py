#!/usr/bin/env python3
"""
Build a rigid, non-collinear 3-atom scaffold tether file using VINA'S internal
atom indices, not PDBQT file order.

Why this matters: OpenBabel's PDBQT ATOM line order is NOT guaranteed to match
Vina's internal --tether_atom index. Confirmed on 1t46: 27 of 39 atoms were
permuted between the two orderings. Building a tether file from file-order
coordinates silently tethers the WRONG physical atoms, producing a deterministic
trap (stuck anchors, strained positive affinity) that looks like a tether or
geometry failure but is really an indexing bug. 1iep escaped this only because
its ADFR/MGLTools-prepared PDBQT happened to match Vina's internal order.

The fix implemented here: harvest the authoritative vina_index -> coordinate
map by running a single fast `--score_only` pass with a k=0 dummy tether on
every movable atom, and parsing the "Tether added: atom N at current coords
(x, y, z)" lines Vina prints for each restraint (this happens at tether-add
time, before any search, so --score_only is enough and it is fast). All
subsequent atom selection and tether-file writing use ONLY these harvested
Vina indices and coordinates.

Rigid-triad selection: prefer atoms with few rotatable bonds from the ligand's
ROOT (PDBQT branch-nesting depth <= depth_threshold), then pick the 3 such
atoms with the largest triangle area (non-collinearity) among that pool. Depth
is used rather than raw distance because a distal-but-locally-planar atom can
still be several rotatable bonds away and get trapped in the wrong rotamer
during search (this happened with a depth-4 atom on 1iep, see
validation/multiatom_scaffold_results.md) -- capping the pool to low-depth
atoms keeps the anchors mutually rigid even if the resulting triangle is a
bit smaller than the theoretical maximum across the whole molecule.
"""
import argparse
import itertools
import os
import re
import subprocess
import tempfile

import numpy as np


def count_movable_atoms(ligand_pdbqt):
    return sum(1 for line in open(ligand_pdbqt) if line.startswith("ATOM"))


def file_order_depths(ligand_pdbqt):
    """Map each FILE-order atom's coordinate -> branch-nesting depth (rotatable
    bonds from root). Coordinates are rounded to PDBQT's 3-decimal precision
    so they can be matched against Vina-harvested coordinates below."""
    depth = 0
    coord_to_depth = {}
    for line in open(ligand_pdbqt):
        if line.startswith("BRANCH"):
            depth += 1
        elif line.startswith("ENDBRANCH"):
            depth -= 1
        elif line.startswith("ATOM"):
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            coord_to_depth[(round(x, 3), round(y, 3), round(z, 3))] = depth
    return coord_to_depth


def harvest_vina_atom_coords(vina_bin, receptor, ligand, center, size):
    """Authoritative vina_index -> (x, y, z) map, harvested from Vina itself."""
    n = count_movable_atoms(ligand)
    dummy_lines = "\n".join(f"{i} 0 0 0 0.5" for i in range(n))

    fd, dummy_path = tempfile.mkstemp(suffix=".tether")
    try:
        with os.fdopen(fd, "w") as f:
            f.write(dummy_lines)

        cmd = [
            vina_bin,
            "--receptor", receptor,
            "--ligand", ligand,
            "--center_x", str(center[0]), "--center_y", str(center[1]), "--center_z", str(center[2]),
            "--size_x", str(size[0]), "--size_y", str(size[1]), "--size_z", str(size[2]),
            "--tether_file", dummy_path,
            "--tether_k", "0",
            "--score_only",
        ]
        result = subprocess.run(cmd, capture_output=True, text=True)
    finally:
        os.unlink(dummy_path)

    coords = {}
    pat = re.compile(r"Tether added: atom (\d+) at current coords \(([-\d.]+), ([-\d.]+), ([-\d.]+)\)")
    for line in result.stdout.splitlines():
        m = pat.search(line)
        if m:
            coords[int(m.group(1))] = (float(m.group(2)), float(m.group(3)), float(m.group(4)))

    if len(coords) != n:
        raise RuntimeError(
            f"harvested {len(coords)} atoms, expected {n} movable atoms.\n"
            f"vina stdout:\n{result.stdout}\nvina stderr:\n{result.stderr}"
        )
    return coords


def triangle_area(p, q, r):
    p, q, r = np.array(p), np.array(q), np.array(r)
    return 0.5 * np.linalg.norm(np.cross(q - p, r - p))


def pick_rigid_triad(vina_coords, depth_map, depth_threshold=1):
    """Pool = Vina indices whose branch depth <= depth_threshold (rigid, close
    to root). Among that pool, pick the triad with the largest triangle area
    (most non-collinear). Widens the depth threshold automatically if the pool
    is smaller than 3 atoms."""

    def depth_of(vi):
        c = vina_coords[vi]
        key = (round(c[0], 3), round(c[1], 3), round(c[2], 3))
        return depth_map.get(key, 99)

    threshold = depth_threshold
    pool = [vi for vi in vina_coords if depth_of(vi) <= threshold]
    while len(pool) < 3 and threshold < 6:
        threshold += 1
        pool = [vi for vi in vina_coords if depth_of(vi) <= threshold]
    if len(pool) < 3:
        raise RuntimeError("could not find 3 candidate atoms even at depth_threshold=6")

    best_triad, best_area = None, -1.0
    for triad in itertools.combinations(pool, 3):
        a = triangle_area(vina_coords[triad[0]], vina_coords[triad[1]], vina_coords[triad[2]])
        if a > best_area:
            best_area, best_triad = a, triad
    return best_triad, best_area, threshold


def write_tether_file(path, triad, vina_coords, tol, comment):
    with open(path, "w") as f:
        f.write(f"# {comment}\n")
        f.write("# columns: atom_index  x  y  z  tolerance  (Vina internal index; k is global via --tether_k)\n")
        for vi in sorted(triad):
            x, y, z = vina_coords[vi]
            f.write(f"{vi}  {x:.3f}  {y:.3f}  {z:.3f}  {tol}\n")


def pick_and_write(vina_bin, receptor, ligand, center, size, out_path, tol=0.5, depth_threshold=1):
    depth_map = file_order_depths(ligand)
    vina_coords = harvest_vina_atom_coords(vina_bin, receptor, ligand, center, size)
    triad, area, used_threshold = pick_rigid_triad(vina_coords, depth_map, depth_threshold)
    write_tether_file(
        out_path, triad, vina_coords, tol,
        comment=f"auto-picked rigid triad (depth<={used_threshold}, area={area:.2f} A^2), Vina indices",
    )
    return triad, area, used_threshold, vina_coords


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vina", required=True, help="path to the vina binary")
    ap.add_argument("--receptor", required=True)
    ap.add_argument("--ligand", required=True)
    ap.add_argument("--center", nargs=3, type=float, required=True, metavar=("CX", "CY", "CZ"))
    ap.add_argument("--size", nargs=3, type=float, required=True, metavar=("SX", "SY", "SZ"))
    ap.add_argument("--out", required=True, help="output tether file path")
    ap.add_argument("--tol", type=float, default=0.5)
    ap.add_argument("--depth-threshold", type=int, default=1,
                     help="max branch-nesting depth (rotatable bonds from root) for the candidate pool")
    args = ap.parse_args()

    triad, area, used_threshold, vina_coords = pick_and_write(
        args.vina, args.receptor, args.ligand, args.center, args.size,
        args.out, args.tol, args.depth_threshold,
    )

    print(f"Picked triad (Vina indices): {triad}")
    print(f"Triangle area: {area:.2f} A^2  (depth threshold used: {used_threshold})")
    for vi in sorted(triad):
        print(f"  vina atom {vi}: {vina_coords[vi]}")
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
