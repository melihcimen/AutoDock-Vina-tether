#!/usr/bin/env python3
"""
Generate a FitDock-independent stand-in for "an imperfect but in-basin
template alignment", by perturbing a crystal ligand PDBQT with:
  - a small global rigid-body rotation + translation, and
  - 1-2 torsion rotations (rotating a rotatable-bond subtree around its
    bond axis), not just a rigid shift.

This makes recovery non-trivial: a pure rigid translation can be reversed by
a rigid-body BFGS step almost independent of the torsions, but perturbing
torsions forces the optimizer to actually re-relax internal degrees of
freedom, which is closer to what a real (imperfect) alignment error looks
like.

Used to validate the FitDock-Vina bridge mechanism (see
validation/pipeline/bridge_refine.py) without needing real FitDock output.
"""
import argparse
import random
import re

import numpy as np


def parse_ligand(path):
    """Returns (lines, serial_to_index, coords[Nx3], branches),
    where branches is a list of (axis_i_serial, axis_j_serial, atom_indices)."""
    lines = open(path).readlines()
    serial_to_index = {}
    coords = []
    idx = 0
    for line in lines:
        if line.startswith("ATOM") or line.startswith("HETATM"):
            serial = int(line[6:11])
            serial_to_index[serial] = idx
            coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            idx += 1
    coords = np.array(coords)

    branches = []
    stack = []  # each: [axis_i, axis_j, atom_indices]
    idx = 0
    for line in lines:
        if line.startswith("BRANCH"):
            i, j = map(int, re.findall(r"\d+", line))
            stack.append([i, j, []])
        elif line.startswith("ENDBRANCH"):
            frame = stack.pop()
            branches.append(tuple(frame))
        elif line.startswith("ATOM") or line.startswith("HETATM"):
            for frame in stack:
                frame[2].append(idx)
            idx += 1
    return lines, serial_to_index, coords, branches


def rotate_points(points, axis, angle_rad, pivot):
    axis = axis / np.linalg.norm(axis)
    pts = points - pivot
    cos_t, sin_t = np.cos(angle_rad), np.sin(angle_rad)
    rotated = (
        pts * cos_t
        + np.cross(axis, pts) * sin_t
        + np.outer(pts @ axis, axis) * (1 - cos_t)
    )
    return rotated + pivot


def perturb(path, out_path, seed=1, translation_mag=1.0, rotation_deg=8.0,
            n_torsions=2, torsion_deg=20.0, min_branch_size=3):
    rng = random.Random(seed)
    np_rng = np.random.RandomState(seed)

    lines, serial_to_index, coords, branches = parse_ligand(path)
    coords = coords.copy()

    # 1-2 torsion perturbations: rotate a rotatable-bond subtree around its
    # bond axis. Skip tiny branches (e.g. single terminal H) so the
    # perturbation is structurally meaningful.
    candidates = [b for b in branches if len(b[2]) >= min_branch_size]
    rng.shuffle(candidates)
    chosen = candidates[:n_torsions]
    for axis_i_serial, axis_j_serial, atom_indices in chosen:
        i_idx = serial_to_index[axis_i_serial]
        j_idx = serial_to_index[axis_j_serial]
        axis_vec = coords[j_idx] - coords[i_idx]
        pivot = coords[j_idx]
        angle = np.radians(rng.uniform(-torsion_deg, torsion_deg))
        sub = np.array(atom_indices)
        coords[sub] = rotate_points(coords[sub], axis_vec, angle, pivot)

    # Small global rigid-body rotation (around a random axis through the
    # centroid) + translation (random direction, fixed magnitude).
    centroid = coords.mean(axis=0)
    rand_axis = np_rng.normal(size=3)
    rand_axis /= np.linalg.norm(rand_axis)
    rot_angle = np.radians(rotation_deg)
    coords = rotate_points(coords, rand_axis, rot_angle, centroid)

    trans_dir = np_rng.normal(size=3)
    trans_dir /= np.linalg.norm(trans_dir)
    coords = coords + trans_dir * translation_mag

    # Write out, replacing only the coordinate columns.
    out_lines = []
    idx = 0
    for line in lines:
        if line.startswith("ATOM") or line.startswith("HETATM"):
            x, y, z = coords[idx]
            line = line[:30] + f"{x:8.3f}{y:8.3f}{z:8.3f}" + line[54:]
            idx += 1
        out_lines.append(line)

    with open(out_path, "w") as f:
        f.writelines(out_lines)

    return {
        "n_torsions_perturbed": len(chosen),
        "torsion_branches": [(b[0], b[1], len(b[2])) for b in chosen],
        "translation_mag": translation_mag,
        "rotation_deg": rotation_deg,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ligand", required=True, help="crystal ligand PDBQT to perturb")
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--translation", type=float, default=1.0, help="translation magnitude (Angstrom)")
    ap.add_argument("--rotation", type=float, default=8.0, help="global rotation (degrees)")
    ap.add_argument("--n-torsions", type=int, default=2)
    ap.add_argument("--torsion-deg", type=float, default=20.0)
    args = ap.parse_args()

    info = perturb(args.ligand, args.out, seed=args.seed, translation_mag=args.translation,
                    rotation_deg=args.rotation, n_torsions=args.n_torsions, torsion_deg=args.torsion_deg)
    print(f"wrote {args.out}")
    print(f"  perturbed {info['n_torsions_perturbed']} torsions: {info['torsion_branches']}")
    print(f"  global: translation={info['translation_mag']} A, rotation={info['rotation_deg']} deg")


if __name__ == "__main__":
    main()
