#!/usr/bin/env python3
"""
Compute a standardized docking box from a ligand PDBQT.

Rule (validated on 1iep and 1t46, see validation/box_heuristic_results.md):
cubic box, side = ligand's longest Cartesian extent + 8 Angstrom padding,
centered on the ligand's bounding-box centroid.

A sweep of padding in {5,6,7,8} Angstrom found padding=8 is the only value
that robustly passes the exh-8 health check (stock Vina redock <2 A) on BOTH
test structures -- padding 6 and 7 unexpectedly FAILED health check on 1t46
(some exh-8 seeds landed at 7-13 A even with full search), showing box-size
sensitivity is not monotonic. This is why the per-structure health check must
always be the final authority, even with this validated default padding: if a
new structure fails health check at padding=8, do not assume a nearby padding
is safer without testing -- drop or investigate the structure instead.
"""
import argparse
import json


def ligand_extent_and_centroid(ligand_pdbqt):
    xs, ys, zs = [], [], []
    for line in open(ligand_pdbqt):
        if line.startswith("ATOM"):
            xs.append(float(line[30:38]))
            ys.append(float(line[38:46]))
            zs.append(float(line[46:54]))
    cx, cy, cz = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2, (min(zs) + max(zs)) / 2
    ex, ey, ez = max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs)
    return (cx, cy, cz), max(ex, ey, ez)


def compute_box(ligand_pdbqt, padding=8.0):
    (cx, cy, cz), longest_extent = ligand_extent_and_centroid(ligand_pdbqt)
    size = round(longest_extent + padding, 1)
    return {"cx": cx, "cy": cy, "cz": cz, "size": size, "longest_extent": longest_extent, "padding": padding}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ligand", required=True)
    ap.add_argument("--padding", type=float, default=8.0)
    ap.add_argument("--out", help="optional path to write the box as JSON")
    args = ap.parse_args()

    box = compute_box(args.ligand, args.padding)
    print(f"center: {box['cx']:.3f} {box['cy']:.3f} {box['cz']:.3f}")
    print(f"cubic size: {box['size']}  (longest ligand extent {box['longest_extent']:.3f} + padding {box['padding']})")

    if args.out:
        with open(args.out, "w") as f:
            json.dump(box, f)
        print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
