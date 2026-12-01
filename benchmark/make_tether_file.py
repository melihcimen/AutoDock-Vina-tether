#!/usr/bin/env python3
"""Write a correct --tether_file, by asking the engine for its own atom numbering.

WHY THIS SCRIPT EXISTS

`--tether_file` takes lines of `atom x y z tol`, where `atom` is an index into the
engine's MOVABLE ATOM array. That array is NOT the order of ATOM records in the PDBQT
file. `parse_pdbqt.cpp::postprocess_branch()` inserts atoms in torsion-tree traversal
order and handles each branch's immobile atom separately, so the model's numbering is a
permutation of the file's. Measured on one 27-atom ligand: mol2 positions 4 and 7 land
elsewhere in the model.

Preparing a tether file from PDBQT line numbers therefore anchors the WRONG ATOMS, and
nothing reports it. Any index inside the range is accepted, the restraint is applied to
whatever atom happens to sit at that index, and the run completes normally with a
silently wrong answer. This is the most dangerous way to use the feature.

The fix is not to guess the permutation. The engine prints its own mapping: given a
tether file, it logs one line per entry of the form

    Tether added: atom <i> at current coords (x, y, z) tethered to reference (...)

so a probe run that lists every index with a dummy reference returns the full
index-to-coordinate map for that exact ligand file. This script does that, then matches
each anchor to its atom by coordinate, which is exact because the PDBQT was generated
from the aligned mol2 and heavy-atom coordinates are preserved.

It refuses rather than guess. If any anchor fails to land on exactly one atom, nothing
is written and the reason is printed.

USAGE

  make_tether_file.py --vina <vina> --receptor <receptor.pdbqt> --ligand <lig.pdbqt> \
                      --aligned <aligned.mol2> --match <id_match.txt> \
                      --tol 0.5 --out <id_tether.txt>

`<id>_match.txt` is written by `vina --prepare_tether`. It carries, per anchor, the
analog's own mol2 atom index and the reference coordinate.
"""
import argparse, math, os, re, subprocess, sys, tempfile

COORD_TOL = 0.02   # A; mol2 keeps 4 decimals, pdbqt 3, and the conversion preserves them
PROBE_RX = re.compile(r"atom (\d+) at current coords \(([-\d.,\s]+)\)")


def mol2_atoms(path):
    """0-based index in mol2 file order -> (x, y, z)"""
    out, inside, i = {}, False, 0
    for line in open(path):
        if line.startswith("@<TRIPOS>ATOM"):
            inside = True
            continue
        if line.startswith("@<TRIPOS>"):
            if inside:
                break
            continue
        if inside:
            f = line.split()
            if len(f) >= 5:
                out[i] = (float(f[2]), float(f[3]), float(f[4]))
                i += 1
    return out


def pdbqt_atom_count(path):
    return sum(1 for ln in open(path) if ln.startswith(("ATOM", "HETATM")))


def probe(vina, receptor, ligand, workdir):
    """Ask the engine for its movable-atom numbering: index -> (x, y, z)"""
    probe_file = os.path.join(workdir, "probe.txt")
    n = pdbqt_atom_count(ligand)
    with open(probe_file, "w") as fh:
        for i in range(n):
            fh.write("%d 0.0 0.0 0.0 0.5\n" % i)
    log = os.path.join(workdir, "probe.log")
    with open(log, "w") as fh:
        subprocess.run([vina, "--receptor", receptor, "--ligand", ligand,
                        "--tether_file", probe_file, "--tether_k", "0",
                        "--score_only", "--autobox"],
                       stdout=fh, stderr=subprocess.STDOUT)
    mapping = {}
    for line in open(log, errors="replace"):
        m = PROBE_RX.search(line)
        if m:
            mapping[int(m.group(1))] = tuple(float(x) for x in m.group(2).split(","))
    return mapping, n


def main():
    ap = argparse.ArgumentParser()
    for a in ("--vina", "--receptor", "--ligand", "--aligned", "--match", "--out"):
        ap.add_argument(a, required=True)
    ap.add_argument("--tol", default="0.5")
    args = ap.parse_args()

    atoms = mol2_atoms(args.aligned)
    workdir = tempfile.mkdtemp()
    mapping, n = probe(args.vina, args.receptor, args.ligand, workdir)
    if not mapping:
        print("REFUSED: the probe run returned no mapping lines. Check that the engine "
              "supports --tether_file and that the receptor and ligand parse.")
        return 2
    if len(mapping) != n:
        print("REFUSED: the probe mapped %d of %d atoms. Partial mappings are not used."
              % (len(mapping), n))
        return 3

    rows = []
    used = set()
    for line in open(args.match):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        mol2_index = int(f[1])
        ref = (float(f[2]), float(f[3]), float(f[4]))
        if mol2_index not in atoms:
            print("REFUSED: mol2 atom index %d is not in %s" % (mol2_index, args.aligned))
            return 4
        here = atoms[mol2_index]
        near = sorted((math.dist(here, xyz), idx) for idx, xyz in mapping.items())
        if near[0][0] > COORD_TOL:
            print("REFUSED: mol2 atom %d at (%.3f, %.3f, %.3f) was not found in the "
                  "engine's mapping; nearest is %.4f A away, tolerance %.2f A."
                  % (mol2_index, here[0], here[1], here[2], near[0][0], COORD_TOL))
            return 5
        if len(near) > 1 and near[1][0] <= COORD_TOL:
            print("REFUSED: two engine atoms sit on mol2 atom %d (%.4f and %.4f A). "
                  "The mapping is not unique." % (mol2_index, near[0][0], near[1][0]))
            return 6
        idx = near[0][1]
        if idx in used:
            print("REFUSED: engine atom %d was already assigned to another anchor." % idx)
            return 7
        used.add(idx)
        rows.append((idx, ref))

    if not rows:
        print("REFUSED: %s contained no anchors." % args.match)
        return 8

    with open(args.out, "w") as fh:
        fh.write("# atom x y z tol\n")
        fh.write("# indices are the ENGINE's movable-atom numbering, obtained from a probe\n")
        fh.write("# run; they are not PDBQT line numbers. Generated by make_tether_file.py.\n")
        for idx, ref in rows:
            fh.write("%d %.3f %.3f %.3f %s\n" % (idx, ref[0], ref[1], ref[2], args.tol))
    print("wrote %d anchors -> %s" % (len(rows), args.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
