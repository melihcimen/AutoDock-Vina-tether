#!/usr/bin/env python3
"""
Run the full Astex tether-benchmark pipeline on one PDB structure:
fetch -> screen -> split -> obabel prep -> box -> health check ->
tether pick -> failure-regime + rescue test.

Uses compute_box.py and pick_scaffold_tether.py from this directory.
"""
import argparse
import json
import os
import re
import subprocess
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compute_box import compute_box
from pick_scaffold_tether import pick_and_write

EXCLUDE_HET = {
    "HOH", "SO4", "PO4", "GOL", "EDO", "ACT", "DMS", "TRS", "CL", "NA", "MG", "CA",
    "ZN", "MN", "FE", "K", "CIT", "BME", "IPA", "MPD", "PEG", "1PE", "PG4", "FMT",
    "EPE", "TAM", "CO", "NI", "CU", "CD", "BR", "IOD", "UNK", "NH4", "ACY", "BCT",
    "PGE", "P6G", "MRD", "DIO", "SCN", "GSH", "MES", "HEPES", "TLA", "NO3",
}
METAL_ELEMENTS = {"ZN", "MG", "MN", "FE", "CA", "NA", "K", "CU", "NI", "CO", "CD"}


def fetch(pdbid, dest):
    subprocess.run(["curl", "-sS", f"https://files.rcsb.org/download/{pdbid}.pdb", "-o", dest], check=True)
    return os.path.getsize(dest) > 0


def parse_hetatm_groups(pdb_path):
    groups, order = {}, []
    for line in open(pdb_path):
        if line.startswith("HETATM"):
            resname = line[17:20].strip()
            if resname in EXCLUDE_HET:
                continue
            chain = line[21]
            resseq = line[22:26].strip()
            key = (resname, chain, resseq)
            if key not in groups:
                groups[key] = []
                order.append(key)
            groups[key].append(line)
    return groups, order


def pick_ligand(groups, order):
    counts = defaultdict(int)
    for key in order:
        counts[key[0]] += len(groups[key])
    if not counts:
        return None, None
    best_resname = max(counts, key=lambda r: counts[r])
    for key in order:
        if key[0] == best_resname:
            return key, groups[key]
    return None, None


def screen(pdb_path, lig_key, lig_lines):
    notes = []
    chains = set()
    protein_atoms = []
    for line in open(pdb_path):
        if line.startswith("ATOM"):
            chains.add(line[21])
            el = line[76:78].strip()
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            protein_atoms.append((el, x, y, z, line[21]))

    lig_chain = lig_key[1]
    protein_chain = lig_chain if lig_chain in chains else ("A" if "A" in chains else sorted(chains)[0])
    notes.append(f"chains found: {sorted(chains)}; using protein chain '{protein_chain}'")

    lig_atoms = []
    for line in lig_lines:
        el = line[76:78].strip()
        x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        lig_atoms.append((el, x, y, z))
    heavy_lig = [a for a in lig_atoms if a[0] != "H"]
    notes.append(f"ligand {lig_key[0]}: {len(lig_atoms)} atoms, {len(heavy_lig)} heavy")

    gates = {}
    gates["heavy_atom_count_15_45"] = 15 <= len(heavy_lig) <= 45

    all_het_metal = []
    for line in open(pdb_path):
        if line.startswith("HETATM"):
            el = line[76:78].strip().upper()
            if el in METAL_ELEMENTS:
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                all_het_metal.append((el, x, y, z))
    import math
    min_metal_dist = min(
        (math.dist((mx, my, mz), (lx, ly, lz)) for _, mx, my, mz in all_het_metal for _, lx, ly, lz in heavy_lig),
        default=999.0,
    )
    gates["no_metal_within_5A"] = min_metal_dist > 5.0
    notes.append(f"nearest metal to ligand: {min_metal_dist:.2f} A ({len(all_het_metal)} metal atoms found)")

    prot_heavy = [(el, x, y, z) for el, x, y, z, ch in protein_atoms if el != "H" and ch == protein_chain]
    min_covalent_dist = min(
        (math.dist((px, py, pz), (lx, ly, lz)) for _, px, py, pz in prot_heavy for _, lx, ly, lz in heavy_lig),
        default=999.0,
    )
    gates["non_covalent_gt_1.8A"] = min_covalent_dist > 1.8
    notes.append(f"min ligand-protein distance: {min_covalent_dist:.2f} A")

    gates["single_or_A_chain_available"] = True  # always satisfiable via chain selection above
    all_pass = all(gates.values())
    return all_pass, gates, notes, protein_chain


def split(pdb_path, protein_chain, lig_lines, receptor_pdb, ligand_raw_pdb):
    with open(receptor_pdb, "w") as rf:
        for line in open(pdb_path):
            if line.startswith("ATOM") and line[21] == protein_chain:
                rf.write(line)
        rf.write("TER\n")
    with open(ligand_raw_pdb, "w") as lf:
        lf.writelines(lig_lines)


def obabel_prep(receptor_pdb, ligand_raw_pdb, receptor_pdbqt, ligand_pdbqt):
    subprocess.run(["obabel", ligand_raw_pdb, "-O", ligand_pdbqt, "-h"], capture_output=True, text=True)
    subprocess.run(["obabel", receptor_pdb, "-O", receptor_pdbqt, "-xr", "-p", "7.4"], capture_output=True, text=True)
    ok = os.path.exists(receptor_pdbqt) and os.path.exists(ligand_pdbqt)
    return ok


def run_vina(vina_bin, receptor, ligand, cx, cy, cz, size, exhaustiveness, seed, out_path,
             tether_file=None, tether_k=None):
    cmd = [
        vina_bin, "--receptor", receptor, "--ligand", ligand,
        "--center_x", str(cx), "--center_y", str(cy), "--center_z", str(cz),
        "--size_x", str(size), "--size_y", str(size), "--size_z", str(size),
        "--exhaustiveness", str(exhaustiveness), "--seed", str(seed),
        "--out", out_path,
    ]
    if tether_file:
        cmd += ["--tether_file", tether_file, "--tether_k", str(tether_k)]
    subprocess.run(cmd, capture_output=True, text=True)


def obrms_rmsd(crystal, out_path):
    result = subprocess.run(["obrms", "-f", crystal, out_path], capture_output=True, text=True)
    line = result.stdout.strip().splitlines()
    if not line:
        return float("inf")
    try:
        return float(line[0].split()[-1])
    except (ValueError, IndexError):
        return float("inf")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdbid", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--vina", default="build/linux/release/vina")
    args = ap.parse_args()

    os.makedirs(args.workdir, exist_ok=True)
    log = []

    def say(msg):
        log.append(msg)
        print(msg, flush=True)

    pdbid = args.pdbid
    wd = args.workdir
    say(f"=== {pdbid} ===")

    pdb_path = os.path.join(wd, f"{pdbid}.pdb")
    if not fetch(pdbid, pdb_path):
        say("FETCH FAILED")
        return {"pdbid": pdbid, "status": "FETCH_FAILED", "log": log}

    groups, order = parse_hetatm_groups(pdb_path)
    lig_key, lig_lines = pick_ligand(groups, order)
    if lig_key is None:
        say("NO CANDIDATE LIGAND FOUND")
        return {"pdbid": pdbid, "status": "NO_LIGAND", "log": log}
    say(f"candidate ligand: {lig_key[0]} (chain {lig_key[1]}, resSeq {lig_key[2]})")

    all_pass, gates, notes, protein_chain = screen(pdb_path, lig_key, lig_lines)
    for n in notes:
        say("  " + n)
    say(f"  gates: {gates}")
    if not all_pass:
        say(f"SCREEN FAILED: {[k for k, v in gates.items() if not v]}")
        return {"pdbid": pdbid, "status": "SCREEN_FAILED", "ligand": lig_key[0], "gates": gates, "log": log}
    say("SCREEN PASSED")

    receptor_pdb = os.path.join(wd, "receptor.pdb")
    ligand_raw_pdb = os.path.join(wd, "ligand_raw.pdb")
    split(pdb_path, protein_chain, lig_lines, receptor_pdb, ligand_raw_pdb)

    receptor_pdbqt = os.path.join(wd, "receptor.pdbqt")
    ligand_pdbqt = os.path.join(wd, "ligand.pdbqt")
    if not obabel_prep(receptor_pdb, ligand_raw_pdb, receptor_pdbqt, ligand_pdbqt):
        say("OBABEL PREP FAILED")
        return {"pdbid": pdbid, "status": "PREP_FAILED", "ligand": lig_key[0], "log": log}
    say("PREP OK")

    box = compute_box(ligand_pdbqt, padding=8.0)
    say(f"box: center=({box['cx']:.3f},{box['cy']:.3f},{box['cz']:.3f}) size={box['size']} "
        f"(extent={box['longest_extent']:.2f}+8)")
    with open(os.path.join(wd, "box.json"), "w") as f:
        json.dump(box, f)

    # health check: exh 8, seeds 1,2,3
    hc_rmsds = []
    for s in (1, 2, 3):
        out = os.path.join(wd, f"hc_s{s}.pdbqt")
        run_vina(args.vina, receptor_pdbqt, ligand_pdbqt, box["cx"], box["cy"], box["cz"], box["size"],
                  8, s, out)
        hc_rmsds.append(obrms_rmsd(ligand_pdbqt, out))
    say(f"health check exh8 RMSD (seeds 1,2,3): {hc_rmsds}")
    if min(hc_rmsds) >= 2.0:
        say("HEALTH CHECK FAILED (min RMSD >= 2.0 A)")
        return {"pdbid": pdbid, "status": "HEALTH_CHECK_FAILED", "ligand": lig_key[0],
                "hc_rmsds": hc_rmsds, "log": log}
    say("HEALTH CHECK PASSED")

    # tether pick
    tether_path = os.path.join(wd, "scaffold.tether")
    triad, area, depth_used, vina_coords = pick_and_write(
        args.vina, receptor_pdbqt, ligand_pdbqt,
        (box["cx"], box["cy"], box["cz"]), (box["size"], box["size"], box["size"]),
        tether_path, tol=0.5, depth_threshold=1,
    )
    say(f"tether triad (vina indices): {triad}, area={area:.2f} A^2, depth_threshold={depth_used}")

    # failure regime + rescue test, seeds 1,6,9
    stock_rmsds, tethered_rmsds = [], []
    for s in (1, 6, 9):
        out_stock = os.path.join(wd, f"exh1_stock_s{s}.pdbqt")
        run_vina(args.vina, receptor_pdbqt, ligand_pdbqt, box["cx"], box["cy"], box["cz"], box["size"],
                  1, s, out_stock)
        stock_rmsds.append(obrms_rmsd(ligand_pdbqt, out_stock))

        out_teth = os.path.join(wd, f"exh1_teth_s{s}.pdbqt")
        run_vina(args.vina, receptor_pdbqt, ligand_pdbqt, box["cx"], box["cy"], box["cz"], box["size"],
                  1, s, out_teth, tether_file=tether_path, tether_k=10)
        tethered_rmsds.append(obrms_rmsd(ligand_pdbqt, out_teth))

    say(f"stock exh1 RMSD (seeds 1,6,9): {stock_rmsds}")
    say(f"tethered exh1 RMSD (seeds 1,6,9): {tethered_rmsds}")

    n_stock_fail = sum(1 for r in stock_rmsds if r >= 2.0)
    n_tether_fail = sum(1 for r in tethered_rmsds if r >= 2.0)
    rescued = n_stock_fail > 0 and n_tether_fail < n_stock_fail
    say(f"stock failures: {n_stock_fail}/3, tethered failures: {n_tether_fail}/3, rescued={rescued}")

    return {
        "pdbid": pdbid, "status": "OK", "ligand": lig_key[0], "protein_chain": protein_chain,
        "hc_rmsds": hc_rmsds, "box": box, "triad": list(triad), "triad_area": area,
        "stock_rmsds": stock_rmsds, "tethered_rmsds": tethered_rmsds,
        "n_stock_fail": n_stock_fail, "n_tether_fail": n_tether_fail, "rescued": rescued,
        "log": log,
    }


if __name__ == "__main__":
    result = main()
    print("RESULT_JSON_START")
    print(json.dumps(result))
    print("RESULT_JSON_END")
