"""Run small merge checks. Do not use their timings or poses as benchmark results."""

import itertools
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile


TEST = Path(__file__).resolve().parent
ROOT = TEST.parent
CUDA_REPO = Path(os.environ.get("CUDA_REPO", ROOT.parent / "Vina-CUDA/Vina-CUDA_v1.1")).resolve()
OPENCL_REPO = Path(os.environ.get("OPENCL_REPO", ROOT.parent / "Vina-GPU-2.1/AutoDock-Vina-GPU-2.1")).resolve()
ENGINES = {
    "CPU": Path(os.environ.get("VINA", ROOT / "build/linux/release/vina")).resolve(),
    "CUDA": Path(os.environ.get("CUDA_BIN", CUDA_REPO / "Vina-GPU-2-1-CUDA")).resolve(),
    "OpenCL": Path(os.environ.get("OPENCL_BIN", OPENCL_REPO / "AutoDock-Vina-GPU-2-1")).resolve(),
}
STOCK = Path(os.environ.get("STOCK_VINA", "$HOME/OldAuto/AutoDock-Vina/build/linux/release/vina")).resolve()
FIXTURES = ROOT / "example/python_scripting"
RECEPTOR = FIXTURES / "1iep_receptor.pdbqt"
LIGAND = FIXTURES / "1iep_ligand.pdbqt"
BOX = (15.190, 53.903, 16.917, 20.0)


class MissingInput(Exception):
    pass


def require_file(path, executable=False):
    if not path.is_file() or not os.access(path, os.X_OK if executable else os.R_OK):
        kind = "executable" if executable else "readable file"
        raise MissingInput(f"missing {kind}: {path}")


def run_check(label, check, *args):
    try:
        detail = check(*args)
    except MissingInput as error:
        print(f"SKIP {label}: {error}", flush=True)
        return "SKIP"
    except (RuntimeError, OSError, ValueError, KeyError, subprocess.TimeoutExpired) as error:
        print(f"FAIL {label}: {error}", flush=True)
        return "FAIL"
    print(f"PASS {label}: {detail}", flush=True)
    return "PASS"


def invoke(binary, work, args):
    require_file(binary, executable=True)
    env = dict(os.environ, TMPDIR=str(work), XDG_CACHE_HOME=str(work / "cache"),
               CUDA_CACHE_PATH=str(work / "cache"), __GL_SHADER_DISK_CACHE_PATH=str(work / "cache"))
    (work / "cache").mkdir(exist_ok=True)
    return subprocess.run([str(binary), *map(str, args)], cwd=work, env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, errors="replace", timeout=120)


def box_args(box):
    x, y, z, size = box
    return ["--center_x", x, "--center_y", y, "--center_z", z,
            "--size_x", size, "--size_y", size, "--size_z", size]


def dock_args(out, receptor=RECEPTOR, ligand=LIGAND, box=BOX, seed=42, modes=1):
    require_file(receptor)
    require_file(ligand)
    return ["--receptor", receptor, "--ligand", ligand, *box_args(box),
            "--seed", seed, "--num_modes", modes, "--out", out]


def dock(binary, work, out, args):
    result = invoke(binary, work, args)
    if result.returncode or not out.is_file() or not out.stat().st_size:
        missing_device = re.search(
            r"CL_PLATFORM_NOT_FOUND_KHR|CL_DEVICE_NOT_FOUND|no CUDA-capable device is detected",
            result.stdout, re.IGNORECASE,
        )
        if missing_device:
            raise MissingInput(f"{binary.name}: {missing_device.group(0)}")
        raise RuntimeError(f"{binary.name}: exit {result.returncode}, missing/invalid output. "
                           f"Last output: {result.stdout[-1000:].strip()}")
    data = out.read_bytes()
    if b"REMARK VINA RESULT:" not in data:
        raise RuntimeError(f"{binary.name}: missing pose affinity")
    return data


def upstream(work, name, args):
    require_file(ENGINES["CPU"], executable=True)
    require_file(STOCK, executable=True)
    if name.startswith("validation/"):
        folder = ROOT / name
        box_file = folder / "box.json"
        require_file(box_file)
        b = json.loads(box_file.read_text())
        receptor, ligand, box = folder / "receptor.pdbqt", folder / "ligand.pdbqt", (b["cx"], b["cy"], b["cz"], b["size"])
        seed, flags = 42, []
    else:
        receptor, ligand, box = RECEPTOR, LIGAND, BOX
        seed, flags = args
    out = work / "untethered.pdbqt"
    records = []
    for binary in (ENGINES["CPU"], STOCK):
        out.unlink(missing_ok=True)
        records.append(dock(binary, work, out,
                            dock_args(out, receptor, ligand, box, seed, modes=3)
                            + ["--cpu", 1, "--exhaustiveness", 1, "--max_evals", 800, *flags]))
    if records[0] != records[1]:
        first = next((i for i, (a, b) in enumerate(zip(*records)) if a != b), min(map(len, records)))
        raise RuntimeError(f"raw PDBQT (coordinate and atom-type file) differs at byte {first}, "
                           f"lengths {len(records[0])}/{len(records[1])}")
    return f"raw PDBQT byte-for-byte equal ({len(records[0])} bytes, including all remarks)"


def engine_opts(engine):
    if engine == "CPU":
        return ["--cpu", 1, "--exhaustiveness", 2, "--max_evals", 4000]
    return ["--thread", 8000, "--search_depth", 16, "--rilc_bfgs", 0]


def position_reference(work):
    require_file(LIGAND)
    ref = work / "anchors.txt"
    ref.write_text("15.822 54.641 12.322\n17.915 53.471 11.648\n16.678 52.727 13.688\n")
    return ref


def opencl_inputs(work):
    for name in ("Kernel1_Opt.bin", "Kernel2_Opt.bin"):
        file = OPENCL_REPO / name
        require_file(file)
        shutil.copy2(file, work / name)
    source = OPENCL_REPO / "OpenCL"
    if source.is_dir():
        shutil.copytree(source, work / "OpenCL")


def read_top_pose(data):
    atoms = {}
    score = None
    for line in data.decode("ascii").splitlines():
        if line.startswith("ENDMDL"):
            break
        if line.startswith("REMARK VINA RESULT:"):
            score = float(line.split()[3])
        if line.startswith(("ATOM  ", "HETATM")):
            atom = (int(line[6:11]), line[12:27], line[77:].strip())
            if atom in atoms:
                raise RuntimeError("duplicate atom identity in top pose")
            atoms[atom] = tuple(float(line[i:i+8]) for i in (30, 38, 46))
    if not atoms or score is None or not math.isfinite(score) or any(
        not math.isfinite(coord) for xyz in atoms.values() for coord in xyz
    ):
        raise RuntimeError("top pose lacks finite coordinates or affinity")
    return score, atoms


def tether_parity(work):
    for binary in ENGINES.values():
        require_file(binary, executable=True)
    require_file(RECEPTOR)
    require_file(LIGAND)
    opencl_inputs(work)
    ref = position_reference(work)
    top = {}
    for name, binary in ENGINES.items():
        out = work / f"tethered_{name}.pdbqt"
        data = dock(binary, work, out, dock_args(out) + engine_opts(name)
                    + ["--tether_reference", ref, "--tether_k", 25, "--tether_tol", 0.5])
        if not re.search(rb"^REMARK TETHER .*\bnatoms=3\s*$", data, re.MULTILINE):
            raise RuntimeError(f"{name}: output does not record all three position restraints")
        top[name] = read_top_pose(data)
    comparisons = []
    equal = True
    for a, b in itertools.combinations(top, 2):
        score_a, atoms_a = top[a]
        score_b, atoms_b = top[b]
        if atoms_a.keys() != atoms_b.keys():
            raise RuntimeError(f"{a}/{b}: different atom identities")
        rmsd = math.sqrt(sum(math.dist(atoms_a[key], atoms_b[key])**2 for key in atoms_a) / len(atoms_a))
        equal = equal and atoms_a == atoms_b and score_a == score_b
        comparisons.append(f"{a}/{b} RMSD={rmsd:.4f} A, affinity={score_a:g}/{score_b:g} kcal/mol")
    detail = "; ".join(comparisons)
    if not equal:
        raise RuntimeError(f"top-pose coordinates or reported scores differ at their printed precision. {detail}")
    return detail


def invalid_input(work, engine, name, content, flags, expected):
    binary = ENGINES[engine]
    require_file(binary, executable=True)
    path = work / "invalid.txt"
    path.write_text(content)
    out = work / "invalid.pdbqt"
    out.unlink(missing_ok=True)
    result = invoke(binary, work, dock_args(out) + engine_opts(engine) + flags)
    matched = re.search(expected, result.stdout, re.IGNORECASE)
    if result.returncode <= 0 or out.exists() or not matched:
        raise RuntimeError(f"{name}: exit {result.returncode}, expected {expected!r} and no pose. "
                           f"Last output: {result.stdout[-850:].strip()}")
    return f"exit {result.returncode}; matched diagnostic {matched.group(0)!r}; no pose file"


def rejection_cases(work):
    path = work / "invalid.txt"
    pos = ["--tether_file", path]
    angle = ["--dihedral_tether_file", path]
    valid_pos = "0 15.822 54.641 12.322 0.5\n"
    valid_angle = "0 0 10\n"
    return [
        ("negative k", valid_pos, pos + ["--tether_k", "-1"], r"force constant|finite.*>= 0"),
        ("infinite k", valid_pos, pos + ["--tether_k", "inf"], r"force constant|invalid.*tether_k|tether_k.*invalid"),
        ("negative tolerance", "0 15.822 54.641 12.322 -0.5\n", pos, r"negative.*tol|tolerance.*>= 0"),
        ("angle tol > 180 (file)", "0 0 181\n", angle, r"tol[^\n]*\[0, 180\]"),
        ("angle tol > 180 (default)", "0 0\n", angle + ["--dihedral_tether_tol", "181"], r"tol[^\n]*\[0, 180\]"),
        ("duplicate atom", valid_pos * 2, pos, r"already has a position tether|duplicate.*atom"),
        ("duplicate torsion", valid_angle * 2, angle, r"already has a dihedral tether|duplicate.*torsion"),
        ("atom index out of range", "999999 15.822 54.641 12.322 0.5\n", pos, r"atom index[^\n]*out of range"),
        ("torsion index out of range", "999999 0 10\n", angle, r"torsion index[^\n]*out of range"),
    ]


def main():
    cases = {
        "1iep/base": (42, []),
        "1iep/seed-7": (7, []),
        "1iep/seed-1234": (1234, []),
        "1iep/no-refine": (42, ["--no_refine"]),
        "1iep/vinardo": (42, ["--scoring", "vinardo"]),
        "1iep/vinardo-no-refine": (42, ["--scoring", "vinardo", "--no_refine"]),
        **{f"validation/{name}": None for name in ("1tt1", "1s19", "1tz8", "1unl", "1oyt")},
    }
    with tempfile.TemporaryDirectory(prefix=".merge-verify-", dir=TEST) as temp:
        work = Path(temp)
        results = [run_check(f"A {name}", upstream, work, name, args) for name, args in cases.items()]
        results.append(run_check("B three-engine tether parity", tether_parity, work))
        for engine in ENGINES:
            for name, content, flags, expected in rejection_cases(work):
                results.append(run_check(f"C {engine} {name}", invalid_input,
                                         work, engine, name, content, flags, expected))
    print("Merge verification: " + ", ".join(f"{results.count(status)} {status}" for status in ("PASS", "FAIL", "SKIP")))
    if "FAIL" in results:
        return 1
    return 77 if "SKIP" in results else 0


if __name__ == "__main__":
    sys.exit(main())
