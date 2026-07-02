#!/usr/bin/env python3
"""
Per-structure seed survey for the Astex tether benchmark.

Rationale: batch 1 showed that "seeds 1, 6, 9 are hard" is NOT a universal
property -- it was calibrated specifically for 1iep/1t46's target+box
combination. 1oyt and 1unl already succeeded on those seeds at
exhaustiveness 1, so there was nothing to rescue. Each structure needs its
OWN survey to find its genuine exhaustiveness-1 failure regime (if one
exists at all).

Given a prepared structure (receptor.pdbqt, ligand.pdbqt, box.json,
scaffold.tether already on disk -- e.g. under validation/<pdbid>/), this
script:

1. Scans seeds 1-10 at exhaustiveness 1, stock (no tether). Best-pose RMSD
   to crystal via obrms -f.
2. Classifies each seed: FAIL if RMSD > 2.0 A, else SUCCESS.
3. Reports the failure regime for this structure (which seeds fail).
4. Re-runs the FAILURE seeds WITH the 3-atom scaffold tether (k=10, tol=0.5)
   -- does it rescue them?
5. Re-runs a few SUCCESS seeds (up to 3) WITH the tether too, as a
   non-degradation check -- does it leave already-good poses alone?

If no seed fails in the 1-10 scan, that is reported as a genuine finding
(the structure is intrinsically easy at exhaustiveness 1 with this box),
not an error -- the tether's demonstrable value there is non-degradation,
not rescue.
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_astex_structure import run_vina, obrms_rmsd

FAIL_THRESHOLD = 2.0


def survey(vina_bin, receptor, ligand, box, tether_file, workdir,
           seeds=range(1, 11), tether_k=10.0, non_degradation_sample=3):
    os.makedirs(workdir, exist_ok=True)
    cx, cy, cz, size = box["cx"], box["cy"], box["cz"], box["size"]

    # Step 1-2: scan seeds 1-10, stock, exhaustiveness 1
    stock_rmsds = {}
    for s in seeds:
        out = os.path.join(workdir, f"survey_stock_s{s}.pdbqt")
        run_vina(vina_bin, receptor, ligand, cx, cy, cz, size, 1, s, out)
        stock_rmsds[s] = obrms_rmsd(ligand, out)

    fail_seeds = [s for s in seeds if stock_rmsds[s] > FAIL_THRESHOLD]
    success_seeds = [s for s in seeds if stock_rmsds[s] <= FAIL_THRESHOLD]

    # Step 4: rescue test on failure seeds
    tethered_on_failures = {}
    for s in fail_seeds:
        out = os.path.join(workdir, f"survey_teth_fail_s{s}.pdbqt")
        run_vina(vina_bin, receptor, ligand, cx, cy, cz, size, 1, s, out,
                  tether_file=tether_file, tether_k=tether_k)
        tethered_on_failures[s] = obrms_rmsd(ligand, out)

    # Step 5: non-degradation check on a few success seeds
    non_degradation_seeds = success_seeds[:non_degradation_sample]
    tethered_on_successes = {}
    for s in non_degradation_seeds:
        out = os.path.join(workdir, f"survey_teth_success_s{s}.pdbqt")
        run_vina(vina_bin, receptor, ligand, cx, cy, cz, size, 1, s, out,
                  tether_file=tether_file, tether_k=tether_k)
        tethered_on_successes[s] = obrms_rmsd(ligand, out)

    return {
        "stock_rmsds": stock_rmsds,
        "fail_seeds": fail_seeds,
        "success_seeds": success_seeds,
        "tethered_on_failures": tethered_on_failures,
        "non_degradation_seeds": non_degradation_seeds,
        "tethered_on_successes": tethered_on_successes,
    }


def print_report(pdbid, result):
    print(f"=== Seed survey: {pdbid} (exhaustiveness 1, seeds 1-10) ===")
    print(f"{'seed':<6}{'stock RMSD':<14}{'classification'}")
    for s, r in result["stock_rmsds"].items():
        cls = "FAIL" if r > FAIL_THRESHOLD else "success"
        print(f"{s:<6}{r:<14.3f}{cls}")

    n_fail = len(result["fail_seeds"])
    n_total = len(result["stock_rmsds"])
    print(f"\nFailure regime: {n_fail}/{n_total} seeds fail (seeds: {result['fail_seeds']})")

    if result["fail_seeds"]:
        print(f"\n{'seed':<6}{'stock RMSD':<14}{'tethered RMSD':<16}{'rescued?'}")
        for s in result["fail_seeds"]:
            stock_r = result["stock_rmsds"][s]
            teth_r = result["tethered_on_failures"][s]
            rescued = teth_r <= FAIL_THRESHOLD
            print(f"{s:<6}{stock_r:<14.3f}{teth_r:<16.3f}{'YES' if rescued else 'no'}")
        n_rescued = sum(1 for s in result["fail_seeds"] if result["tethered_on_failures"][s] <= FAIL_THRESHOLD)
        print(f"\nRescued {n_rescued}/{n_fail} failure seeds.")
    else:
        print("\nNo failure seeds found in 1-10 at exhaustiveness 1 -- structure is intrinsically")
        print("easy under this box. Tether's demonstrable value here is non-degradation, not rescue.")

    if result["non_degradation_seeds"]:
        print(f"\nNon-degradation check (tether applied to already-successful seeds):")
        print(f"{'seed':<6}{'stock RMSD':<14}{'tethered RMSD':<16}{'still good?'}")
        for s in result["non_degradation_seeds"]:
            stock_r = result["stock_rmsds"][s]
            teth_r = result["tethered_on_successes"][s]
            ok = teth_r <= FAIL_THRESHOLD
            print(f"{s:<6}{stock_r:<14.3f}{teth_r:<16.3f}{'YES' if ok else 'DEGRADED'}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pdbid", required=True, help="label for the report, e.g. 1oyt")
    ap.add_argument("--receptor", required=True)
    ap.add_argument("--ligand", required=True)
    ap.add_argument("--box", required=True, help="path to box.json ({cx,cy,cz,size})")
    ap.add_argument("--tether-file", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--vina", default="build/linux/release/vina")
    ap.add_argument("--tether-k", type=float, default=10.0)
    ap.add_argument("--out-json", help="optional path to write the full result as JSON")
    args = ap.parse_args()

    box = json.load(open(args.box))
    result = survey(args.vina, args.receptor, args.ligand, box, args.tether_file,
                     args.workdir, tether_k=args.tether_k)
    print_report(args.pdbid, result)

    if args.out_json:
        with open(args.out_json, "w") as f:
            json.dump(result, f, indent=2)
        print(f"\nwrote {args.out_json}")


if __name__ == "__main__":
    main()
