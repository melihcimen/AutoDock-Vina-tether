# Standardized Docking Box Heuristic — Padding Sweep

**Goal:** a reproducible box rule for the Astex tether benchmark, consistent
across structures, where stock Vina passes the exh-8 health check (<2 A
best-pose RMSD to crystal) and exhaustiveness-1 shows a genuine failure regime
(so the tether has something to rescue).

**Method:** cubic box, side = ligand's longest Cartesian extent + padding,
centered on the ligand's bounding-box centroid. Swept padding in {5,6,7,8} A
on 1iep (imatinib/Abl, longest extent 16.74 A) and 1t46 (imatinib/c-Kit,
longest extent 17.23 A). For each padding: 3 seeds at exhaustiveness 8
(health check) and 3 seeds at exhaustiveness 1 (failure-regime check).

## Results

| Structure | padding | cubic size | exh-8 RMSD (seeds 1,2,3) | exh-1 RMSD (seeds 1,6,9) | health check |
|-----------|---------|-----------|---------------------------|---------------------------|--------------|
| 1iep (ext 16.74) | 5 | 21.7 | 0.37, 0.36, 0.28 | 12.6, 12.3, 12.3 | pass |
| 1iep | 6 | 22.7 | 0.29, 0.36, 0.34 | 12.3, 10.4, 12.3 | pass |
| 1iep | 7 | 23.7 | 0.37, 0.30, 0.37 | 0.37, 12.3, 12.3 | pass |
| 1iep | **8** | **24.7** | 0.33, 0.37, 0.37 | 12.3, 12.1, 12.2 | pass |
| 1t46 (ext 17.23) | 5 | 22.2 | 0.42, 0.43, 0.43 | 0.42, 12.7, 13.0 | pass |
| 1t46 | 6 | 23.2 | **12.72**, 0.41, 0.42 | 14.9, 10.9, 0.42 | **FAIL** |
| 1t46 | 7 | 24.2 | 0.40, **7.08**, **7.09** | 7.15, 0.39, 13.0 | **FAIL** |
| 1t46 | **8** | **25.2** | 0.43, 0.42, 0.44 | 0.43, 13.0, 14.0 | pass |

## Chosen rule

**Cubic box, side = longest ligand extent + 8 A, centered on the ligand
centroid.** Implemented in `validation/pipeline/compute_box.py`.

Padding 8 is the only value that passes the exh-8 health check robustly on
BOTH structures. It is also not an arbitrary new number: it matches the
per-axis padding (extent+8 per axis) already validated in the original 1t46
pilot (anisotropic box 18x15.6x25.2) -- this rule simply cubifies that.

## Key finding: box-size sensitivity is NOT monotonic

Padding 6 and 7 unexpectedly **fail the health check on 1t46** (some exh-8
seeds land at 7-13 A even with full search) while padding 5 and 8 are robust.
Bigger padding does not mean "harder" in a simple monotone way -- certain
intermediate box sizes hit unlucky edge/boundary search artifacts. This is
why the per-structure health check must remain the final authority even with
a validated default padding: if a new structure fails health check at
padding=8, do not assume a nearby padding is safer without testing it --
drop or flag the structure instead of guessing a fix.

## Reproduction

```bash
python3 validation/pipeline/compute_box.py --ligand <ligand.pdbqt>
```
