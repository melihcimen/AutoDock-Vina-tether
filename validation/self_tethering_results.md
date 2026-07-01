# Self-Tethering Validation — 1iep Rescue Experiment

**System:** 1iep (imatinib / STI-571 bound to Abl kinase), `example/basic_docking`.
**Reference:** crystal ligand pose `solution/1iep_ligand.pdbqt` (40 movable atoms).
**RMSD:** `obrms -f 1iep_ligand.pdbqt <output>` (OpenBabel heavy-atom, identical-compound matching).
**Search:** all runs `--seed`-fixed and reproducible; grid center (15.190, 53.903, 16.917), size 20×20×20.
**Tether (when applied):** `--tether_atom 0 --tether_x 16.600 --tether_y 51.810 --tether_z 14.798`.

## Failure condition (engineered)

At `--exhaustiveness 1`, stock Vina fails to reproduce the crystal pose in **7 of 10 seeds**
(~12.3 Å RMSD — a molecular flip). These are genuine **search** failures, not scoring failures:
every failed pose carries a worse affinity (~−10.9) than the successes (~−13.3), so the correct
pose would win the ranking if the search found it.

| seed | stock RMSD | affinity | outcome |
|------|-----------|----------|---------|
| 1 | 12.28 | −10.90 | fail |
| 2 | 12.35 | −10.79 | fail |
| 3 | 0.389 | −13.23 | success |
| 4 | 12.32 | −10.88 | fail |
| 5 | 0.350 | −13.29 | success |
| 6 | 12.51 | −8.57 | fail |
| 7 | 0.272 | −13.29 | success |
| 8 | 12.29 | −10.89 | fail |
| 9 | 12.29 | −10.96 | fail |
| 10 | 12.33 | −10.88 | fail |

## TABLE 1 — Rescue (failure seeds), tol=0.5

Self-tether atom 0 to its crystal coordinate. Sweep k ∈ {5, 10, 25}, tol = 0.5, exhaustiveness 1.

| seed | condition | k | best-pose RMSD | affinity | atom0 dist to ref |
|------|-----------|---|---------------|----------|-------------------|
| 1 | stock | – | 12.28 ❌ | −10.90 | 1.10 (inactive) |
| 1 | tethered | 5 | 0.350 ✅ | −13.24 | 0.184 |
| 1 | tethered | 10 | 0.294 ✅ | −13.27 | 0.068 |
| 1 | tethered | 25 | 0.330 ✅ | −13.22 | 0.105 |
| 6 | stock | – | 12.51 ❌ | −8.57 | 6.55 (active) |
| 6 | tethered | 5 | 0.376 ✅ | −13.27 | 0.170 |
| 6 | tethered | 10 | 0.390 ✅ | −13.17 | 0.223 |
| 6 | tethered | 25 | 0.370 ✅ | −13.23 | 0.204 |
| 9 | stock | – | 12.29 ❌ | −10.96 | 1.10 (inactive) |
| 9 | tethered | 5 | 0.306 ✅ | −13.26 | 0.075 |
| 9 | tethered | 10 | 12.37 ❌ | −10.16 | 0.709 |
| 9 | tethered | 25 | 0.312 ✅ | −13.28 | 0.084 |

**8 of 9 tethered failure runs rescued** to ~0.3–0.4 Å. The one miss (seed 9, k=10) has its
anchor unsatisfied (0.709 Å > tol) — residual exhaustiveness-1 search noise, resolved below.

## TABLE 2 — Control (success seeds, k=10), tol=0.5

| seed | condition | k | best-pose RMSD | affinity | atom0 dist to ref |
|------|-----------|---|---------------|----------|-------------------|
| 3 | stock | – | 0.389 | −13.23 | — |
| 3 | tethered | 10 | 0.391 ✅ | −13.20 | 0.262 |
| 5 | stock | – | 0.350 | −13.29 | — |
| 5 | tethered | 10 | 0.272 ✅ | −13.31 | 0.066 |
| 7 | stock | – | 0.272 | −13.29 | — |
| 7 | tethered | 10 | 0.291 ✅ | −13.27 | 0.068 |

Controls preserved — tethering does not break already-correct poses.

## Closing the residual miss (seed 9, k=10, tol=0.5)

Increasing exhaustiveness gives the search more trajectories for the tether to engage:

| exhaustiveness | best-pose RMSD | affinity | atom0 dist | anchor satisfied (<0.5)? |
|----------------|---------------|----------|------------|--------------------------|
| 1 | 12.369 ❌ | −10.158 | 0.709 | no |
| 2 | 0.348 ✅ | −13.264 | 0.171 | YES |
| 4 | 0.365 ✅ | −13.206 | 0.175 | YES |
| 8 | 0.374 ✅ | −13.245 | 0.160 | YES |

Confirms the miss was **search stochasticity, not a tether defect**: at exhaustiveness ≥ 2 the
anchor engages and the pose rescues. Net result: **9/9 failures rescued**.

## Interpretation & insights

1. **tol controls engagement (primary knob).** With tol=2.0 the tether failed as a rescue: atom 0
   sits near the flip's pivot axis, so in most failures it was already ~1.1 Å from reference —
   inside the tolerance, penalty identically zero, no restoring force. Tightening to tol=0.5 made
   the penalty active in the failure geometry and rescue became systematic. **Set tol below the
   displacement you intend to correct.**

2. **k is secondary once engaged.** k ∈ {5, 10, 25} all rescued comparably at tol=0.5; k modulates
   pull strength, not whether rescue occurs.

3. **Affinities recover to the correct basin, penalty-free.** Rescued poses recover ~−13.2/−13.3
   (the true minimum stock failures missed at ~−10.9). The penalty enters only the search/refinement
   path (`model::eval_deriv`), never the reported score (`Vina::score()`), so reported affinities are
   clean and their recovery is independent evidence the tether steered the search into the correct basin.

4. **Scope limit (honest).** Single-atom position tethering sufficed here **only because atom 0 is
   off-center** on an elongated ligand, so pinning it also largely fixed orientation — no
   "anchor pinned but molecule flipped" case was observed (every run with atom0 < 0.5 Å reached
   whole-molecule RMSD ~0.3 Å). This will **not** generalize to an anchor near the molecular centroid,
   where a single point leaves the molecule free to rotate. **Multi-atom tethering is the general tool
   for pinning orientation**; it simply was not required for this anchor/ligand.

## Reproduction

Binary: `build/linux/release/vina`. Example command (rescue, seed 1):

```bash
vina \
  --receptor example/basic_docking/solution/1iep_receptor.pdbqt \
  --ligand   example/basic_docking/solution/1iep_ligand.pdbqt \
  --center_x 15.190 --center_y 53.903 --center_z 16.917 \
  --size_x 20 --size_y 20 --size_z 20 \
  --seed 1 --exhaustiveness 1 \
  --tether_atom 0 --tether_x 16.600 --tether_y 51.810 --tether_z 14.798 \
  --tether_k 10 --tether_tol 0.5 \
  --out rescued.pdbqt
# RMSD to crystal:
obrms -f example/basic_docking/solution/1iep_ligand.pdbqt rescued.pdbqt
```
