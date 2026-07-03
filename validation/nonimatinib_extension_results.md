# Astex Tether Benchmark — Non-Imatinib Extension (4 new structures)

Extends the original 5-structure benchmark (`validation/seed_survey_all5_results.md`:
1iep, 1t46, 1oyt, 1unl, 1sj0), where 2 of 5 structures (1iep, 1t46) share the
same ligand (STI/imatinib). This pass adds 4 chemically diverse, non-imatinib
structures to broaden the position-tether rescue claim across ligand
chemistries, using the same hardened, unmodified pipeline
(`validation/pipeline/run_astex_structure.py` + `seed_survey.py`).

**Structures were selected from the Astex Diverse Set** (Hartshorn et al.
2007; codes confirmed via real figure filenames in the PoseBusters repo,
since no single authoritative PDB-code list was directly reachable).

## Candidates tried (5, per the "try 4-5, keep what survives" plan)

| PDB | ligand (intended) | outcome |
|-----|--------------------|---------|
| 1t9b | chlorsulfuron (sulfonylurea herbicide) | **DROPPED at screen** — the pipeline's most-abundant-HETATM auto-pick selected the enzyme's own FAD cofactor (53 heavy atoms) instead, which exceeds the 45-atom ceiling. This is the screen working as designed (FAD is a legitimate, larger HETATM group in this structure), not a bug — just a case where the auto-pick heuristic doesn't target the pharmacologically interesting ligand when a large cofactor is present. Not pursued further; no manual override of the pipeline was made. |
| 1s19, 1tz8, 1tt1, 1k3u | calcipotriol, diethylstilbestrol, kainate, indolylacetyl-aspartate | all passed screen + health check; carried through the full 10-seed survey |

## Combined table

| structure | ligand (name / heavy atoms / class) | protein class | health check | seeds failing (of 10) | rescued? | non-degradation? | category |
|-----------|--------------------------------------|----------------|---------------|-------------------------|----------|--------------------|----------|
| 1s19 | calcipotriol (MC9) / 30 / vitamin-D secosteroid | vitamin D receptor (nuclear receptor) | 0.55-0.59 A | 1/10 (seed 7) | 1/1 rescued (9.40 A -> 0.47 A) | 3/3 OK | **hard** |
| 1tz8 | diethylstilbestrol (DES) / 20 / synthetic estrogen, rigid biphenyl-diol | transthyretin | 1.64-1.82 A | 0/10 | n/a — nothing to rescue | 3/3 OK | easy |
| 1tt1 | kainate (KAI) / 15 / small rigid excitatory amino acid | GluR6 ligand-binding core (ionotropic glutamate receptor) | 0.65-0.69 A | 0/10 | n/a | 3/3 OK | easy |
| 1k3u | indolylacetyl-aspartate (IAD) / 21 / peptide-like indole-amino-acid conjugate | tryptophan synthase | 0.71-0.73 A | 0/10 | n/a | 3/3 OK | easy |

**Totals (new structures only): 1/1 genuine failures rescued (100%). 12/12
non-degradation checks passed (100%).**

## Honest framing — do not overstate

**Only 1 of 4 structures (1s19) showed a genuine exhaustiveness-1 failure
regime.** The other 3 (1tz8, 1tt1, 1k3u) are intrinsically easy under this
box/exhaustiveness, exactly like 1oyt in the original 5 — this is reported
plainly, not forced into a rescue narrative that the data doesn't support.
The tether's demonstrable value on those 3 is **non-degradation** (it never
perturbs an already-correct pose) plus **incidental tightening** (RMSD drops
further even when nothing needed rescuing, e.g. 1tt1: 0.55-0.67 A -> 0.27-0.32 A) —
a real, reportable, but different kind of value than rescue.

This mirrors the original benchmark's own finding that "easy" is a
per-structure property depending on target+box+ligand, not something to be
assumed or forced.

## RMSD methodology caveat (important, applies project-wide)

While verifying 1s19's seed-7 failure (stock RMSD 9.395 A, the only large
number in this entire extension), a large discrepancy surfaced between
naive and symmetry-aware RMSD:

| method | RMSD (seed 7, stock pose) |
|--------|------|
| naive `obrms -f` (used throughout this benchmark) | 9.395 A |
| symmetry-aware `obrms -f -m` | 1.577 A |
| root-atom displacement (atom-order-independent) | 6.55 A |
| centroid displacement (atom-order-independent) | 2.43 A |

**The naive number (9.395 A) was correct.** The root-atom and centroid
checks — both fully independent of any atom-to-atom correspondence — confirm
a genuine, substantial displacement, corroborating the naive measurement. The
`-m` (symmetry-aware / minimum-RMSD) value is judged spurious here: OpenBabel's
automorphism-based atom matching appears to have found a numerically low but
chemically unreal correspondence by exploiting graph-level symmetry in
calcipotriol's flexible side chain that does not correspond to any real 3D
symmetry of the actual docked pose.

After the tether rescue, both metrics agree closely (naive 0.471 A,
symmetry-aware 0.282 A) — the divergence only appeared on the genuinely bad
pose, consistent with `-m` having more "room" to find a spuriously low
number precisely when the true correspondence gives a large one.

**Lesson for all RMSD reporting in this project: symmetry-aware RMSD (`-m`)
is not universally "more correct" than naive RMSD.** For flexible or
pseudo-symmetric ligands (e.g. secosteroids with a pseudo-C2 A-ring, or any
ligand with an extended flexible chain), `-m` can mask a genuine failure by
finding a chemically spurious low-RMSD atom correspondence. Before trusting
a `-m` result that diverges substantially from the naive one, cross-check
against an atom-order-independent geometric measure (root-atom or centroid
displacement, which need no correspondence at all). This is a durable
methodological point, not a one-off bug — see the `rmsd-methodology-caveat`
project memory.

## Files

Each structure's full survey lives at `validation/<pdbid>/seed_survey_results.md`,
matching the layout of the original 5 (`receptor.pdbqt`, `ligand.pdbqt`,
`box.json`, `scaffold.tether`, `README.md`, `seed_survey_results.md`), plus a
`survey_result.json` with the raw per-seed data. The original 5 structures'
committed results (`validation/seed_survey_all5_results.md` and each
`validation/<pdbid>/`) were not modified.

## Combined evidence across all 9 structures (original 5 + these 4)

Position-tether rescue evidence now spans **5 genuine rescue cases** (1iep,
1t46, 1unl, 1sj0, 1s19) across **2 ligand families** (imatinib/STI in
1iep+1t46; distinct ligands in 1unl, 1sj0, 1s19) and **broad
non-degradation** (14 original + 12 new = 26/26 non-degradation checks held)
across **9 structures spanning 7 distinct protein classes**: protein kinases
(Abl/1iep, c-Kit/1t46, CDK5/1unl — 3 structures, 1 class), thrombin (serine
protease, 1oyt), beta-secretase (aspartic protease, 1sj0), vitamin D
receptor (nuclear hormone receptor, 1s19), transthyretin (hormone transport
protein, 1tz8), GluR6 (ionotropic glutamate receptor, 1tt1), and tryptophan
synthase (biosynthetic enzyme, 1k3u).
