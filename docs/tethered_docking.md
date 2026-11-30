# Tethered Docking

## What it does

Tethered docking lets you restrain one or more ligand atoms toward fixed reference
coordinates during the search (tether a single atom with the `--tether_atom` flags,
or several at once with `--tether_file` — see
[Multi-atom scaffold tethering](#multi-atom-scaffold-tethering---tether_file)).
A **flat-bottom quadratic penalty** is applied per restraint: as
long as the tethered atom stays within a tolerance radius of the reference, no
penalty is applied and docking proceeds normally. Once the atom drifts beyond the
tolerance, a penalty of `k * (d - tol)^2` (where `d` is the distance from the atom
to the reference) is added to the optimizer's objective, and its gradient pulls the
atom back toward the reference. This biases *where* the ligand is placed — useful
for enforcing a known anchoring interaction, a covalent attachment point, or a
pharmacophore constraint — without otherwise changing the scoring function.

## CLI flags

| Flag | Default | Description |
|------|---------|-------------|
| `--tether_atom` | `-1` (off) | 0-based index of the movable ligand atom to tether. Omit (or `-1`) to disable tethering. |
| `--tether_x` | — | Reference X coordinate (Angstrom). Required when `--tether_atom` is set. |
| `--tether_y` | — | Reference Y coordinate (Angstrom). Required when `--tether_atom` is set. |
| `--tether_z` | — | Reference Z coordinate (Angstrom). Required when `--tether_atom` is set. |
| `--tether_k` | `5.0` | Force constant (kcal/mol/Angstrom^2). Larger values pull harder. |
| `--tether_tol` | `0.5` | Tolerance radius (Angstrom). No penalty is applied within this distance of the reference. Also the global default for `--tether_reference` atoms without a per-line tol. |
| `--tether_file` | — | File specifying multiple tethers by **internal index** (see below). Uses `--tether_k` as the global force constant. Can be combined with the single-atom flags. |
| `--tether_reference` | — | Scaffold reference by **coordinate** (no indices). Vina resolves each atom to the nearest input ligand atom itself — no external harvest script. See [below](#coordinate-reference-tethering---tether_reference). Mutually exclusive with `--tether_file`. |
| `--tether_resolve_tol` | `0.3` | Coordinate-resolution radius (Angstrom) for `--tether_reference`: each reference coordinate must have an input-ligand movable atom within this distance. |
| `--tether_ambiguity_tol` | `0.5` | Minimum distance gap (Angstrom) between the nearest and second-nearest movable ligand atoms when resolving `--tether_reference`. |
| `--dihedral_tether_file` | — | File specifying torsion-angle restraints (`torsion_index ref [tol]`, angles in degrees). |
| `--dihedral_tether_k` | `5.0` | Dihedral tether force constant (kcal/mol/rad^2). |
| `--dihedral_tether_tol` | `10.0` | Default dihedral tether tolerance (degrees) when omitted on a file line. |
| `--prepare_tether` | `false` | Non-docking scaffold alignment mode (`--ref`, `--analog`, `--scaffold_mol2`/`--scaffold_smarts`, `--out_ligand`, `--out_ref`; add `--prepare_batch` with `--analogs` and `--out_dir` for batch alignment, and `--scaffold_min_frac` for partial-core fallback). |
| `--cluster_ligands` | `false` | Non-docking Bemis-Murcko scaffold clusterer (`--database`, `--out_clusters`, `--core_dir`, `--rigid_core`, `--sim`, `--min_core`, `--max_core`). |
| `--screen` | `false` | Engine-native screening (CPU): builds grid once and docks all `*.pdbqt` in `--ligand_dir` into `--out_dir`, pairing with optional `--ref_dir` and `--dihedral_tether_dir`, writing `--out_table`. |

These options appear under **Tethering (optional)** in `vina --help_advanced`.

## Preparing a scaffold reference (`--prepare_tether`)

`--tether_reference` needs a coordinate file, and the analog you want to dock must
be positioned so its scaffold overlays the reference pose. `--prepare_tether` does
that alignment for you — a **non-docking** mode that folds the chemistry-prep step
(previously an external Python/RDKit script) into Vina itself. The only external
tool still needed is Meeko (ligand → PDBQT).

Given a reference ligand in its docked pose and an analog to dock (both 3D **mol2**,
which carries elements, explicit bonds, and aromaticity), plus a scaffold, it:

1. matches the scaffold in both molecules (subgraph match; symmetry-aware),
2. rigidly superimposes the analog onto the reference over the scaffold (Kabsch;
   for a symmetric scaffold it picks the lowest-RMSD atom correspondence), and
3. writes the **aligned analog** (mol2) and a **reference-coordinate file** ready
   for `--tether_reference`.

```bash
vina --prepare_tether \
     --ref     reference.mol2 \        # reference ligand, docked 3D pose
     --analog  analog.mol2 \           # analog to dock, any 3D conformer
     --scaffold_mol2 scaffold.mol2 \   # the shared scaffold as a mol2 fragment
     --out_ligand analog_aligned.mol2 \
     --out_ref    ref.txt

# then: Meeko analog_aligned.mol2 -> analog.pdbqt, and dock with the tether
vina --receptor rec.pdbqt --ligand analog.pdbqt \
     --center_x .. --size_x .. \
     --tether_reference ref.txt --tether_k 10
```

Scaffold matching is by **element + connectivity** by default (robust against
Kekulé/aromatic bookkeeping differences); add `--scaffold_strict` to also require
bond order and aromatic flags to agree. mol2 input is required (PDBQT lacks the
chemical graph and is rejected). Reference coordinates are consumed unchanged by
`--tether_reference`, whose own coordinate→index resolution is described below.

### Specifying the scaffold as SMARTS (`--scaffold_smarts`)

Instead of a mol2 fragment, the scaffold can be given as a **SMARTS** pattern
(mutually exclusive with `--scaffold_mol2`). A restricted SMARTS dialect compiles
into the same query graph the mol2 path uses, so matching, symmetry handling, and
the lowest-RMSD selection are identical:

```bash
vina --prepare_tether --ref reference.mol2 --analog analog.mol2 \
     --scaffold_smarts 'c1cc(cnc1)-c2ccncn2' \
     --out_ligand analog_aligned.mol2 --out_ref ref.txt
```

**Supported subset:**

| Category | Supported |
|---|---|
| Aliphatic atoms | `C N O S P F Cl Br I` (element **and aliphatic**) |
| Aromatic atoms | `c n o s` (element **and aromatic**) |
| Any atom | `*` |
| Bracket atoms | `[#6]` (by atomic number), `[n]`, `[nH]`, `[R]`/`[r]` (ring). Formal-charge predicates such as `[N+]` and `[O-]` are unsupported. |
| Bonds | `-` single, `=` double, `#` triple, `:` aromatic, `~` any, default = single-or-aromatic |
| Structure | branches `( )`, ring-closure digits including two-digit `%nn` |

**Out of scope** (parse error with a clear message): recursive SMARTS `$(...)`,
logical operators `, ; & !`, atom maps `[C:1]`, reaction `>>`, and H-count specs
other than `[nH]`. Ring/aromatic primitives use ring perception (SSSR-style cycle
detection) on the target plus the mol2's own aromaticity. `[nH]`'s H count is parsed
but not enforced (heavy-atom mol2 targets carry no reliable H perception), so it
matches like `[n]`.

## Coordinate-reference tethering (`--tether_reference`)

`--tether_file` expects Vina's **internal** movable-atom indices, which differ
from input-file order because of branch-tree construction. Historically you had
to harvest those indices with an external script
(`validation/pipeline/pick_scaffold_tether.py`) before writing the file — a
brittle step, because a stale index silently tethers the *wrong* physical atom.

`--tether_reference` folds that entire step into Vina. You give scaffold atoms by
**coordinate**, and Vina resolves each to the nearest input ligand atom itself:

- **nearest match > 0.3 Angstrom** → error naming the reference atom and distance, then abort;
- **second-nearest within 0.5 Angstrom of the nearest** (ambiguous) → error and abort;
- otherwise the atom's internal index is recorded and a position tether is attached
  (identical struct and penalty math as `--tether_file`).

### Reference file formats (auto-detected)

- **Plain text** — one atom per line, `x y z [tol]`. Blank lines and `#` comments
  are ignored. A line may omit `tol` to use the global `--tether_tol`.
- **`.pdb` / `.pdbqt`** — each `ATOM`/`HETATM` record's coordinate is taken
  (e.g. carve the scaffold atoms out of the reference structure, or pass a whole
  ligand file to tether every atom). These use the global `--tether_tol`.

Detection is by extension (`.pdb`/`.pdbqt`) or by any `ATOM`/`HETATM` line present;
anything else is parsed as the plain coordinate list.

### Example (1iep)

```bash
# ref.txt: the three scaffold atom coordinates, no indices
#   14.789  52.612  15.983
#   17.148  55.406  10.154
#   16.747  48.568  17.608
vina \
  --receptor example/python_scripting/1iep_receptor.pdbqt \
  --ligand   example/python_scripting/1iep_ligand.pdbqt \
  --center_x 15.190 --center_y 53.903 --center_z 16.917 \
  --size_x 24.7 --size_y 24.7 --size_z 24.7 \
  --tether_reference ref.txt --tether_k 10 \
  --out 1iep_scaffold_out.pdbqt
```

Each resolved atom prints its `Tether added:` confirmation line, followed by a
`Tether reference resolved: N atom(s) tethered` summary.

### Provenance in the output

Every pose in the output pdbqt is self-documenting — it carries `REMARK TETHER`
records for exactly what was constrained, so you never need a separate notebook:

```
REMARK TETHER k=10.000 tol=0.500 natoms=3
REMARK TETHER atom 25 ref 14.789 52.612 15.983 tol 0.500
REMARK TETHER atom 8 ref 17.148 55.406 10.154 tol 0.500
REMARK TETHER atom 29 ref 16.747 48.568 17.608 tol 0.500
```

## Multi-atom scaffold tethering (`--tether_file`)

Tethering a **single** atom fixes only *position* — the molecule can still pivot
around that one anchor and end up flipped. Tethering **three or more non-collinear
atoms** fixes both *position and orientation* (three non-collinear points determine
a rigid body), which is the functional equivalent of rDock's tethered-scaffold
docking. This is the recommended way to restrain a known scaffold to a reference
pose.

### File format

One restraint per line, whitespace-separated: `atom  x  y  z  tolerance`.
Blank lines and lines starting with `#` are ignored. The force constant `k` is
**global**, taken from `--tether_k` (tolerance is per-line).

```
# columns: atom_index  x  y  z  tolerance
2    14.789  52.612  15.983  0.5
8    17.915  53.471  11.648  0.5
27   16.751  49.689  16.748  0.5
```

Each restraint is bounds-checked and prints its own `Tether added:` confirmation
line, so you can verify every resolved atom.

### Worked 3-atom scaffold example (1iep)

```bash
vina \
  --receptor example/basic_docking/solution/1iep_receptor.pdbqt \
  --ligand   example/basic_docking/solution/1iep_ligand.pdbqt \
  --center_x 15.190 --center_y 53.903 --center_z 16.917 \
  --size_x 20 --size_y 20 --size_z 20 \
  --seed 1 --exhaustiveness 8 \
  --tether_file scaffold.tether --tether_k 10 \
  --out 1iep_scaffold_out.pdbqt
```

### Choosing scaffold atoms — the rigid, non-collinear triad rule

Pick 3+ atoms that are **both**:

1. **Non-collinear** — spread into a triangle, not a straight line, so they actually
   constrain orientation. (Collinear atoms leave rotation about their common axis
   free.)
2. **Rigid relative to each other** — with *few or no rotatable bonds between them*.
   This is the subtle one, and it matters more than maximizing the triangle.

**Cautionary tale (why rule 2 matters):** on 1iep we first tried the triad
`(0, 20, 30)` because it spanned the whole molecule and gave the largest triangle.
It *eliminated the flip* (good) but produced a strained ~3.3 Angstrom compromise
instead of a clean redock — because atom 20 sits **four rotatable bonds** from the
root. Its position depends on getting all four intervening torsions right, and it
got trapped in a wrong ring rotamer ~6.7 Angstrom from its reference. More search
and higher `k` did not fix it — it is a torsional trap. Switching to the rigid-core
triad `(2, 8, 27)` — the amide plus one carbon on each of the two phenyl rings
*adjacent* to the root (at most two rotatable bonds apart) — rescued **every** test
seed deterministically to ~0.7 Angstrom with all anchors satisfied. An atom that
*looks* rigid (an aromatic ring carbon) can still be torsionally distal; judge
rigidity by bond-path distance to the other anchors, not by local aromaticity.

### Reliability vs. single-atom

On an engineered failure set (exhaustiveness 1, where stock Vina flips ~70% of
seeds to ~12 Angstrom), single-atom tethering was high-variance — ~0.3 Angstrom
when it worked but full 12 Angstrom failures on some seeds. The rigid 3-atom
scaffold gave ~0.7 Angstrom on **every** seed with **no** flips. Multi-atom
tethering trades a little best-case precision for the elimination of catastrophic
failures — the better trade for a reliable protocol.

### Parameter guidance (from the 1iep sweeps)

- **Tolerance `tol` ≈ 0.5 Angstrom is the global default (`--tether_tol 0.5`) and a good choice for scaffold work.** A looser tolerance (e.g. `2.0` Angstrom) can leave the penalty inactive in a flipped geometry; keep it around `0.5` Angstrom for scaffolds.
- **Do not over-tune.** With the rigid triad, the result was essentially *insensitive*
  to further tightening `tol` (0.5 -> 0.2 -> 0.1 all gave ~0.7-0.8 Angstrom) and to
  raising `k` (k=10 -> 100 slightly *worsened* RMSD and degraded affinity as strain
  was added), and did not change with exhaustiveness. The ~0.7 Angstrom residual is a
  stable equilibrium between the anchors and the pocket, not a knob to grind down.
- **Moderate `k` (~10) is the sweet spot.** Cranking `k` higher fights the pocket's
  own energy minimum and only adds strain (visible as a worse reported affinity).

## Worked example (1iep)

Using the `example/basic_docking` case (imatinib + Abl kinase), tether the first
movable ligand atom (index `0`) toward a reference point, with a firm force
constant:

```bash
vina \
  --receptor example/basic_docking/solution/1iep_receptor.pdbqt \
  --ligand   example/basic_docking/solution/1iep_ligand.pdbqt \
  --center_x 15.190 --center_y 53.903 --center_z 16.917 \
  --size_x 20 --size_y 20 --size_z 20 \
  --seed 42 --exhaustiveness 8 \
  --tether_atom 0 --tether_x 16.7 --tether_y 45.9 --tether_z 14.9 \
  --tether_k 10.0 --tether_tol 1.0 \
  --out 1iep_tethered_out.pdbqt
```

On startup Vina prints a confirmation line so you can verify the correct atom was
resolved and where it currently sits:

```
Tether added: atom 0 at current coords (16.6, 51.81, 14.798) tethered to reference (16.7, 45.9, 14.9) with k=10 tol=1
```

## How to interpret results

- **The atom is pulled toward the reference, but settles just *outside* the
  tolerance.** Because the penalty is flat-bottomed, it only acts when `d > tol`.
  The atom comes to rest where the penalty gradient balances the real binding
  forces — typically just beyond `tol`. Increasing `--tether_k` pulls the atom
  closer to the tolerance edge; it will not force the atom inward past `tol`.

- **The reported affinity is penalty-free.** The penalty biases the search
  geometry only; it is *not* added to the `REMARK VINA RESULT` score. The reported
  binding energy is a clean re-score of the final pose. This means a restrained
  pose may report a *worse* (higher) affinity than the unrestrained best pose —
  that is the honest binding cost of forcing the ligand into the restrained
  position, not a bug. If you pull the ligand far out of its natural pocket, expect
  the reported affinity to reflect that as a genuinely poor score.

## Notes and constraints

- **Atom indices are 0-based** and count over the ligand's *movable* atoms in
  Vina's **internal branch-tree (`ROOT`/`BRANCH`) order**, which in general
  differs from the `ATOM`/`HETATM` line order in the input PDBQT. Because hand-picked
  indices are brittle across re-prepared files, prefer `--tether_reference`
  (coordinate-based resolution) over `--tether_file`. Duplicate restraints on the
  same movable atom or negative force constants/tolerances are rejected with an error.
- **The reference coordinate must lie inside the search box.** A reference outside
  the grid box will drag the atom against the box boundary and produce meaningless
  results.
- The ligand must be loaded before the tether is applied (the CLI handles this
  ordering automatically). Without any tether flags, behavior is identical to stock
  Vina.
