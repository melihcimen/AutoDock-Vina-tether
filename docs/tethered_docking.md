# Tethered Docking

## What it does

Tethered docking lets you restrain a single ligand atom toward a fixed reference
coordinate during the search. A **flat-bottom quadratic penalty** is applied: as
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
| `--tether_tol` | `2.0` | Tolerance radius (Angstrom). No penalty is applied within this distance of the reference. |

These options appear under **Tethering (optional)** in `vina --help_advanced`.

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

- **Atom indices are 0-based** and count over the ligand's *movable* atoms (the
  `ATOM` records in the ligand PDBQT, in file order). Index `0` is the first movable
  atom. An out-of-range index is rejected with an error.
- **The reference coordinate must lie inside the search box.** A reference outside
  the grid box will drag the atom against the box boundary and produce meaningless
  results.
- The ligand must be loaded before the tether is applied (the CLI handles this
  ordering automatically). Without any tether flags, behavior is identical to stock
  Vina.
