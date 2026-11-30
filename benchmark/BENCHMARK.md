# PLB congeneric-series benchmark — durable regeneration kit

> **Quoting a result? Read [`HEADLINE.md`](HEADLINE.md) first.** It holds the current canonical numbers,
> the metric and refusal-accounting definitions, and a table of every retracted number with the reason.
> This file describes *how the benchmark is regenerated*; HEADLINE.md says *what it currently shows*.

## THE CANONICAL CONFIGURATION (frozen, VS9)

Any number quoted as "the benchmark result" is produced in **exactly** this configuration. Deviations
must be labelled as such.

| setting | canonical value |
|---|---|
| engine | **CUDA** (`Vina-GPU-2-1-CUDA`) |
| ligand prep | **Meeko** (`mk_prepare_ligand.py -i <id>.sdf -o <id>.pdbqt`), from **SDF** |
| RILC-BFGS | **`--rilc_bfgs 0`** (mandatory — RILC is stock-broken) |
| threads | **explicit `--thread 8000`** (the CUDA binary requires it) |
| seed | **explicit `--seed <S>`, always** — never rely on `auto_seed()` |
| box | **`definitions/tight_boxes.txt`** — changed from `boxes.txt` by the VS10 pre-registered rule (see below). `boxes.txt` is retained as the record of the superseded box. |
| benchmark set | the **frozen** `definitions/<target>_c0_members.txt` (K=8 per cluster) |
| **PRIMARY metric** | **whole-molecule heavy-atom RMSD** (`obrms -f <id>.sdf <pose>.mol2`, in-place, no `-m`), success at **2.0 Å**. This is what VS6 used and what the reference paper's Eq. 4 success is defined on. |
| **SECONDARY metric** | **rigid-core RMSD** (absolute receptor frame, no superposition) |
| reporting | **both metrics always side by side** — they disagree on real members (correct core, wrong tail) |

**On ligand prep:** obabel prep (`--prep obabel`) was tested in VS7/VS8 and **is not the canonical path**.
It differs at the margin: identical heavy atoms, identical AutoDock types and identical coordinates, but
it writes **all partial charges as zero** and yields **one fewer torsion per ligand**. Its effect on blind
success is not a single number — measured across the {engine × metric} cells it is 0, +1, **−2**, 0, with
the −2 falling in {CUDA, rigid-core}, i.e. the canonical engine (see `../VS8_RESULTS.md` §2.4). Use Meeko.

**Seeding is not optional.** VS6's headline was run unseeded and its poses are therefore permanently
unreproducible; that is the single most expensive mistake in this project's history.

---


The working scratchpad has been wiped **three times** (during VS5, VS7 and VS8). Everything needed to
rebuild this benchmark therefore lives here, in git. **A clean checkout of this repo plus the PLB data
directory is sufficient** — nothing below depends on a scratchpad.

## Durable inputs (not in this repo — vendored upstream data)

`$HOME/tether_benchmarks/plb/data/<target>/` containing:
- `01_protein/crd/protein.pdb` — the receptor
- `02_ligands/ligands.sdf` — the congeneric series, crystal poses, one record per ligand titled by id

`definitions/plb_checksums.txt` records the md5 of both files for all 9 targets. **Check these first**
if a regenerated number disagrees with a recorded one — a changed input is the cheapest explanation.

## Regenerate

```
benchmark/stage_plb.sh <outdir> [--prep meeko|obabel] [--plb <dir>] <target>...
# e.g. all nine, in the VS6 configuration:
benchmark/stage_plb.sh /tmp/bench --prep meeko cdk8 eg5 mcl1 p38 pde2 pfkfb3 shp2 syk tnks2
```

Per target this writes `receptor.pdbqt`, `sdf/`, `mol2/`, `ligs/` (pdbqt), `box.txt`, `db.mol2`,
`clusters.txt`, `cores/`, `c0_members.txt`.

### The exact command lines

| step | command | tool |
|---|---|---|
| receptor | `awk '/^ATOM/' protein.pdb` → `obabel -ipdb - -O receptor.pdbqt -xr -p 7.4` | obabel (C++) |
| split ligands | `obabel ligands.sdf -O lig.sdf --split` (names by SDF title) | obabel (C++) |
| ligand mol2 | `obabel <id>.sdf -O <id>.mol2` | obabel (C++) |
| ligand pdbqt (**default**) | `mk_prepare_ligand.py -i <id>.sdf -o <id>.pdbqt` | **Meeko — standing exception, outside the pipeline** |
| ligand pdbqt (alt) | `obabel <id>.sdf -O <id>.pdbqt` | obabel (C++) |
| cluster | `vina --cluster_ligands --rigid_core --sim 0.7 --database db.mol2 --out_clusters clusters.txt --core_dir cores/` | **vina (C++)** |
| benchmark set | first 8 `member` lines of `# cluster 0` | awk |

**Prep from SDF, never from the `ar`-bond mol2** that `--prepare_batch` emits — Meeko (RDKit) cannot
kekulize it. `--core_dir` must already exist. `--sim 0.7` is the clustering similarity used throughout.

### Box formula

Union bounding box of **all ligand heavy atoms**, centre = bbox centre, size = longest extent + 20 Å,
cubic, capped at 40 Å. The heavy-atom bbox is prep-independent (Meeko and obabel give identical boxes),
and the resulting values are frozen in `definitions/boxes.txt` so a rerun can be checked exactly.

#### Provenance and honest limitations of this formula (VS10)

**Origin.** The `+20 Å, cap 40` rule enters the repo with the VS8 durability kit — the commit whose
subject is *"VS8 Phase 1: durable benchmark regeneration kit (scratchpad has been wiped 3x)"*, tree
`63e6973` (`bc58aea` as of 2026-11-19; cited as `1954ad6` before the 2026-10-08 history rewrite, which
stripped `Co-Authored-By` trailers and changed every commit hash while leaving trees and dates
untouched — audit finding O-4). Resolve it with
`git log --all --format='%h %T %s' --grep='VS8 Phase 1'`. It was carried forward from the pre-VS8
scratchpad staging and **has no recorded derivation**. It was never justified against an external
protocol.

**It is not validated against the reference paper.** No copy of the ssBind reference (Kubincová &
Çınaroğlu) is present on this machine, and no box protocol is recorded in any local document. **Whether
this formula matches the reference protocol is therefore unknown, and is not guessed here.**

**How empty these boxes are.** The congeneric series all bind the same site, so the *union* extent is
essentially the single-ligand extent — the box is large because of the +20 Å margin, not the series
spread. By volume the boxes are **90–95% empty**:

| target | box (Å) | union extent | largest single ligand | empty by volume |
|---|---|---|---|---|
| cdk8 | 32.2 | 12.2 | 12.1 | 95% |
| eg5 | 36.3 | 16.3 | 16.1 | 91% |
| mcl1 | 32.2 | 12.2 | 11.7 | 95% |
| p38 | 37.0 | 17.0 | 16.9 | 90% |
| pde2 | 31.6 | 11.6 | 11.5 | 95% |
| pfkfb3 | 33.1 | 13.1 | 13.1 | 94% |
| shp2 | 34.0 | 14.0 | 13.1 | 94% |
| syk | 35.7 | 15.7 | 15.6 | 92% |
| tnks2 | 35.9 | 15.9 | 15.8 | 91% |

**The box is defined from the crystal ligands, and this must be stated in any write-up.** The sentence
for the paper: *"The docking box is constructed from the bounding box of the crystallographic ligand
poses plus a margin; it therefore encodes knowledge of the binding site that a genuinely prospective
blind screen would not possess, and blind-arm success rates reported here should be read as an upper
bound on prospective blind performance. The same crystal information is used by the template-tether arm,
so the comparison between arms is internally consistent, but neither arm is site-naive."*

### PRE-REGISTERED (VS10, committed before any VS10 run was executed)

**(a) Candidate tight-box rule.** Cubic box centred on the bounding-box centre of the **K=8 benchmark
members'** heavy atoms, side = **longest extent + 5 Å** (i.e. ~2.5 Å clearance per side). This is the
identical construction used for the VS9 Phase-3 tight box, chosen so the two are directly comparable.
(Note the wording "5 Å margin per axis" is ambiguous between +5 total and +5 per side; **+5 total per
axis** is the reading fixed here.) Resulting sides, 79–90% smaller by volume than frozen:

| target | frozen | tight | | target | frozen | tight |
|---|---|---|---|---|---|---|
| cdk8 | 32.2 | **17.1** | | pfkfb3 | 33.1 | **15.5** |
| eg5 | 36.3 | **21.3** | | shp2 | 34.0 | **16.9** |
| mcl1 | 32.2 | **16.7** | | syk | 35.7 | **20.0** |
| p38 | 37.0 | **21.9** | | tnks2 | 35.9 | **18.2** |
| pde2 | 31.6 | **15.8** | | | | |

**(b) Decision rule, fixed in advance.**

> **IF** the blind arm at the tight box exceeds the blind arm at the frozen box by **more than 5
> percentage points pooled** on the **primary metric** (whole-molecule `obrms` @ 2.0 Å, 5 seeds, all 9
> clusters, default search depth), **THEN** the frozen box is judged under-converged and the canonical
> box changes to tight. **OTHERWISE** the frozen box stands.

*Justification for N = 5 points:* the pooled cell has n = 360 runs, giving a binomial standard error of
≈ 2.5 points at p ≈ 0.35, so 5 points is ≈ 2 SE — large enough not to fire on sampling noise, yet far
below the 18-point seed range VS9 observed, so a real box effect of practical size would still trigger it.

*Separate diagnostic, not part of the decision:* if blind at {frozen box, increased search depth}
approaches blind at {tight box, default depth}, the limiting factor is **search adequacy**, not box size
per se, and that will be reported as such regardless of which way the box rule resolves.

### OUTCOME (VS10 Phase 2): the rule fired — canonical box is now TIGHT

Blind arm, 9 clusters, K=8, primary metric, default depth: **frozen 123/360 = 34% → tight 212/360 = 59%,
a +25-point gain**, five times the pre-registered 5-point threshold. The seed spread collapsed from
**18 points to 4 points**, the signature of a search that has converged. Increased search depth at the
frozen box reached only 45%, so **the box — not search depth — was the dominant limiting factor**, though
both were inadequate.

Consequence for the headline: the tethered arms are box-insensitive (self-tether +1 pt, crystal-template
−1 pt) while blind gained +23 pts, so the **blind-to-crystal-template gap narrowed from 49.5 to 25.8
points**. Roughly half of the previously reported effect was an artifact of an oversized box. See
`../VS10_RESULTS.md`.

### PRE-REGISTERED (VS11, committed before any VS11 run was executed)

**Why this exists.** VS10 moved the canonical box to *tight* = K=8 extent **+5 Å total per axis**, i.e.
only **~2.5 Å clearance per side**. That is tighter than the common Vina site-docking convention (~5 Å
clearance per side). If a box is too small for the ligand to reorient, the blind arm is being
**constrained rather than converged**, and its 58% would be inflated by what amounts to a soft positional
tether. This section fixes the test before running it.

**(a) Geometry of the K=8 benchmark members** (`definitions/k8_geometry.txt`). Distances are computed
over the atoms **the engine actually constrains** — the pdbqt atoms, i.e. heavy atoms *plus polar
hydrogens*, since the Vina grid bounds those too. The heavy-atom-only values from the SDF are recorded
alongside; they differ by **< 1 Å** on every target, so the choice does not move any conclusion below.
(Note that the +5 Å tight construction was itself built on the pdbqt basis; `union longest + 5` reproduces
`tight_boxes.txt` exactly, centres included.)

| target | tight side | K=8 union longest side | max interatomic distance | (heavy-atom only) |
|---|---|---|---|---|
| cdk8 | 17.143 | 12.143 | **15.058** | 14.148 |
| eg5 | 21.312 | 16.312 | **16.493** | 16.493 |
| mcl1 | 16.673 | 11.673 | **12.929** | 12.929 |
| p38 | 21.940 | 16.940 | **17.107** | 16.768 |
| pde2 | 15.799 | 10.799 | **11.494** | 11.494 |
| pfkfb3 | 15.495 | 10.495 | **12.894** | 12.895 |
| shp2 | 16.914 | 11.914 | **12.660** | 12.660 |
| syk | 20.047 | 15.047 | **17.499** | 17.500 |
| tnks2 | 18.222 | 13.222 | **13.498** | 12.885 |

The union bounding box is systematically *smaller* than the longest single-ligand dimension — a molecule
lying diagonally in the site has a longest dimension exceeding its own axis-aligned extent. A box sized
from the union extent therefore under-provides for rotation by construction.

**(b) Rotational containment check — the geometric criterion, independent of any success rate.** A cubic
box of side *S* contains a rigid body of longest dimension *D* at **arbitrary orientation** iff *S ≥ D*
(the body sweeps a sphere of diameter *D* about its own centre). Result:

| target | S (tight) | D (max interatomic) | clearance | verdict |
|---|---|---|---|---|
| cdk8 | 17.143 | 15.058 | **+2.085** | PASS |
| eg5 | 21.312 | 16.493 | +4.819 | PASS |
| mcl1 | 16.673 | 12.929 | +3.744 | PASS |
| p38 | 21.940 | 17.107 | +4.833 | PASS |
| pde2 | 15.799 | 11.494 | +4.305 | PASS |
| pfkfb3 | 15.495 | 12.894 | **+2.601** | PASS |
| shp2 | 16.914 | 12.660 | +4.254 | PASS |
| syk | 20.047 | 17.499 | **+2.548** | PASS |
| tnks2 | 18.222 | 13.498 | +4.724 | PASS |

**No target fails**, so the tight box is not *physically* prohibiting reorientation of any benchmark
member, and no box change is forced on geometric grounds alone. It is however close on three targets:
cdk8, syk and pfkfb3 retain only ~2.1–2.6 Å of *total* slack, i.e. ~1.0–1.3 Å per side of translational
freedom for a worst-case-oriented ligand. Containment is not the same as free sampling, which is why the
empirical test in (d) is still run.

**(c) The middle box** (`definitions/middle_boxes.txt`), pre-registered on convention + geometry only:
side = **max interatomic distance + 10 Å** (5 Å clearance per side, the common Vina site-docking
convention), centre **identical to the tight box centre** so that *box size is the only variable*. If a
side came out larger than the frozen box it was to be capped at the frozen value; **no target was capped.**

| target | tight | **middle** | frozen | | target | tight | **middle** | frozen |
|---|---|---|---|---|---|---|---|---|
| cdk8 | 17.143 | **25.058** | 32.153 | | pfkfb3 | 15.495 | **22.894** | 33.095 |
| eg5 | 21.312 | **26.493** | 36.330 | | shp2 | 16.914 | **22.660** | 34.047 |
| mcl1 | 16.673 | **22.929** | 32.250 | | syk | 20.047 | **27.499** | 35.671 |
| p38 | 21.940 | **27.107** | 36.961 | | tnks2 | 18.222 | **23.498** | 35.857 |
| pde2 | 15.799 | **21.494** | 31.552 | | | | | |

**(d) Decision rule, fixed in advance.**

> **IF** the blind arm at the **middle** box differs from the blind arm at the **tight** box by **more
> than 5 percentage points pooled** (in **either** direction) on the **primary metric** (whole-molecule
> `obrms` @ 2.0 Å, 5 seeds — 42, 7, 1234, 99, 2718 — all 9 clusters, K=8, default search depth),
> **THEN** the tight box is judged to be materially affecting blind docking beyond what its geometry
> predicts, and the canonical box changes to **middle** — the convention-based box being the defensible
> one to report once the choice is shown to matter. **OTHERWISE the tight box stands.**

*Justification for N = 5 points:* identical cell size to VS10 (n = 360), binomial SE ≈ 2.6 points at
p ≈ 0.59, so 5 points is ≈ 2 SE — above sampling noise, below any effect of practical size.

**Direction disclosure, recorded before running.** A *downward* move at the middle box (blind < 58%) is
the outcome that **helps this project's headline**: it would restore part of the blind-to-template gap
that VS10 removed. That is precisely why the threshold is numeric, symmetric, and committed here first.

*Diagnostic, explicitly NOT part of the decision:* seed spread is reported for all three boxes. A large
spread at the middle box would indicate the VS10 under-convergence signature rather than an unfair tight
box. This is reported as interpretation; **it does not modify the rule above**, and a small spread at the
tight box is not on its own evidence that the tight box is correct — an over-constrained search is also
reproducible.

### OUTCOME (VS11 Phase 2): the rule did NOT fire — the canonical box remains TIGHT

Blind arm, 9 clusters, K=8, primary metric, default depth, 5 seeds: tight **212/360 = 58.889%**,
middle **196/360 = 54.444%**. **|difference| = 4.444 points, below the 5.000-point threshold**, so the
tight box stands. Seed spread scales monotonically with box volume (tight 4.2 → middle 12.5 → frozen 18.1
points), i.e. the middle-box drop carries the under-convergence signature rather than indicating the tight
box was unfair. Rotational containment passed on all 9 targets in Phase 1, so the tight box is not
restricting reorientation. See `../VS11_RESULTS.md`.

**Known engine gap (VS11):** `--tether_resolve_tol` (CPU default 0.3 Å, added in VS3 because that guard is
too strict for real analog transfer) **is not implemented on the CUDA build**, which is hard-wired at
0.3 Å. This drives the ~46% tether-refusal rate in the rule-selected-template arm.

## Frozen definitions (`definitions/`)

- `boxes.txt` — `target  center_x center_y center_z size` (cubic), all 9 targets. **Superseded** (VS10).
- `tight_boxes.txt` — the VS10 canonical box (K=8 union extent + 5 Å).
- `middle_boxes.txt` — the VS11 pre-registered candidate (max interatomic + 10 Å).
- `k8_geometry.txt` — per-target and per-member K=8 geometry backing the VS11 pre-registration.
- `<target>_clusters.txt` — full clusterer output: cluster sizes, core/rigid-core atom counts,
  signatures, and every member id.
- `<target>_c0_members.txt` — **the K=8 benchmark set** per target (first 8 members of cluster 0).
- `plb_checksums.txt` — md5 of each target's `ligands.sdf` and `protein.pdb`.

Regenerating with `--prep meeko` reproduces the boxes and cluster statistics recorded here exactly
(verified VS6 → VS7 → VS8).

## Docking invocations used by the benchmark

```
# CPU (ground truth; --scoring is honoured ONLY here)
vina --receptor receptor.pdbqt --ligand ligs/<id>.pdbqt --scoring {vina|vinardo} \
     --seed <S> --cpu 8 --center_x .. --center_y .. --center_z .. --size_x .. --size_y .. --size_z ..

# CUDA (batch; --thread is REQUIRED, --rilc_bfgs 0 is MANDATORY, --scoring is NOT EXPOSED)
Vina-GPU-2-1-CUDA --receptor receptor.pdbqt --ligand_directory ligs --output_directory out \
     [--ref_dir refs --out_table results.csv] [box] --thread 8000 --rilc_bfgs 0 --seed <S>
```

Success is measured two ways, and they are **not** interchangeable:
- **whole-molecule** heavy-atom RMSD to the crystal pose — `obrms -f <id>.sdf <pose>.mol2` (in-place,
  no `-m`). This is what VS6 used.
- **rigid-core** RMSD — extract each pose's core coordinates in the absolute receptor frame with a
  self-referential `vina --prepare_tether --prepare_batch --ref P --analogs P --scaffold_mol2
  cores/cluster_0_rigidcore.mol2`, then compare coordinate sets in place. This is what VS7 used.
A pose can have a correct core and a wrong tail, so the two metrics disagree on real members.

## Known non-regenerable items

See `../VS8_RESULTS.md`. In short: the *definitions* are now durable, but individual **docked poses**
from past milestones are not — a GPU rerun is only reproducible when the seed was recorded, and VS6's
runs did not record one.
