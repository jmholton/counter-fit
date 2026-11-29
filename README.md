# counterfeit — Ground Factory Pipeline

Iteratively optimize a crystal structure model to near-perfect geometry while
maintaining a reasonable fit to X-ray data.

**Strategy:** Run `phenix.refine` with a heavily down-weighted X-ray term
(`wxc_scale=0.1`) so geometry restraints dominate.  Each cycle: validate with
MolProbity, update harmonic hold-back restraints on atoms that are getting
worse, then add or tighten one geometry-correction restraint per outlier type.
Repeat until the weighted energy score converges (target wE < 9).

Every cycle refines the same starting model, and sigmas change gradually
(÷1.5 for the worst outliers, ×1.01 for everything else), because the system
is prone to instability.  Changes are never undone: if wE goes up, something
else needs more restraint, and the next cycle gives it that.  With
`backoff=1` the steps get smaller instead while wE is not improving
(Back-off, below).

---

## Pipeline scripts

### `ground_factory_runme.com`

Main orchestrator.  Runs the iterative phenix loop and calls all sub-scripts.

```
ground_factory_runme.com  model.pdb  data.mtz  [options]

  maxcycles=N        max iterations (default 300)
  maxadd=N           new restraints added per outlier type per cycle (default 1)
  wxc=0.1            X-ray coordinate weight scale
  wxu=0.05           X-ray ADP weight scale
  prefix=start       phenix output prefix  (start_001.pdb, start_002.pdb …)
  srun=1             submit phenix jobs via "srun -p debug" (1 = yes)
  propagate=0        if 1, each iteration refines from previous output
  snap_interval=0    if >0, run a full-weight snap iteration every N cycles
  snap_wxc=1.0       wxc_scale for snap iterations
  fudgeify=0         if 1, use fudgeify.py instead of reweight_opts for
                     phenix_fudge.eff (recommended for new runs)
  crowbars=N         with fudgeify, clashes and contacts crowbarred per cycle,
                     each (default maxadd; 0 = no crowbars)
  bonds=N  angles=N  torsions=N  planes=N
                     with fudgeify, outliers of that kind restrained per cycle
                     (default maxadd; torsions include CB deviations, planes
                     include the impropers that stand in for peptide planes)
  cdl=True           phenix conformation-dependent library in molprobify scoring
  cdl_interp=1       CDL ideals interpolated between phi/psi bins
                     (cdl_interp.py); 0 = binned, as the Challenge scorer
  refine_cdl=False   CDL in phenix.refine (CDL undoes backbone bond edits, so
                     fudgeify passes the scorer's targets on instead)
  fixweights=1       fix phenix's X-ray weights at iteration 001's values
                     (see below); 0 = phenix recomputes them every macro-cycle
  fix_wxc=X          with fixweights=1, pass X as fix_wxc instead of iteration
                     001's wxc × wxc_scale (snap iterations: X × snap_wxc / wxc)
  omegas=N           with fudgeify, omegas restrained per cycle (default maxadd)
  omega_esd=X        phenix's sigma for every omega, degrees (phenix 5;
                     molprobify scores at 4.01)
  overrides=file     TORSION OVERRIDE file — genuine outliers that must not
                     be tightened (see OVERRIDE policy below)
  backoff=0          if 1, smaller steps after an iteration that does not
                     beat the best wE so far (see Back-off below)
  backoff_max=4      most halvings (maxadd 3 → 1, crowbars 30 → 2, sigma/1.03)
  scorer=molprobify  molprobify_runme.com, or wE_v2: wE_v2.py, the same
                     score and files in a quarter of the time (needs
                     fudgeify=1 and engine=phenix)
  clashsplit=1       with scorer=wE_v2, the clash term is scored per
                     conformer (see wE_v2.py below); 0: all alternates at
                     once, as the Challenge scorer
  rotarama=0         if 1 (with fudgeify), rotamer and Ramachandran items
                     below rr_cut % are restrained toward the nearest
                     conformation scored >= rr_fav % (see Rotamers and Rama
                     under fudgeify.py); residues in the override file are
                     left alone
  rotas=N ramas=N    with rotarama, residues restrained per cycle (default maxadd)
  rr_cut=2 rr_fav=5  with rotarama, the score (%) below which a residue is
                     chosen, and the score of the conformation it is pulled to
  graduate=0         if 1 (with rotarama), a rotamer/Rama restraint the data
                     refuse becomes an override (see Graduation below)
  grad_picks=3 grad_max=1 grad_retry=30 grad_force=0.2 grad_k=10 grad_abs=5
                     with graduate: picks before a trial, trials per iteration,
                     iterations before an accepted residue is tried again, the
                     trial's forcing sigma (°) and its thresholds
  prepass=0          if 1 (engine=phenix, fixweights=1), each iteration's model
                     is first refined as overlapping regions in small boxes, and
                     the full-body refinement starts from the stitched result
                     (see Region pre-pass below)
  pp_nreg=16 pp_overlap=4 pp_cycles=5 pp_nproc=16
                     with prepass: regions, overlap (Å), box macro-cycles,
                     boxes refined at once
```

**Region pre-pass** (`prepass=1`, `prepass.py`).  Before each iteration's full-body
phenix.refine, the model it refines from is split into `pp_nreg` compact regions
(k-means over every residue, waters included; made once, from the start model, in
`prepass_regions_*`).  Each region, together with the residues within `pp_overlap` Å
of it, is refined in its own P1 box: a block of the whole model's map grid wide
enough for the region plus a 3.5 Å fixed shell and a 0.5 Å margin, holding every
symmetry copy near the region as fixed atoms, against masked add-back data (the whole
model's (Fo − |Fmodel|)·exp(iφ) map, zeroed beyond 3 Å of the refined atoms, plus the
box model's own Fcalc) (`region_box.py`).  All boxes refine at once in one
phenix.python session (`lean_box.py`: phenix.refine's own model and restraints, the
iteration's restraint files filtered to the box (edits with a symmetry operator are
dropped), its fixed weights, ml target, `pp_cycles` macro-cycles of sites and B, the
fixed atoms as a constant structure-factor term, no scaling, bulk solvent or
statistics).  Only each region's own residues go back into the model
(`region_stitch_box.py`), and the full-body refinement starts from that model, so
fudgeify learns its restraints along the pre-pass path.  The holdme then holds its
atoms at the stitched positions (phenix's reference_coordinate_restraints hold the
input).  A failed pre-pass is logged and the iteration refines from its own start.
Logs: `prepass_NNN.log`, `prepass_NNN/` (stitched.pdb, box_g*.log, lean_box.log,
lean_*.log, stitch.log).  Mac1 4-member ensemble (11,405 atoms, 16 regions, 4 Å
overlap): 101 s for the boxes and 282 s for their refinement on 16 CPUs, against
≈ 1,230 s for one 5-cycle full-body refinement.

**Outputs**

| File | Description |
|------|-------------|
| `start_NNN.pdb` | phenix model each iteration |
| `itr_vs_energy.txt` | weighted energy vs iteration number (`snap`, `snap_reverted` tags) |
| `phenix_holdme.eff` | harmonic positional restraints (good atoms held back) |
| `phenix_fudge.eff` | geometry-correction restraints (problem atoms) |
| `refmac_opts.txt` | same restraints in REFMAC external format |
| `fudge_table.txt` | fudgeify state: sigma history across cycles |
| `start_NNN_crowbars.txt` | contacts each crowbar switches off or weakens in phenix |
| `ground_factory.lock` | host and PID of the run using this directory |
| `fixed_weights.txt` | wxc and wxu from iteration 001, unscaled (kept on a restart) |
| `backoff.txt` | with `backoff=1`: iteration, wE, best wE, level, fudgeify's arguments |
| `fmodelme.pdb` | final model after REFMAC B-factor convergence |
| `nonoise.mtz` / `simplenoise.mtz` | ideal / ~3%-noisy structure factors, at the resolution of the input mtz |

**Loop per iteration**

1. `phenix.refine` with `wxc_scale=0.1`
2. `molprobify_runme.com` → weighted energy, fullgeo file, restraint
   proposals (`refmac_opts_*.txt`, read by steps 3 and 4); with
   `scorer=wE_v2`, `wE_v2.py` and then `fudgelists_runme.com`
3. `redo_harmonics_runme.com` → update `phenix_holdme.eff`
4. `reweight_opts_runme.com` → update `refmac_opts.txt`; writes `phenix_fudge.eff`
   (overwritten by fudgeify when `fudgeify=1`; skipped with `scorer=wE_v2`)
5. `fudgeify.py` (if `fudgeify=1`) → update `fudge_table.txt`, overwrite `phenix_fudge.eff`
6. 1 % sigma escalation on all entries in `refmac_opts.txt`

The loop stops at `maxcycles`, or when phenix, molprobify or fudgeify fails.
The final REFMAC step starts from the iteration with the lowest wE in
`itr_vs_energy.txt` (the last one if none is readable).

**X-ray weights.**  phenix normally recomputes its X-ray weights (wxc, wxu)
every macro-cycle from gradient norms, and a new or tightened restraint can
change them more than tenfold from one iteration to the next (7KR0: wxc 23 →
334), which undoes the down-weighting.  With `fixweights=1` they are fixed
at their averages over iteration 001's macro-cycles (in `fixed_weights.txt`),
and every later iteration passes `fix_wxc = wxc × wxc_scale` (phenix ignores
`wxc_scale` once wxc is fixed) and `fix_wxu = wxu` (phenix still applies
`wxu_scale`).  phenix's default target is least-squares for the first two
macro-cycles and ml after, with weights ~10× apart, so every iteration uses
`main.target=ml`.  An existing `fixed_weights.txt` is kept: a run started
with a carried `default.geo` and `start_001.log` (no reference run) has its
`start_001.log` overwritten by iteration 001, run at the fixed weights, so
re-reading it on a restart would scale wxc by `wxc_scale` twice.

**Back-off.**  The number of restraints added or tightened per cycle is
otherwise fixed, however small the outliers have become, and an entry that is
not picked relaxes only 1 % per cycle.  With `backoff=1` the step follows
progress: after each iteration is scored, one that beats the best wE so far
takes back one halving (level − 1, not below 0), any other adds one (level
+ 1, up to `backoff_max`).  At level n every count (maxadd, crowbars, bonds,
angles, torsions, planes, omegas) is divided by 2^n and rounded, at least 1,
and fudgeify divides sigma by 1 + 0.5/2^n instead of 1.5 (`tighten=`).  With
`propagate=1` the next iteration starts from the best model so far.  A
restart resumes the level and the best model from `backoff.txt` and
`itr_vs_energy.txt`.

---

### `molprobify_runme.com`

Runs the full MolProbity validation suite and computes the weighted energy score:

```
energy = Σ (deviation/sigma)²
```

weighted by a Gaussian-population correction so that rare large deviates count
more than routine ones.  Writes a `*_fullgeo.txt` file — one line per outlier
in the format:

```
TYPE  energy  delta  obs  ideal  sigma | atom1 altid resname chain resi - atom2 …
```

Ideal values come from `phenix.geometry_minimization`, with CDL on unless
`cdl=False` is given (ground_factory passes its own setting).

This is molprobify v2 (22 Oct 2026), with this repository's changes to v1
(`cdl=`, `cdl_interp=`, symmetry-mate contacts, `altecode`).  v2 changes
only the weighted energy: every outlier of a category counts, each weighted
by its probability of not being noise, erf(z/√2)^N (v1 counted the worst of
each category only); a C-beta deviation is a 3D distance (a chi deviate
with 3 degrees of freedom, sigma 0.032 Å); nonbond energy is per unit
occupancy; Rama and rotamer energies are z².  The files fudgeify reads are
the same as v1's, so only the logged wE changes.  The Challenge scorer
(`~/Develop/molprobify_runme.com`) is v1, and runs before 16 Nov 2026
logged v1 wE.

Types: `NONBOND`, `BOND`, `ANGLE`, `TORSION`, `PLANE`.  A contact with a
symmetry mate ends in `symop=<op>`: the `.geo` `sym.op.`, applied to the
second atom.  Every restraint made from such a contact carries the operator
(`symmetry_operation` for phenix, `symm y` for REFMAC, with the explicit
operator in a trailing `! symop` comment).

---

### `wE_v2.py`

A Python port of molprobify v2, run in-process under `phenix.python`:
the same wE, and with `outprefix=P` the same `P_fullgeo.txt`,
`P_clashes.txt` and `P_cbetadev.log` (byte-identical on 9 test models),
in about a quarter of the time (1aho 8 s instead of 32 s, Mac1 15 s
instead of 45 s).  It writes none of molprobify's `refmac_opts_*.txt`
proposals; `fudgelists_runme.com` makes the ones the factory needs.
One difference from molprobify v2: a Rama override matches its residue number
(molprobify matches residue number mod 64, 1aho's length, so on a longer protein
it misses its residue and drops residue n+64's); for 1aho nothing changes.

The clash term, as MolProbity's clashscore, strips every H from a copy of the
model, rebuilds them with reduce and runs probe, so every model is scored with
the same H whatever H it comes with.  With 3 or more alternates at once reduce's
H placement falls back to a crude one and makes clashes that are not in the
model (on the Mac1 4-member ensemble, two thirds of its CLASH term), which
fudgeify then crowbars on their heavy atoms.  `clashsplit=1` runs clashscore
once per altloc letter, on that letter's atoms plus the blank ones, and joins
the clashes (probe never pairs different letters, so the pairs are the same;
a clash between two blank atoms can come from every letter's run and is kept
once, with its worst overlap).  It needs the in-process backend.

```
phenix.python wE_v2.py model.pdb  [cdl=True]  [cdl_interp=0]  [clashsplit=0]
                       [overridefile=overrides.txt]  [outprefix=P]
```

---

### `fudgelists_runme.com`

```
fudgelists_runme.com P  [sigma_fudge=3]
```

Rebuilds, from `P_fullgeo.txt`, `P_clashes.txt` and `P_cbetadev.log`, the
outlier lists molprobify writes with `writefudge=1`
(`refmac_opts_{declash,debump,fixbond,fixang,fixCBdev,fixtorsion}.txt`),
with molprobify v2's own code, copied line for line.  `redo_harmonics`
holds the atoms named in them, so `phenix_holdme.eff` comes out the same
with either scorer.  `refmac_opts_fixplanes.txt` is left empty:
redo_harmonics takes no atoms from plane lines.

---

### `redo_harmonics_runme.com`

Compares the starting model to the current iteration output.  Atoms that became
worse (appeared in bad-atom lists for the first time) get harmonic positional
restraints (`sigma = 0.1 Å`) in `phenix_holdme.eff` so the X-ray term cannot
pull them further from ideal geometry.  Waters that drifted > 0.1 Å are also
restrained.  When both atoms of a crowbar (a `NONBOND` entry in
`fudge_table.txt`) are held, both are released, since the crowbar could not
move either.

---

### `reweight_opts_runme.com`

Reads `refmac_opts_debump.txt` / `refmac_opts_fix*.txt` (REFMAC external
restraint proposals from molprobify) and builds the working `refmac_opts.txt`.

Sigma-tightening logic:
- Each restraint that still appears as an outlier is tightened by ÷1.5.
- Each restraint that has resolved is escalated by ×1.01 (and eventually dropped
  once sigma ≥ 5 for BOND/NONBOND).
- Sigma floors prevent runaway tightening:

| Type | REFMAC floor | phenix_fudge.eff floor |
|------|-------------|----------------------|
| NONBOND (interval) | 0.1 | — |
| BOND (dist) | 0.001 Å | 0.001 Å |
| ANGLE | 0.01 ° | 0.01 ° |
| TORSION | 0.01 ° | 0.01 ° |
| PLANE | **0.001** (fixed from 1e-7) | 0.001 |
| CBdev | 2.0 ° | 2.0 ° |

Also assembles `phenix_fudge.eff` from individual `phenix_opts_*.txt` files.
When `fudgeify=1`, this file is immediately overwritten by `fudgeify.py`.

---

### `fudgeify.py`

Python replacement for the tcsh/awk fudge-generation logic in
`reweight_opts_runme.com`.  Recommended for new runs (`fudgeify=1`).

Reads a `*_fullgeo.txt` and the matching `*_clashes.txt`; accumulates sigma
state in `fudge_table.txt`; writes `phenix_fudge.eff`.  Each call is one
cycle:

| Event | Action |
|-------|--------|
| One of the worst `maxadd` outliers of its type, not yet in the table | Add: a crowbar at sigma 0.4; a plane at phenix's sigma (it is a second restraint); BOND/ANGLE/TORSION at natural sigma/1.5 (they change phenix's own restraint, so natural sigma would change nothing) |
| One of the worst `maxadd` outliers of its type, already in the table | Tighten: `sigma /= 1.5` (`tighten=X`: X), down to the floors (crowbar 0.01, BOND 0.001, ANGLE and TORSION 0.01) |
| A crowbar chosen again at its floor | Lengthen: `dmin += 0.1` |
| Anything else in the table | Relax: `sigma *= 1.01` |
| NONBOND, BOND or PLANE sigma ≥ 5 | Drop (restraint resolved) |
| BOND, ANGLE or a TORSION phenix already has, relaxed to that restraint's own sigma | Drop: past it the edit would loosen phenix's restraint (own sigma = the scorer's for bonds and angles, `default.geo`'s for dihedrals, so `omega_esd` for omegas). A looser entry that is picked is tightened from that sigma |

**Crowbars** (NONBOND entries) push contacts apart: a phenix bond that only
pushes, flat from `dmin` out to `dmin+2` (`distance_ideal = dmin+1`,
`slack = 1`).  Probe clashes and scored contacts (fullgeo `NONBOND` lines)
are two separate lists, each giving its worst `crowbars` per cycle (default
`maxadd`).  A
hydrogen is replaced by its parent heavy atom, since crowbarring a hydrogen
only bends it, and `dmin` is the parents' contact distance plus the overlap
(plus 0.1 Å per hydrogen replaced, for scored contacts).  Parents that
phenix does not treat as a contact (bonded or angle neighbours) get no
crowbar.

A crowbar goes into phenix's bond graph, so phenix switches off the contacts
between each crowbar atom and the other atom's bonded neighbours (1-3) and
weakens the next shell (1-4, vdW × 0.8).  They are still scored.  Each cycle
`start_NNN_crowbars.txt` lists them under their crowbar, with the crowbar's
current distance and the contact distance, and the log counts how many are
now too close.  Lengthening has no limit, so a contact that never resolves
keeps getting longer; that file shows it.

**Planes.**  fullgeo lists plane deviations per atom without saying which
plane, so fudgeify measures every phenix plane (from `default.geo`) in the
model (`<prefix>.pdb`); a plane is out when an atom is out of it both there
and in the fullgeo score (so overrides apply).  The worst `maxadd` get a
second planarity restraint on the plane's heavy atoms.  phenix refuses a
plane with the same atoms as one of its own, so such a copy drops its
best-fitting atom, and a 4-atom one (a peptide's CA, C, O, N) is restrained
instead by an improper dihedral on the same 4 atoms (0 or 180°, sigma =
the plane's sigma over the 4th atom's distance from the dihedral axis, in
degrees), which is the only way 4 atoms leave a plane.

molprobify scores with phenix's conformation-dependent library on
(`cdl=True`), as the Challenge scorer does, and by default interpolated
(`cdl_interp=1`, below).  Refinement runs with CDL off (`refine_cdl=False`):
CDL sets the C–N, N–CA, CA–CB, CA–C and C–O bonds from phi/psi after the
edits are applied, and again every macro-cycle, so with CDL on in refinement
an edit to one of those bonds does nothing.  Instead fudgeify passes the
scorer's targets on: every cycle each BOND and ANGLE entry takes the scorer's
current ideal from fullgeo, and every other bond and angle whose scorer ideal
or sigma differs from phenix's own (`default.geo`) gets an edit with the
scorer's values, rebuilt each cycle.  So refinement aims at the CDL targets
of the model's current phi/psi.  Runs before 12 Nov 2026 scored with
`cdl=False`, so their wE is not the Challenge scorer's.  Bonds between
symmetry mates are not changed.

phenix takes CDL ideals from the phi/psi bin a residue is in, so they jump at
bin edges.  `mmtbx.conformation_dependent_library.update_restraints` can
interpolate between bins instead (`interpolate=True`), but phenix exposes no
parameter for it, so `cdl_interp.py` turns it on and then runs the program:
`phenix.python cdl_interp.py phenix.command_line.phenix_refine …` (or
`mmtbx.command_line.geometry_minimization`).  ground_factory passes
`cdl_interp=1` to molprobify, which uses it for geometry_minimization, and
uses it for phenix.refine only with `refine_cdl=True`.  molprobify on its
own defaults to `cdl_interp=0`, as the Challenge scorer
(`~/Develop/molprobify_runme.com`) does.

Crowbars between symmetry mates keep the operator (`sym=` in the table,
`symmetry_operation` in the eff).  A torsion phenix already restrains
(found in `default.geo`) is changed in place rather than added, because phenix
refuses duplicate dihedrals; fudge torsions are harmonic (`periodicity = 0`;
phenix's default of 1 means sinusoidal).  Torsions named in `overrides.txt`
are skipped (exact atom match, either direction).

**CB deviations.**  ground_factory turns phenix's `c_beta_restraints` off,
so fudgeify restrains them itself, from `<prefix>_cbetadev.log` (passed as
`cbetadev=`).  Each deviation is scored as (dev/0.05)², as molprobify v1
scores it, and ranked with the fullgeo outliers; the worst `torsions` per cycle get
the pair of pseudo-dihedrals phenix would use (N–C–CA–CB and C–N–CA–CB, ideals
from phenix `c_beta.py`, sigma 2.5), added as new restraints and tightened
like the others.  The N/C–CA–CB torsions in fullgeo are skipped, since these
pairs replace them.

**Omegas.**  The CA–C–N–CA torsions are their own category (`omegas` per
cycle, default maxadd), ranked by molprobify's omega energy: its sigma is 4.01°
where phenix restrains omega at 5°, so an omega phenix calls fine still scores,
and the scored average over all omegas sits at about (5/4.01)² ≈ 1.5.  One per
cycle cannot move that average; ground_factory `omega_esd=X` sets phenix's
sigma for every omega (`pdb_interpretation.peptide_link.omega_esd_override_value`).
Cis peptides are left out.

**Rotamers and Rama.**  phenix restrains neither (its chi restraints are periodic,
so a rotamer outlier can sit in a torsion minimum, and Ramachandran restraints are
off by default), so without help the factory cannot move a residue out of an
outlier.  With ground_factory `rotarama=1`, `rotarama_targets.py` (phenix.python)
lists every rotalyze/ramalyze item scored below `rr_cut` % with the nearest
conformation scored at least `rr_fav` % (a grid search over chis, or phi and psi;
chis written −180..180, as rotalyze evaluates them).  A rotamer target must also be
clash-free: the side chain is built on phenix's ideal residue
(`mmtbx/idealized_aa_residues`, superposed on N, CA, C, the model's hydrogens
carried over), turned to the target, and checked inside the residue (also with any
one chi 15° off, since refinement misses targets) and against the model around it;
a residue with no clash-free Favored rotamer is left alone.  (The nearest Favored
point can be impossible: on Mac1 every "mm" rotamer of Lys29 B puts HD3 1.8–2.0 Å
from HA.)  One line per dihedral:
`ROTA|RAMA energy item TORSION <4 atoms> target sigma 0`.  fudgeify reads it
(`rotarama=FILE`) as two categories, `rotas` and `ramas` residues per cycle,
counted by residue: a picked residue gets all its dihedrals, harmonic, marked
`rr=ROTA` / `rr=RAMA` in the table, and takes its current target each time it is
picked (starting again from the natural sigma when the target is new to the entry).  A chi changes phenix's own restraint (starts at its sigma/1.5, dropped
when relaxed back to it); phi and psi are added (start at 10°, dropped at 30°).
They are picked before the torsion category, so a chi both name gets the rotamer
target.  A residue whose rotamer is restrained or proposed keeps no crowbar between
its own atoms: a crowbar is in phenix's bond graph, and one learned in the old
rotamer hides contacts of the new one (Mac1 Lys29 B: a CA…CD crowbar removed
HA…HD3 from phenix's nonbonded terms, and they sat at 1.7–1.8 Å in the Favored
rotamer).  A residue named in the override file is left alone (a TORSION OVERRIDE on
N/CA/C atoms protects its Rama item, any other its rotamer): a bona fide outlier,
one the data hold, belongs there.  A rotamer/Rama entry is never tightened past
2° (`RR_FLOOR`), counts its residue's picks (`picks=N`), and no other category's
proposal tightens it: the scorer's torsion term can call a rotamer target an
outlier (Mac1 Asp22 A chi2 −76° vs −30 ± 20), and the torsion category then
tightened the entry every cycle, keeping the rotamer target, down to 0.01°, where
its chis bent bonds instead.

**Graduation** (ground_factory `graduate=1`, `grad_step.py`).  A residue the data
hold short of its target is picked again every cycle; its atoms barely move, so the
difference map hardly changes and the factory's own maps show nothing.  You see the
data's objection when you force the geometry.  After scoring each iteration, before
fudgeify, a residue whose rr entries have `grad_picks` picks or more and which the
handler proposes again is tried (`grad_max` per iteration, the highest energy first;
not again for `grad_retry` iterations if the data accept it).  The trial cuts a
sphere out of the iteration's refined model by whole residues (those with an atom
within 5 Å of the residue are refined, those within 5 Å of a refined atom are a fixed
shell), makes local data by the region trick: (Fo − |Fmodel|)·exp(iφmodel) of the
full model as a map, zeroed beyond 3 Å of every refined atom, plus the cut model's
own Fcalc (atoms only).  It then refines the sphere twice with the iteration's own
restraints and settings (no holdme, no bulk solvent, 5 cycles from the model the
iteration refined from): free, without the residue's rr edits, and forced, with
them at σ `grad_force`.  The increase of the largest |mFo−DFc| within 0.8 Å of the
atoms the restraint moves (forced − free, in units of the free map's rms inside the
mask) is compared with every other refined residue's.  Refused (≥ `grad_abs` and
≥ median + `grad_k`·1.4826·MAD of the others, with the forced run on its targets):
TORSION OVERRIDE lines at the free run's angles (each chi, or psi; σ the scorer's,
15° for psi) are appended to overrides.txt and the residue's rr entries leave the
table; the handler then leaves it alone and the scorer drops its rotamer or Rama
item.  An override offers the scorer a second ideal (the lower energy counts) for
that torsion in every conformer of the residue number, and drops the item for every
conformer.  Mac1 Gln118 (rr3 iteration 048): free −78/60/−104°, forced to its
target −72/93/−56°, +41 local rms at its side chain against ≤ +0.9 for every other
residue.  The logged wE drops when a residue graduates (its item leaves the score).
Log: graduations.txt (one line per trial), grad_NNN.log, the trial's files in
grad/NNN_CAT_LABEL/.

**Usage**

```
python3 fudgeify.py  start_006_fullgeo.txt  [maxadd=1]  [crowbars=1]  [outfile=phenix_fudge.eff]
                     [bonds=1]  [angles=1]  [torsions=1]  [planes=1]  [omegas=1]
                     [rotarama=start_006_rotarama.txt]  [rotas=1]  [ramas=1]
                     [table=fudge_table.txt]  [overridefile=overrides.txt]
                     [clashes=start_006_clashes.txt]  [watch=start_006_crowbars.txt]
                     [pdb=start_006.pdb]  [geo=default.geo]
                     [cbetadev=start_006_cbetadev.log]  [tighten=1.5]
```

Key-value arguments (`key=val`) are accepted alongside normal flags.

---

### `make_ss_link.com`

Detects CYS–CYS pairs with SG–SG < 2.6 Å and writes `ss_link.cif` /
`ss_link.eff` using the NEW_SS geometry (CB–SG–SG = 100.2°, not Phenix's
default 104.2°).  Uses `apply_cif_link` because
`geometry_restraints.edits` cannot override SS angles in Phenix 2.1.

---

## Key files created at runtime

| File | Created by | Purpose |
|------|-----------|---------|
| `noocc.eff` | ground_factory (first run) | Disable occupancy refinement; isotropic B for every non-hydrogen atom (phenix refuses riding H in the selection); generate R-free flags |
| `ss_link.cif/eff` | make_ss_link | SS-bond geometry (if SS bonds present) |
| `default.geo` | phenix iteration 001 | Reference geometry for redo_harmonics |
| `fudge_table.txt` | fudgeify | Sigma state across cycles |
| `overrides.txt` | user-supplied before the run, or empty | TORSION OVERRIDE: genuine outliers to skip |

---

## Typical run

```tcsh
cd /my/target/dir
/path/to/counterfeit/ground_factory_runme.com \
    model.pdb  data.mtz \
    fudgeify=1  maxcycles=300  srun=1
```

Resume after interruption: re-run the same command; the pipeline skips
iterations whose `start_NNN.pdb` already exists and picks up from the last
completed one.  A second run in the same directory refuses to start while
`ground_factory.lock` names a live process; delete the lock if that run is
dead on another host.

---

## Notes

- All scripts must be invoked directly (`./script.com`), **not** via
  `tcsh script.com`, so the shebang is honoured.
- MTZ files without R-free flags are handled automatically
  (`data_manager.fmodel.xray_data.r_free_flags.generate = True` in `noocc.eff`).
- phenix refuses a planarity edit with the same atoms as one of its own
  planes (such as the peptide's CA, C, O, N).  reweight_opts skips those;
  fudgeify restrains them with an improper dihedral instead.
- OVERRIDE policy: `overrides.txt` is populated only at the beginning, from
  obvious outliers in obviously good density.  Nothing adds to it during a
  run.
- tcsh has no `2>/dev/null`: inside backticks it either swallows the output
  or fails with "Ambiguous output redirect".  Test for the file first.
