"""
grad_step.py  - James Holton  Nov-26

Graduation of rotamer/Rama restraints the data refuse into overrides (JH 23 Nov: "a graduation path based on
difference map peaks that promotes a data-limited restraint to an override").  ground_factory graduate=1 runs it after
scoring each iteration, before fudgeify.

  phenix.python grad_step.py itr=NNN model=start_NNN.pdb start=MODEL_IT_REFINED_FROM.pdb data=DATA.mtz
      rotarama=start_NNN_rotarama.txt fullgeo=start_NNN_fullgeo.txt [table=fudge_table.txt] [overrides=overrides.txt]
      effs="noocc.eff ss_link.eff phenix_fudge.eff" cifs="ss_link.cif" args="<the factory's phenix.refine settings>"
      [picks=3] [max=1] [retry=30] [force=0.2] [k=10] [abs=5] [cycles=5] [r_refine=5] [r_env=5] [r_mask=3]
      [par=2] [only=A118_,A29B] [log=graduations.txt]

Candidates: a residue whose rotamer or Rama restraint (rr= entries of the fudge table) has been picked `picks` times
or more (fudgeify counts them in picks=) and that the handler proposes again (still below rr_cut), not tried in the
last `retry` iterations; the `max` highest-energy ones are tried (only= names residues to try regardless).

Trial (in grad/NNN_CAT_LABEL/): a sphere cut out of the iteration's refined model by whole residues (every residue
with an atom within r_refine of the residue is refined, those within r_env of a refined atom are a fixed shell);
data = JH's region trick: (Fo - |Fmodel|) exp(i phi_model) of the full model, as a map, zeroed beyond r_mask of
every refined atom, plus the cut model's own Fcalc (atoms only), so the cut model fits it but for the real residual;
two local phenix.refine runs with the iteration's own restraints (effs filtered to the cut) and settings, no holdme,
no bulk solvent, `cycles` macro-cycles from the model the iteration refined from: "free" without the residue's rr
edits (the data and phenix's own restraints) and "forced" with them at sigma=force.  Per residue conformer the largest
|mFo-DFc| within 0.8 A of the atoms the restraint moves (ROTA: side chain beyond CB; RAMA: C O of i-1, N CA C O CB of
i, N of i+1), in units of the free map's rms inside the mask; increase = forced - free.

Verdict: "blocked" if the forced run misses a target by > 5 degrees (something other than the data stops it);
"refused" if the residue's increase >= abs and >= median + k * 1.4826 * MAD of every other refined residue's increase;
else "accepted".  Refused: TORSION OVERRIDE lines (each chi for ROTA, psi for RAMA) at the free run's angles, sigma =
the scorer's (15 for psi, which the scorer does not restrain), are appended to the override file, and the residue's
rr entries leave the table.  Accepted or blocked: its rr entries get trial=VERDICT:NNN.  An override offers the
scorer a second ideal (the lower energy counts) and drops the residue's rotamer or Rama item, for every conformer of
that residue number.  Prints "graduate: N refused" last.
"""
import sys, os, re, shutil, subprocess, time
from statistics import median
import numpy as np
import iotbx.pdb, iotbx.mtz
from iotbx import reflection_file_reader
from cctbx import maptbx
from cctbx.array_family import flex
import mmtbx.f_model
from libtbx import phil

BB = ("N", "CA", "C", "O", "CB", "OXT")
FILT = ("bond", "angle", "dihedral", "planarity", "parallelity", "chirality", "apply_cif_link")

# ---------------------------------------------------------------- the fudge table (fudgeify's format)
def load_table(path):
    out = []
    for line in open(path):
        w = line.split()
        if not w or w[0].startswith("#"):
            continue
        out.append(([x for x in w if "=" not in x], dict(x.split("=", 1) for x in w if "=" in x)))
    return out

def write_table(entries, path):
    with open(path, "w") as f:
        for fields, attrs in entries:
            f.write(" ".join(list(fields) + ["%s=%s" % kv for kv in attrs.items()]) + "\n")

def quad(fields):
    return [tuple(fields[i:i + 4]) for i in (1, 5, 9, 13)]

def rr_residue(fields, attrs):
    """(cat, chain, resseq, alt) of an rr entry: a chi's side-chain conformer; phi/psi's CA"""
    q = quad(fields)
    if attrs["rr"] == "ROTA":
        c, r, a, f = q[3]
    else:
        c, r, a, f = [x for x in q if x[2] == "CA"][0]
    return (attrs["rr"], c, r, f)

def asel(c, r, a, f):
    s = "name %s and resseq %s and chain %s" % (a, r, c)
    return s + (" and altid %s" % f if f != "_" else "")

def norm(s):
    return re.sub(r"\s+", " ", s.replace('"', "")).strip()

# ---------------------------------------------------------------- geometry
def dihedral(p):
    p = [np.array(x) for x in p]
    b0, b1, b2 = p[0] - p[1], p[2] - p[1], p[3] - p[2]
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))

def wrap(x):
    return (x + 180.0) % 360.0 - 180.0

def atom_index(h):
    """(chain, resseq, name, alt) -> xyz; blank altloc as "_" """
    d = {}
    for a in h.atoms():
        ag = a.parent(); rg = ag.parent()
        d[(rg.parent().id, rg.resseq.strip(), a.name.strip(), ag.altloc or "_")] = a.xyz
    return d

def find(idx, c, r, a, f):
    for alt in ((f, "_") if f != "_" else ("_",)):
        if (c, r, a, alt) in idx:
            return idx[(c, r, a, alt)]
    if f == "_":
        for (cc, rr, aa, ff), xyz in idx.items():
            if (cc, rr, aa) == (c, r, a):
                return xyz
    return None

# ---------------------------------------------------------------- effs
def words(d):
    return " ".join(w.value for w in d.words)

def sels_of(scope):
    return [words(d) for d in scope.objects
            if d.is_definition and "selection" in d.name and words(d) not in ("None", "")]

def prune(scope, keep):
    new = []
    for o in scope.objects:
        if o.is_scope:
            if o.name in FILT:
                r = keep(o)
                if r is False:
                    continue
                if r is not True:
                    o = r
            else:
                prune(o, keep)
        new.append(o)
    scope.objects = new

# ---------------------------------------------------------------- the trial
def cut_and_data(o, key, wd, log):
    """sphere cut (whole residues) and masked add-back data, as sphere_prep.py; returns (h_cut, refsel, ref_in_cut)"""
    pin = iotbx.pdb.input(o["model"])
    cs = pin.crystal_symmetry()
    hf = pin.construct_hierarchy()
    hs = iotbx.pdb.input(o["start"]).construct_hierarchy()
    af, ast = hf.atoms(), hs.atoms()
    same = af.size() == ast.size() and all(a.id_str() == b.id_str() for a, b in zip(af, ast))
    if not same:
        log("  start model's atoms differ from the refined model's: the trial starts from the refined model")
    order, iseq_key = [], [None] * af.size()
    for ch in hf.chains():
        for rg in ch.residue_groups():
            k = (ch.id, rg.resseq.strip(), rg.icode.strip())
            if k not in order:
                order.append(k)
            for a in rg.atoms():
                iseq_key[a.i_seq] = k
    uc, sg = cs.unit_cell(), cs.space_group()
    O = np.array(uc.orthogonalization_matrix()).reshape(3, 3)
    frac = np.array(uc.fractionalize(af.extract_xyz()))
    ops = [(np.array(op.r().as_double()).reshape(3, 3), np.array(op.t().as_double())) for op in sg.all_ops()]
    def min_dist(targets):
        best = np.full(len(frac), 1e9)
        for R, t in ops:
            x = frac @ R.T + t
            for c in targets:
                d = x - c
                d -= np.rint(d)
                best = np.minimum(best, np.sqrt(((d @ O.T) ** 2).sum(axis=1)))
        return best
    center = "chain %s and resseq %s" % (key[1], key[2])
    cidx = np.array(list(hf.atom_selection_cache().selection(center).iselection()))
    ref_keys = set(iseq_key[j] for j in np.nonzero(min_dist(frac[cidx]) <= o["r_refine"])[0])
    ref_atoms = np.array([j for j in range(len(frac)) if iseq_key[j] in ref_keys])
    env_keys = set(iseq_key[j] for j in np.nonzero(min_dist(frac[ref_atoms]) <= o["r_env"])[0]) - ref_keys
    keep = flex.bool([iseq_key[j] in ref_keys or iseq_key[j] in env_keys for j in range(len(frac))])
    isref = flex.bool([iseq_key[j] in ref_keys for j in range(len(frac))])
    ref_list = [k for k in order if k in ref_keys]
    refsel = " or ".join("(chain %s and resseq %s)" % (k[0], k[1]) for k in ref_list)
    h_cut = hf.select(keep)
    h_cut.atoms().reset_i_seq()
    ref_in_cut = isref.select(keep)
    h_cut.write_pdb_file(file_name=os.path.join(wd, "model.pdb"), crystal_symmetry=cs)
    h_start = h_cut.deep_copy()
    if same:
        xyz = h_start.atoms().extract_xyz()
        xyz.set_selected(ref_in_cut, ast.extract_xyz().select(keep.iselection()).select(ref_in_cut))
        h_start.atoms().set_xyz(xyz)
    h_start.write_pdb_file(file_name=os.path.join(wd, "start.pdb"), crystal_symmetry=cs)
    log("  sphere: %d residues refined, %d fixed, %d atoms" % (len(ref_list), len(env_keys), h_cut.atoms().size()))
    # data
    arrays = reflection_file_reader.any_reflection_file(o["data"]).as_miller_arrays(crystal_symmetry=cs)
    fobs = [a for a in arrays if a.is_xray_amplitude_array() and a.sigmas() is not None][0]
    if fobs.anomalous_flag():
        fobs = fobs.average_bijvoet_mates()
    fobs = fobs.map_to_asu().merge_equivalents().array()
    fobs = fobs.select(fobs.data() > 0)
    flex.set_random_seed(0)
    flags = fobs.generate_r_free_flags(fraction=0.05, max_free=None)
    xrs = hf.extract_xray_structure(crystal_symmetry=cs)
    xrs.scattering_type_registry(table="n_gaussian", d_min=fobs.d_min())
    fmodel = mmtbx.f_model.manager(f_obs=fobs, r_free_flags=flags, xray_structure=xrs)
    fmodel.update_all_scales()
    fo, fm, fc = fmodel.f_obs(), fmodel.f_model(), fmodel.f_calc()
    try:
        fbulk = fmodel.f_bulk().data()
    except Exception:
        fbulk = flex.complex_double(fc.size(), 0)
        for km, fmask in zip(fmodel.k_masks(), fmodel.f_masks()):
            fbulk += km * fmask.data()
    k = flex.abs(fm.data()) / flex.abs(fc.data() + fbulk)
    ph = flex.arg(fm.data())
    diff = fo.data() - flex.abs(fm.data())
    dF = fm.customized_copy(data=flex.complex_double(diff * flex.cos(ph), diff * flex.sin(ph)))
    fft = dF.fft_map(resolution_factor=0.25)
    fft.apply_volume_scaling()
    m = fft.real_map_unpadded()
    p1 = h_cut.select(ref_in_cut).extract_xray_structure(crystal_symmetry=cs).expand_to_p1(sites_mod_positive=True)
    near = maptbx.grid_indices_around_sites(unit_cell=uc, fft_n_real=m.focus(), fft_m_real=m.all(),
                                            sites_cart=p1.sites_cart(),
                                            site_radii=flex.double(p1.scatterers().size(), o["r_mask"]))
    mask = flex.double(m.size(), 0.0)
    mask.set_selected(near, 1.0)
    mask.reshape(m.accessor())
    dFm = dF.structure_factors_from_map(map=m * mask, use_scale=True, anomalous_flag=False, use_sg=False)
    xrs_cut = h_cut.extract_xray_structure(crystal_symmetry=cs)
    xrs_cut.scattering_type_registry(table="n_gaussian", d_min=fobs.d_min())
    fcut = fo.structure_factors_from_scatterers(xray_structure=xrs_cut, algorithm="fft").f_calc()
    fnew = flex.abs(fcut.data() + flex.complex_double(flex.real(dFm.data()) / k, flex.imag(dFm.data()) / k))
    new = fo.customized_copy(data=fnew, sigmas=fo.sigmas() / k)
    fl = fmodel.r_free_flags()
    ds = new.as_mtz_dataset(column_root_label="F-obs")
    ds.add_miller_array(fl.customized_copy(data=fl.data().as_int()), column_root_label="R-free-flags")
    ds.mtz_object().write(os.path.join(wd, "local.mtz"))
    log("  data: full model r_work %.4f; cut model vs local data R %.4f" % (
        fmodel.r_work(), flex.sum(flex.abs(fnew - flex.abs(fcut.data()))) / flex.sum(fnew)))
    return h_cut, refsel, cs

def write_effs(o, wd, h_cut, rr_sels):
    """the run's effs filtered to the cut; the fudge eff (the one holding rr edits) in free and forced versions"""
    asc = h_cut.atom_selection_cache()
    seen = {}
    def n_sel(s):
        if s not in seen:
            try:
                seen[s] = asc.selection(s).count(True)
            except Exception:
                seen[s] = 0
        return seen[s]
    def present(scope):
        # every atom a selection names must be in the cut (a plane cut to fewer than 3 atoms stops phenix)
        return all(n_sel(s) >= max(1, s.count("name ")) for s in sels_of(scope))
    files = {"free": [], "forced": []}
    nfound = 0
    targets = {}
    for i, eff in enumerate(o["effs"]):
        base = "eff%d_%s" % (i, os.path.basename(eff))
        if eff.endswith("noocc.eff"):
            # the local mtz has its own R-free flags
            txt = open(eff).read()
            txt = re.sub(r"(?ms)^data_manager \{.*?^\}\s*", "", txt)
            open(os.path.join(wd, base), "w").write(txt)
            for v in files:
                files[v].append(base)
            continue
        for v in ("free", "forced"):
            root = phil.parse(file_name=eff)
            hits = [0]
            def keep(scope, v=v):
                if not present(scope):
                    return False
                ss = set(norm(s) for s in sels_of(scope))
                if scope.name == "dihedral" and ss in rr_sels:
                    hits[0] += 1
                    for d in scope.objects:
                        if d.is_definition and d.name == "angle_ideal":
                            targets[frozenset(ss)] = float(words(d))
                    if v == "free":
                        return False
                    scope.objects = [phil.parse("sigma = %g" % o["force"]).objects[0]
                                     if (d.is_definition and d.name == "sigma") else d for d in scope.objects]
                return True
            prune(root, keep)
            open(os.path.join(wd, v + "_" + base), "w").write(root.as_str())
            files[v].append(v + "_" + base)
            nfound = max(nfound, hits[0])
    open(os.path.join(wd, "cbeta.eff"), "w").write(
        "refinement.pdb_interpretation.c_beta_restraints = True\nrefinement.pdb_interpretation.chir_volume_esd = 0.1\n")
    return files, nfound, targets

def local_maps(wd, v):
    mtz = iotbx.mtz.object(os.path.join(wd, v, "r_001.mtz"))
    mc = [a for a in mtz.as_miller_arrays() if a.info().label_string().startswith("FOFCWT")][0]
    fft = mc.fft_map(resolution_factor=0.25)
    fft.apply_volume_scaling()
    return mc.unit_cell(), fft.real_map_unpadded()

def moved_atoms(h, sel, cat, c, r, f):
    """sites of the atoms a restraint of cat on residue (c, r, conformer f) moves"""
    out = []
    for a in h.select(sel).atoms():
        if a.element.strip().upper() in ("H", "D"):
            continue
        ag = a.parent(); rg = ag.parent()
        # conformer f: its own atoms and blank ones; a blank residue ("_"): every atom
        if rg.parent().id != c or not (ag.altloc == "" or f == "_" or ag.altloc == f):
            continue
        rs, nm = rg.resseq.strip(), a.name.strip()
        if cat == "ROTA":
            ok = rs == r and nm not in BB
        else:
            i = int(r)
            ok = ((rs == r and nm in ("N", "CA", "C", "O", "CB")) or (rs == str(i - 1) and nm in ("C", "O"))
                  or (rs == str(i + 1) and nm == "N"))
        if ok:
            out.append(a.xyz)
    return out

def feature(uc, m, sites, unit):
    best = 0.0
    for xyz in sites:
        fr = [x % 1.0 for x in uc.fractionalize(xyz)]
        g = maptbx.grid_indices_around_sites(unit_cell=uc, fft_n_real=m.focus(), fft_m_real=m.all(),
                                             sites_cart=flex.vec3_double([uc.orthogonalize(fr)]),
                                             site_radii=flex.double([0.8]))
        v = m.as_1d().select(g)
        best = max(best, -flex.min(v), flex.max(v))
    return best / unit

def run_trial(o, key, ents, energy, log):
    cat, c, r, f = key
    label = "%s%s%s" % (c, r, f)
    wd = os.path.join("grad", "%s_%s_%s" % (o["itr"], cat, label))
    if os.path.exists(wd):
        shutil.rmtree(wd)
    os.makedirs(wd)
    t0 = time.time()
    log("trial %s %s (energy %.2f): %d rr dihedrals, in %s" % (cat, label, energy, len(ents), wd))
    h_cut, refsel, cs = cut_and_data(o, key, wd, log)
    rr_sels = [set(norm(asel(*a)) for a in quad(fields)) for fields, attrs in ents]
    files, nfound, eff_targets = write_effs(o, wd, h_cut, rr_sels)
    if nfound < len(ents):
        log("  only %d of the residue's %d rr edits found in the effs" % (nfound, len(ents)))
    open(os.path.join(wd, "local.eff"), "w").write(
        'refinement {\n  refine {\n    sites {\n      individual = "%s"\n    }\n    adp {\n      individual {\n'
        '        isotropic = "(%s) and not (element H or element D)"\n      }\n    }\n  }\n}\n' % (refsel, refsel))
    procs = []
    for v in ("free", "forced"):
        os.makedirs(os.path.join(wd, v))
        cmd = o["phenix"].split() + ["../start.pdb", "../local.mtz"] + o["cifs"] + \
              ["../" + x for x in files[v]] + ["../cbeta.eff", "../local.eff", "prefix=r", "serial=001",
              "main.number_of_macro_cycles=%d" % o["cycles"], "bulk_solvent_and_scale.bulk_solvent=False",
              "write_geo_file=False", "overwrite=True"] + o["args"]
        lf = open(os.path.join(wd, v, "phenix.log"), "w")
        procs.append((v, subprocess.Popen(cmd, cwd=os.path.join(wd, v), stdout=lf, stderr=subprocess.STDOUT), lf))
        if o["par"] < 2:
            procs[-1][1].wait()
    for v, p, lf in procs:
        p.wait(); lf.close()
        if p.returncode != 0 or not os.path.exists(os.path.join(wd, v, "r_001.pdb")):
            log("  %s refinement failed (see %s/phenix.log): no verdict" % (v, os.path.join(wd, v)))
            return None
    hs = {v: iotbx.pdb.input(os.path.join(wd, v, "r_001.pdb")).construct_hierarchy() for v in ("free", "forced")}
    idx = {v: atom_index(h) for v, h in hs.items()}
    ang = {v: [] for v in hs}
    for fields, attrs in ents:
        for v in hs:
            xyz = [find(idx[v], *a) for a in quad(fields)]
            ang[v].append(dihedral(xyz) if None not in xyz else None)
    # the targets phenix was given (the eff the iteration refined with), else the table's
    targets = [eff_targets.get(frozenset(s), float(fields[17])) for s, (fields, attrs) in zip(rr_sels, ents)]
    miss = [abs(wrap(a - t)) if a is not None else 999 for a, t in zip(ang["forced"], targets)]
    uc, mfree = local_maps(wd, "free")
    uc2, mforced = local_maps(wd, "forced")
    hsel = hs["free"].atom_selection_cache().selection(refsel)
    p1 = hs["free"].select(hsel).extract_xray_structure(crystal_symmetry=cs).expand_to_p1(sites_mod_positive=True)
    g = maptbx.grid_indices_around_sites(unit_cell=uc, fft_n_real=mfree.focus(), fft_m_real=mfree.all(),
                                         sites_cart=p1.sites_cart(),
                                         site_radii=flex.double(p1.scatterers().size(), o["r_mask"]))
    unit = flex.mean_sq(mfree.as_1d().select(g)) ** 0.5
    # every refined protein residue conformer
    confs = set()
    for a in hs["free"].select(hsel).atoms():
        ag = a.parent(); rg = ag.parent()
        if ag.resname != "HOH":
            confs.add((rg.parent().id, rg.resseq.strip(), ag.altloc or "_"))
    inc = {}
    for cc, rr, ff in confs:
        sf = moved_atoms(hs["free"], hsel, cat, cc, rr, ff)
        sp = moved_atoms(hs["forced"], hs["forced"].atom_selection_cache().selection(refsel), cat, cc, rr, ff)
        if sf and sp:
            inc[(cc, rr, ff)] = feature(uc2, mforced, sp, unit) - feature(uc, mfree, sf, unit)
    test = [v for (cc, rr, ff), v in inc.items() if (cc, rr) == (c, r) and (ff == f or f == "_")]
    others = [v for (cc, rr, ff), v in inc.items() if (cc, rr) != (c, r)]
    ti = max(test) if test else 0.0
    med = median(others); mad = median(abs(x - med) for x in others)
    thr = max(o["abs"], med + o["k"] * 1.4826 * mad)
    if max(miss) > 5:
        verdict = "blocked"
    elif ti >= thr:
        verdict = "refused"
    else:
        verdict = "accepted"
    rfree = rforced = ""
    for v in ("free", "forced"):
        lg = [l for l in open(os.path.join(wd, v, "r_001.log"), errors="replace") if "Final R-work" in l]
        if v == "free":
            rfree = lg[-1].split("=")[1].split(",")[0].strip() if lg else "?"
        else:
            rforced = lg[-1].split("=")[1].split(",")[0].strip() if lg else "?"
    log("  free angles %s, forced %s (targets %s; largest miss %.1f deg); R-work free %s forced %s" % (
        "/".join("%.1f" % a if a is not None else "?" for a in ang["free"]),
        "/".join("%.1f" % a if a is not None else "?" for a in ang["forced"]),
        "/".join("%.1f" % t for t in targets), max(miss), rfree, rforced))
    log("  increase forced - free at its moved atoms %+.2f local rms (map rms in the mask %.4f e/A^3); other %d "
        "residues median %+.2f, MAD %.2f, max %+.2f; threshold %.2f -> %s (%.0f s)" % (
            ti, unit, len(others), med, mad, max(others) if others else 0, thr, verdict.upper(), time.time() - t0))
    return dict(verdict=verdict, inc=ti, med=med, mad=mad, mx=max(others) if others else 0, thr=thr,
                free=ang["free"], forced=ang["forced"], targets=targets, label=label, wd=wd)

# ---------------------------------------------------------------- override lines
def scorer_sigmas(fullgeo):
    out = {}
    if not fullgeo or not os.path.exists(fullgeo):
        return out
    for line in open(fullgeo):
        if not line.startswith("TORSION") or "|" not in line:
            continue
        head, pipe = line.split("|", 1)
        atoms = [p.split() for p in re.split(r"\s+-\s+", pipe.split(" symop=")[0].strip())]
        key = tuple("%s_%s" % (x[0], x[4]) for x in atoms if len(x) >= 5)
        try:
            out[key] = float(head.split()[5])
        except (IndexError, ValueError):
            pass
    return out

def override_lines(cat, ents, free, sig):
    lines = []
    for (fields, attrs), a in zip(ents, free):
        q = quad(fields)
        names = tuple("%s_%s" % (x[2], x[1]) for x in q)
        if cat == "RAMA" and not (q[0][2] == "N" and q[3][2] == "N"):
            continue                    # phi: the psi line alone drops the Rama item
        s = 15.0 if cat == "RAMA" else sig.get(names, sig.get(names[::-1], 15.0))
        lines.append("TORSION OVERRIDE %.2f %g | %s" % (a, s, " ".join(names)))
    return lines

# ---------------------------------------------------------------- main
def main():
    args = dict(a.split("=", 1) for a in sys.argv[1:])
    o = dict(itr=args["itr"], model=args["model"], start=args.get("start", args["model"]), data=args["data"],
             table=args.get("table", "fudge_table.txt"), overrides=args.get("overrides", "overrides.txt"),
             rotarama=args.get("rotarama", ""), fullgeo=args.get("fullgeo", ""),
             effs=args.get("effs", "noocc.eff phenix_fudge.eff").split(), cifs=args.get("cifs", "").split(),
             args=args.get("args", "").split(), phenix=args.get("phenix", "phenix.refine"),
             picks=int(args.get("picks", 3)), max=int(args.get("max", 1)), retry=int(args.get("retry", 30)),
             force=float(args.get("force", 0.2)), k=float(args.get("k", 10)), abs=float(args.get("abs", 5)),
             cycles=int(args.get("cycles", 5)), r_refine=float(args.get("r_refine", 5)),
             r_env=float(args.get("r_env", 5)), r_mask=float(args.get("r_mask", 3)), par=int(args.get("par", 2)),
             only=[x for x in args.get("only", "").split(",") if x], log=args.get("log", "graduations.txt"))
    o["effs"] = [e for e in o["effs"] if os.path.exists(e)]
    o["cifs"] = [os.path.abspath(c) for c in o["cifs"] if os.path.exists(c)]
    def log(s):
        print("graduate: " + s, flush=True)
    entries = load_table(o["table"])
    groups = {}
    for i, (fields, attrs) in enumerate(entries):
        if attrs.get("rr") and fields[0] == "TORSION":
            groups.setdefault(rr_residue(fields, attrs), []).append(i)
    prop = {}
    if o["rotarama"] and os.path.exists(o["rotarama"]):
        for line in open(o["rotarama"]):
            w = line.split()
            if len(w) >= 3 and w[0] in ("ROTA", "RAMA"):
                prop[(w[0], w[2])] = max(prop.get((w[0], w[2]), 0), float(w[1]))
    cands = []
    for key, idx in groups.items():
        label = "%s%s%s" % key[1:]
        if o["only"]:
            if label not in o["only"]:
                continue
        else:
            if (key[0], label) not in prop:
                continue
            if max(int(entries[i][1].get("picks", 0)) for i in idx) < o["picks"]:
                continue
            tr = [entries[i][1].get("trial") for i in idx if entries[i][1].get("trial")]
            if tr and int(o["itr"]) - min(int(t.split(":")[1]) for t in tr) < o["retry"]:
                continue
        cands.append((prop.get((key[0], label), 0.0), key, idx))
    cands.sort(key=lambda x: -x[0])
    cands = cands[:max(o["max"], len(o["only"]))]
    if not cands:
        print("graduate: 0 refused (no candidate: %d rr residues in the table)" % len(groups))
        return
    sig = scorer_sigmas(o["fullgeo"])
    os.makedirs("grad", exist_ok=True)
    nref = 0
    for energy, key, idx in cands:
        res = run_trial(o, key, [entries[i] for i in idx], energy, log)
        if res is None:
            continue
        with open(o["log"], "a") as f:
            f.write("%s %s %s %s %+.2f %+.2f %.2f %+.2f %.2f free=%s forced=%s targets=%s %s\n" % (
                o["itr"], key[0], res["label"], res["verdict"], res["inc"], res["med"], res["mad"], res["mx"],
                res["thr"], "/".join("%.1f" % a if a is not None else "?" for a in res["free"]),
                "/".join("%.1f" % a if a is not None else "?" for a in res["forced"]),
                "/".join("%.1f" % t for t in res["targets"]), res["wd"]))
        if res["verdict"] == "refused" and None not in res["free"]:
            lines = override_lines(key[0], [entries[i] for i in idx], res["free"], sig)
            with open(o["overrides"], "a") as f:
                f.write("".join(l + "\n" for l in lines))
            for l in lines:
                log("  override: " + l)
            for i in idx:
                entries[i] = None
            nref += 1
        else:
            for i in idx:
                entries[i][1]["trial"] = "%s:%s" % (res["verdict"], o["itr"])
    shutil.copy(o["table"], o["table"] + ".gradbak")
    write_table([e for e in entries if e is not None], o["table"])
    print("graduate: %d refused" % nref)

if __name__ == "__main__":
    main()
