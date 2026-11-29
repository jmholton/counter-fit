"""
region_prep.py: one factory refinement split into regions refined in parallel (JH 23 Nov: "look into parallelizing
these runs by breaking them up into regions like this").

  phenix.python region_prep.py full=MODEL.pdb data=DATA.mtz effs="noocc.eff hold.eff edits.eff" [nreg=8]
      [r_env=5] [r_mask=3] [out=reg8]

The protein residues of MODEL (the model the iteration refines from) are split into nreg compact regions (k-means on
residue centroids, farthest-point start); each water goes to the region of its nearest protein atom (symmetry mates
counted).  For region i (out_i/): refined = its residues; fixed shell = residues with an atom within r_env of a refined
atom; local data = JH's region trick: (Fo - |Fmodel|) exp(i phi_model) of the whole model (one map for all regions),
zeroed beyond r_mask of the region's refined atoms, plus the cut model's own Fcalc (atoms only); the run's effs filtered
to the cut (grad_step.py's rules); local.eff refines only the region.  Writes out_i/model.pdb, local.mtz, eff*,
local.eff, refsel.txt, and out_regions.txt (region, residues, refined atoms, cut atoms).
"""
import sys, os, re
import numpy as np
import iotbx.pdb
from iotbx import reflection_file_reader
from cctbx import maptbx
from cctbx.array_family import flex
import mmtbx.f_model
from libtbx import phil
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grad_step import prune, sels_of, FILT

args = dict(a.split("=", 1) for a in sys.argv[1:])
nreg = int(args.get("nreg", 8)); r_env = float(args.get("r_env", 5)); r_mask = float(args.get("r_mask", 3))
out = args.get("out", "reg%d" % nreg); effs = args.get("effs", "").split()

pin = iotbx.pdb.input(args["full"])
cs = pin.crystal_symmetry()
hf = pin.construct_hierarchy()
af = hf.atoms()
order, iseq_key, resname = [], [None] * af.size(), {}
for ch in hf.chains():
    for rg in ch.residue_groups():
        k = (ch.id, rg.resseq.strip(), rg.icode.strip())
        if k not in order:
            order.append(k)
        for ag in rg.atom_groups():
            resname[k] = ag.resname.strip() if resname.get(k, "HOH") == "HOH" else resname[k]
        for a in rg.atoms():
            iseq_key[a.i_seq] = k
uc, sg = cs.unit_cell(), cs.space_group()
O = np.array(uc.orthogonalization_matrix()).reshape(3, 3)
xyz = np.array(af.extract_xyz())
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

# ---- partition the protein residues (k-means on centroids), then the waters; waters=kmeans clusters every residue,
# waters included, so a region is compact in the asymmetric unit (its box stays small)
prot = [k for k in order if resname[k] != "HOH"]
idx_of = {k: [] for k in order}
for j, k in enumerate(iseq_key):
    idx_of[k].append(j)
if args.get("waters", "near") == "kmeans":
    prot = list(order)
cen = np.array([xyz[idx_of[k]].mean(axis=0) for k in prot])
rng = np.random.RandomState(0)
centers = [cen[0]]
for _ in range(1, nreg):
    d = np.min([((cen - c) ** 2).sum(axis=1) for c in centers], axis=0)
    centers.append(cen[int(np.argmax(d))])
centers = np.array(centers)
for _ in range(50):
    lab = np.argmin([((cen - c) ** 2).sum(axis=1) for c in centers], axis=0)
    new = np.array([cen[lab == i].mean(axis=0) if (lab == i).any() else centers[i] for i in range(nreg)])
    if np.allclose(new, centers):
        break
    centers = new
region = {k: int(l) for k, l in zip(prot, lab)}
waters = [k for k in order if resname[k] == "HOH" and k not in region]
if waters:
    dreg = []
    for i in range(nreg):
        atoms_i = [j for k in prot if region[k] == i for j in idx_of[k]]
        dreg.append(min_dist(frac[atoms_i]))
    dreg = np.array(dreg)
    for k in waters:
        region[k] = int(np.argmin(dreg[:, idx_of[k]].min(axis=1)))

if args.get("refsel_only", "0") == "1":
    # only the partition (region_box.py makes its own data)
    for i in range(nreg):
        core = [kk for kk in order if region[kk] == i]
        wd = "%s_%d" % (out, i)
        os.makedirs(wd, exist_ok=True)
        open(os.path.join(wd, "refsel.txt"), "w").write(
            " or ".join("(chain %s and resseq %s)" % (kk[0], kk[1]) for kk in core) + "\n")
        nprot = sum(1 for kk in core if resname[kk] != "HOH")
        print("region %d %d protein + %d water residues, %d atoms" % (
            i, nprot, len(core) - nprot, sum(len(idx_of[kk]) for kk in core)))
    sys.exit(0)

# ---- one difference map for all regions
arrays =reflection_file_reader.any_reflection_file(args["data"]).as_miller_arrays(crystal_symmetry=cs)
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
print("full model %s: r_work %.4f r_free %.4f, %d reflections" % (args["full"], fmodel.r_work(), fmodel.r_free(),
                                                                 fmodel.f_obs().size()))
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
fl = fmodel.r_free_flags()

summary = []
for i in range(nreg):
    core = set(kk for kk in order if region[kk] == i)
    core_atoms = [j for kk in core for j in idx_of[kk]]
    env = set(iseq_key[j] for j in np.nonzero(min_dist(frac[core_atoms]) <= r_env)[0]) - core
    keep = flex.bool([iseq_key[j] in core or iseq_key[j] in env for j in range(len(frac))])
    isref = flex.bool([iseq_key[j] in core for j in range(len(frac))])
    wd = "%s_%d" % (out, i)
    os.makedirs(wd, exist_ok=True)
    h_cut = hf.select(keep)
    h_cut.atoms().reset_i_seq()
    ref_in_cut = isref.select(keep)
    h_cut.write_pdb_file(file_name=os.path.join(wd, "model.pdb"), crystal_symmetry=cs)
    refsel = " or ".join("(chain %s and resseq %s)" % (kk[0], kk[1]) for kk in order if kk in core)
    open(os.path.join(wd, "refsel.txt"), "w").write(refsel + "\n")
    p1 = h_cut.select(ref_in_cut).extract_xray_structure(crystal_symmetry=cs).expand_to_p1(sites_mod_positive=True)
    near = maptbx.grid_indices_around_sites(unit_cell=uc, fft_n_real=m.focus(), fft_m_real=m.all(),
                                            sites_cart=p1.sites_cart(),
                                            site_radii=flex.double(p1.scatterers().size(), r_mask))
    mask = flex.double(m.size(), 0.0)
    mask.set_selected(near, 1.0)
    mask.reshape(m.accessor())
    dFm = dF.structure_factors_from_map(map=m * mask, use_scale=True, anomalous_flag=False, use_sg=False)
    xrs_cut = h_cut.extract_xray_structure(crystal_symmetry=cs)
    xrs_cut.scattering_type_registry(table="n_gaussian", d_min=fobs.d_min())
    fcut = fo.structure_factors_from_scatterers(xray_structure=xrs_cut, algorithm="fft").f_calc()
    fnew = flex.abs(fcut.data() + flex.complex_double(flex.real(dFm.data()) / k, flex.imag(dFm.data()) / k))
    ds = fo.customized_copy(data=fnew, sigmas=fo.sigmas() / k).as_mtz_dataset(column_root_label="F-obs")
    ds.add_miller_array(fl.customized_copy(data=fl.data().as_int()), column_root_label="R-free-flags")
    ds.mtz_object().write(os.path.join(wd, "local.mtz"))
    # restraints
    asc = h_cut.atom_selection_cache()
    seen = {}
    def n_sel(s):
        if s not in seen:
            try:
                seen[s] = asc.selection(s).count(True)
            except Exception:
                seen[s] = 0
        return seen[s]
    kept = []
    for j, eff in enumerate(effs):
        base = "eff%d_%s" % (j, os.path.basename(eff))
        if eff.endswith("noocc.eff"):
            txt = re.sub(r"(?ms)^data_manager \{.*?^\}\s*", "", open(eff).read())
            open(os.path.join(wd, base), "w").write(txt)
        else:
            root = phil.parse(file_name=eff)
            prune(root, lambda s: all(n_sel(x) >= 1 for x in sels_of(s)))
            open(os.path.join(wd, base), "w").write(root.as_str())
        kept.append(base)
    open(os.path.join(wd, "effs.txt"), "w").write(" ".join(kept) + "\n")
    open(os.path.join(wd, "local.eff"), "w").write(
        'refinement {\n  refine {\n    sites {\n      individual = "%s"\n    }\n    adp {\n      individual {\n'
        '        isotropic = "(%s) and not (element H or element D)"\n      }\n    }\n  }\n}\n' % (refsel, refsel))
    nprot = sum(1 for kk in core if resname[kk] != "HOH")
    line = "%d %d protein + %d water residues, %d refined atoms, %d cut atoms, %d shell residues" % (
        i, nprot, len(core) - nprot, ref_in_cut.count(True), h_cut.atoms().size(), len(env))
    print("region " + line, flush=True)
    summary.append(line)
open(out + "_regions.txt", "w").write("".join(l + "\n" for l in summary))
