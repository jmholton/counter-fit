"""
region_box.py: each region of region_prep.py moved into its own small P1 cell (JH 23 Nov: "chunk the density into a
smaller cell?").

  phenix.python region_box.py full=MODEL.pdb data=DATA.mtz regions=reg8 effs="noocc.eff hold.eff edits.eff"
      [r_env=5] [r_mask=3] [margin=1.5] [overlap=0] [which=0,1,..] [out=box8]

overlap=X: the residues of the asymmetric unit with an atom within X A of the region refine with it in its box (the
box, shell and data mask are built around all of them); region_stitch_box.py keeps only the region's own residues.

For region i (regions_i/refsel.txt names its residues): the box is a block of the original map's grid (same axes,
same spacing, so nothing is interpolated), centred on the region, wide enough along each axis for the region plus
2 * (r_env + margin): an atom of the region is then never within r_env + 2 margin of a periodic image of anything.
The box model: the region's residues and every residue copy (any symmetry operator, any lattice translation) with an
atom within r_env of a region atom, whole residues; copies other than the original asymmetric unit get their own
chain IDs (fixed atoms).  Box data: the whole model's (Fo - |Fmodel|) exp(i phi) / k_total map, zeroed beyond r_mask
of the region's atoms (symmetry included), cut out as that grid block and Fourier transformed in the box, plus the box
model's own Fcalc; F = |Fc_box + dF_box|, sigma 1, 5 % free flags.  Effs filtered to the box model; edits with a
symmetry_operation are dropped (in the box the mate is an explicit copy).  Writes out_i/model.pdb, box.mtz, eff*,
effs.txt, local.eff, refsel.txt, transform.txt (g0 N n, for region_stitch_box.py).
"""
import sys, os, re
import numpy as np
import iotbx.pdb
from iotbx import reflection_file_reader
from cctbx import maptbx, crystal, uctbx
from cctbx.array_family import flex
import mmtbx.f_model
from libtbx import phil
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grad_step import prune, sels_of

args = dict(a.split("=", 1) for a in sys.argv[1:])
r_env = float(args.get("r_env", 5)); r_mask = float(args.get("r_mask", 3)); margin = float(args.get("margin", 1.5))
overlap = float(args.get("overlap", 0))
out = args.get("out", "box"); effs = args.get("effs", "").split(); regs = args["regions"]

pin = iotbx.pdb.input(args["full"])
cs = pin.crystal_symmetry()
hf = pin.construct_hierarchy()
af = hf.atoms()
uc, sg = cs.unit_cell(), cs.space_group()
O = np.array(uc.orthogonalization_matrix()).reshape(3, 3)
frac = np.array(uc.fractionalize(af.extract_xyz()))
ops = [(np.array(op.r().as_double()).reshape(3, 3), np.array(op.t().as_double())) for op in sg.all_ops()]
astar = np.array(uc.reciprocal_parameters()[:3])       # frac units per A, perpendicular to each face
rkey = []
for a in af:
    rg = a.parent().parent()
    rkey.append((rg.parent().id, rg.resseq.strip(), rg.icode.strip()))
el = [a.element.strip().upper() for a in af]
res_atoms = {}
for j, k in enumerate(rkey):
    res_atoms.setdefault(k, []).append(j)

# ---- the whole model's difference map, on the atoms' absolute scale
arrays = reflection_file_reader.any_reflection_file(args["data"]).as_miller_arrays(crystal_symmetry=cs)
fobs = [a for a in arrays if a.is_xray_amplitude_array() and a.sigmas() is not None][0]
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
diff = (fo.data() - flex.abs(fm.data())) / k
dF = fm.customized_copy(data=flex.complex_double(diff * flex.cos(ph), diff * flex.sin(ph)))
fft = dF.fft_map(resolution_factor=0.25)
fft.apply_volume_scaling()
m = fft.real_map_unpadded()
N = np.array(m.focus())
d_min = fobs.d_min()
print("full model r_work %.4f, %d reflections, map grid %s" % (fmodel.r_work(), fo.size(), tuple(N)), flush=True)

def good(n):
    """the next size with prime factors 2, 3, 5 only"""
    while True:
        x = n
        for p in (2, 3, 5):
            while x % p == 0:
                x //= p
        if x == 1:
            return n
        n += 1

CHAINS = [c for c in "BCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"]
which = set(int(x) for x in args.get("which", "").split(",") if x)   # only these regions (default: all)
i = -1
while os.path.exists("%s_%d/refsel.txt" % (regs, i + 1)):
    i += 1
    if which and i not in which:
        continue
    refsel = open("%s_%d/refsel.txt" % (regs, i)).read().strip()
    core = hf.atom_selection_cache().selection(refsel)
    mobsel = refsel
    if overlap > 0:
        # overlap: the residues of the asymmetric unit with an atom within `overlap` of the region refine with it
        # (only the region's own are kept when stitching), so atoms on both sides of a boundary move together
        ck = np.array(list(core.iselection()))
        ccore = frac[ck] @ O.T
        mobkeys = set(rkey[j] for j in ck)
        for k3, js in res_atoms.items():
            if k3 in mobkeys:
                continue
            xc = frac[js] @ O.T
            if np.sqrt(((xc[:, None, :] - ccore[None, :, :]) ** 2).sum(axis=2)).min() <= overlap:
                mobkeys.add(k3)
        core = flex.bool([rkey[j] in mobkeys for j in range(len(rkey))])
        order_keys = []
        for k3 in rkey:
            if k3 in mobkeys and k3 not in order_keys:
                order_keys.append(k3)
        mobsel = " or ".join("(chain %s and resseq %s)" % (k3[0], k3[1]) for k3 in order_keys)
    cidx = np.array(list(core.iselection()))
    cf = frac[cidx]
    lo, hi = cf.min(axis=0), cf.max(axis=0)
    need = (hi - lo) + 2 * (r_env + margin) * astar
    n = np.array([good(int(np.ceil(x * Ni))) for x, Ni in zip(need, N)])
    g0 = np.floor(((lo + hi) / 2) * N - n / 2).astype(int)
    lo_b, hi_b = g0 / N, (g0 + n) / N                       # box in original fractional coordinates
    # every residue copy with an atom within r_env of the region (any operator and lattice translation)
    ccart = cf @ O.T
    ccen = ccart.mean(axis=0)
    crad = np.sqrt(((ccart - ccen) ** 2).sum(axis=1)).max()
    copies = []
    placed = [ccart]          # sites already in the box: a copy landing on one (a special position) is left out
    for oi, (R, t) in enumerate(ops):
        x = frac @ R.T + t
        for k3 in res_atoms:
            js = res_atoms[k3]
            c0 = x[js].mean(axis=0)
            base = np.floor(c0 - (lo + hi) / 2 + 0.5)
            for s in np.array(np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1])).T.reshape(-1, 3):
                shift = base - s
                xs = x[js] - shift
                if oi == 0 and not shift.any() and core[js[0]]:
                    continue                                 # the region itself
                xc = xs @ O.T
                if np.sqrt(((xc.mean(axis=0) - ccen) ** 2).sum()) > crad + r_env + 10:
                    continue
                d = np.sqrt(((xc[:, None, :] - ccart[None, :, :]) ** 2).sum(axis=2)).min()
                if d <= r_env:
                    pl = np.vstack(placed)
                    if np.sqrt(((xc[:, None, :] - pl[None, :, :]) ** 2).sum(axis=2)).min() < 0.05:
                        continue
                    copies.append((oi, tuple(shift.astype(int)), k3, xs))
                    placed.append(xc)
    # a residue missing between two present ones of the same copy would let phenix join their C and N (JH: "watch out
    # for single-residue gaps in any conformer, they will get joined by phenix"): fill it
    xall = {oi: frac @ R.T + t for oi, (R, t) in enumerate(ops)}
    have = {}
    for oi, shift, k3, xs in copies:
        have.setdefault((oi, shift, k3[0]), set()).add(k3[1])
    for k3 in res_atoms:                      # the region's own residues are in the identity copy
        if core[res_atoms[k3][0]]:
            have.setdefault((0, (0, 0, 0), k3[0]), set()).add(k3[1])
    nfill = 0
    for (oi, shift, ch), rs in list(have.items()):
        nums = sorted(int(r) for r in rs if r.lstrip("-").isdigit())
        for r in nums:
            gap = (ch, str(r + 1), "")
            if r + 2 in nums and r + 1 not in nums and gap in res_atoms:
                xs = xall[oi][res_atoms[gap]] - np.array(shift)
                copies.append((oi, shift, gap, xs))
                nfill += 1
    # chain IDs: the original asymmetric unit keeps its own; every other (operator, translation) gets a new one
    cid = {}
    lines_a, lines_x = [], {}
    def rec(a, xyz, chain):
        s = a.format_atom_record()
        return s[:21] + chain + s[22:30] + "%8.3f%8.3f%8.3f" % tuple(xyz) + s[54:]
    def to_box(fx):
        fb = (fx - g0 / N) * N / n
        return np.array(ubox.orthogonalize(tuple(fb)))
    ubox = uctbx.unit_cell([uc.parameters()[j] * n[j] / N[j] for j in range(3)] + list(uc.parameters()[3:]))
    def kept(js, xs):
        """atoms of a fixed copy that lie inside the box (one outside is > r_env + margin from the region, and kept it
        would wrap onto the far side), less hydrogens whose parent is outside"""
        fb = (xs - g0 / N) * N / n
        inside = ((fb >= 0) & (fb < 1)).all(axis=1)
        xc = xs @ O.T
        heavy = np.array([el[j] not in ("H", "D") for j in js])
        for q, j in enumerate(js):
            if inside[q] and not heavy[q] and heavy.any():
                d = np.sqrt(((xc[heavy] - xc[q]) ** 2).sum(axis=1))
                if not inside[np.nonzero(heavy)[0][int(np.argmin(d))]]:
                    inside[q] = False
        return inside
    ndrop = 0
    for j in cidx:
        lines_a.append((j, rec(af[j], to_box(frac[j]), af[j].parent().parent().parent().id)))
    for oi, shift, k3, xs in copies:
        js = res_atoms[k3]
        ins = kept(js, xs)
        ndrop += int((~ins).sum())
        if oi == 0 and not any(shift):
            for j, fx, ok in zip(js, xs, ins):
                if ok:
                    lines_a.append((j, rec(af[j], to_box(fx), af[j].parent().parent().parent().id)))
        else:
            key = (oi, shift)
            if key not in cid:
                cid[key] = CHAINS[len(cid)]
            for j, fx, ok in zip(js, xs, ins):
                if ok:
                    lines_x.setdefault(cid[key], []).append((j, rec(af[j], to_box(fx), cid[key])))
    wd = "%s_%d" % (out, i)
    os.makedirs(wd, exist_ok=True)
    with open(os.path.join(wd, "model.pdb"), "w") as f:
        f.write(iotbx.pdb.format_cryst1_record(crystal.symmetry(ubox, "P 1")) + "\n")
        for j, l in sorted(lines_a):
            f.write(l + "\n")
        f.write("TER\n")
        for c in sorted(lines_x, key=lambda c: CHAINS.index(c)):
            for j, l in sorted(lines_x[c]):
                f.write(l + "\n")
            f.write("TER\n")
        f.write("END\n")
    open(os.path.join(wd, "refsel.txt"), "w").write(refsel + "\n")          # the region's own: kept when stitching
    open(os.path.join(wd, "mobsel.txt"), "w").write(mobsel + "\n")          # refined in the box (with the overlap)
    open(os.path.join(wd, "transform.txt"), "w").write("%d %d %d %d %d %d %d %d %d\n" % (tuple(g0) + tuple(N) + tuple(n)))
    hb = iotbx.pdb.input(os.path.join(wd, "model.pdb")).construct_hierarchy()
    csb = crystal.symmetry(ubox, "P 1")
    # box data: the masked map's grid block, transformed in the box, plus the box model's Fcalc
    p1 = hf.select(core).extract_xray_structure(crystal_symmetry=cs).expand_to_p1(sites_mod_positive=True)
    near = maptbx.grid_indices_around_sites(unit_cell=uc, fft_n_real=m.focus(), fft_m_real=m.all(),
                                            sites_cart=p1.sites_cart(),
                                            site_radii=flex.double(p1.scatterers().size(), r_mask))
    mm = np.zeros(int(np.prod(N)))
    try:
        ni = near.as_numpy_array()
        mv = m.as_1d().select(near).as_numpy_array()
    except AttributeError:
        ni = np.array(list(near)); mv = np.array(list(m.as_1d().select(near)))
    mm[ni] = mv
    mm = mm.reshape(tuple(N))
    blk = mm.take(np.arange(g0[0], g0[0] + n[0]) % N[0], axis=0) \
            .take(np.arange(g0[1], g0[1] + n[1]) % N[1], axis=1) \
            .take(np.arange(g0[2], g0[2] + n[2]) % N[2], axis=2)
    bmap = flex.double(blk.ravel())
    bmap.reshape(flex.grid(tuple(int(x) for x in n)))
    ms = csb.build_miller_set(anomalous_flag=False, d_min=d_min)
    dFb = ms.structure_factors_from_map(map=bmap, use_scale=True, anomalous_flag=False, use_sg=False)
    xb = hb.extract_xray_structure(crystal_symmetry=csb)
    xb.scattering_type_registry(table="n_gaussian", d_min=d_min)
    fcb = ms.structure_factors_from_scatterers(xray_structure=xb, algorithm="fft").f_calc()
    fnew = flex.abs(fcb.data() + dFb.data())
    fb = ms.array(data=fnew, sigmas=flex.double(fnew.size(), 1.0)).set_observation_type_xray_amplitude()
    flex.set_random_seed(0)
    flb = fb.generate_r_free_flags(fraction=0.05, max_free=None)
    ds = fb.as_mtz_dataset(column_root_label="F-obs")
    ds.add_miller_array(flb.customized_copy(data=flb.data().as_int()), column_root_label="R-free-flags")
    ds.mtz_object().write(os.path.join(wd, "box.mtz"))
    # restraints
    asc = hb.atom_selection_cache()
    seen = {}
    def n_sel(s):
        if s not in seen:
            try:
                seen[s] = asc.selection(s).count(True)
            except Exception:
                seen[s] = 0
        return seen[s]
    def keep(scope):
        if any(d.is_definition and d.name == "symmetry_operation" and
               " ".join(w.value for w in d.words) not in ("None", "") for d in scope.objects):
            return False
        # every atom a selection names must be in the box (a plane cut to fewer than 3 atoms stops phenix)
        return all(n_sel(x) >= max(1, x.count("name ")) for x in sels_of(scope))
    kept = []
    for j, eff in enumerate(effs):
        base = "eff%d_%s" % (j, os.path.basename(eff))
        if eff.endswith("noocc.eff"):
            txt = re.sub(r"(?ms)^data_manager \{.*?^\}\s*", "", open(eff).read())
            open(os.path.join(wd, base), "w").write(txt)
        else:
            root = phil.parse(file_name=eff)
            prune(root, keep)
            open(os.path.join(wd, base), "w").write(root.as_str())
        kept.append(base)
    open(os.path.join(wd, "effs.txt"), "w").write(" ".join(kept) + "\n")
    open(os.path.join(wd, "local.eff"), "w").write(
        'refinement {\n  refine {\n    sites {\n      individual = "%s"\n    }\n    adp {\n      individual {\n'
        '        isotropic = "(%s) and not (element H or element D)"\n      }\n    }\n  }\n}\n' % (mobsel, mobsel))
    print("box %d: grid %s of %s, cell %s (%.0f A^3; asymmetric unit %.0f), %d reflections (full cell %d), "
          "%d grid points (full %d), %d atoms (%d region, %d copies in %d other chains, %d outside the box dropped, "
          "%d gap residues filled)" % (
              i, tuple(int(x) for x in n), tuple(int(x) for x in N), " ".join("%.1f" % x for x in ubox.parameters()),
              ubox.volume(), uc.volume() / sg.order_z(), ms.size(), fo.size(), int(np.prod(n)), int(np.prod(N)),
              hb.atoms().size(), len(cidx), sum(len(v) for v in lines_x.values()), len(lines_x), ndrop, nfill),
          flush=True)
