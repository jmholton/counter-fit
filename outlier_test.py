"""
outlier_test.py  - James Holton  Nov-26

Which rotamer and Ramachandran outliers do the X-ray data support?

  phenix.python outlier_test.py model.pdb data.mtz [f_label=F] [free_label=FreeR_flag]
      [cut=10] [nref=12] [truth=truth.pdb] [plant=8] [overrides=overrides.txt] [outprefix=model]

Every rotamer and Rama residue of the model scored below cut % by rotalyze /
ramalyze (the scorer's rota and rama items) is tested against an omit map:
its atoms are given zero occupancy, the mFo-DFc map is computed with the full
model's scales, and at each atom centre the omit density is divided by what
the atom itself puts there (the map of the full model's Fmodel minus the omit
model's, same gridding).  A ratio near 1 means the data put that atom where
the model has it.

  rotamer: the side chain beyond CB of the conformer is omitted, and its
           current mean ratio over the moving heavy atoms is compared with
           every library rotamer of the residue (fine sampling) that
           RotamerEval calls Favored (score >= 2 %), placed on the same
           backbone: the best one more than 0.5 A (rms) away ("far", another
           conformation) and the best one within 0.5 A ("near", a nudge).
  Rama:    C and O of i-1, N CA C O CB of i and N of i+1 (and their H) are
           omitted; each heavy atom gets its ratio and the distance from its
           centre to the omit map's highest point within 0.6 A.

nref Favored residues of each kind are tested the same way, as the yardstick
for what a supported conformation looks like in this map.

Verdicts:
  rotamer  fix    a far Favored rotamer fits within 0.05 of the current ratio
                  (another conformation explains the density as well), or a
                  near one does (a nudge)
           keep   the current ratio beats every Favored rotamer by >= 0.2
           unsure otherwise
  Rama     keep   max shift and min ratio within the references' range
           fix    shift beyond it by > 0.15 A or min ratio below it by > 0.2
           unsure otherwise
keep -> a suggested TORSION OVERRIDE (the factory's scorer then drops that
residue's rota or rama item); fix -> a suggested restraint (fudge_table
TORSION lines for chi targets; a comment naming the residue for Rama).

truth=   labels each item with the smallest heavy-atom rms of its atoms to any
         conformer of the truth model, for validation.
plant=N  first moves N well-fitting single-conformer side chains to the
         Favored library rotamer farthest from where they are (a known wrong
         answer, the original as its truth), then tests them with the rest.

Outputs <outprefix>_outliers.txt (one line per item), _suggested_overrides.txt
and _suggested_fixes.txt.
"""

import sys
import os
import io
import math

import iotbx.pdb
import iotbx.mtz
from cctbx import maptbx
from cctbx.array_family import flex
import mmtbx.f_model
from mmtbx.monomer_library import server, rotamer_utils
from mmtbx.rotamer.rotamer_eval import RotamerEval
from mmtbx.validation.ramalyze import ramalyze
from mmtbx.validation.rotalyze import rotalyze

BACKBONE = set("N CA C O OXT CB H H1 H2 H3 HA HA2 HA3".split())
NEAR = 0.5       # A rms: a Favored rotamer this close is a nudge, farther another conformation
# chi atoms of the standard amino acids (chi1 first)
CHIS = {
    "ARG": [("N","CA","CB","CG"), ("CA","CB","CG","CD"), ("CB","CG","CD","NE"), ("CG","CD","NE","CZ")],
    "ASN": [("N","CA","CB","CG"), ("CA","CB","CG","OD1")],
    "ASP": [("N","CA","CB","CG"), ("CA","CB","CG","OD1")],
    "CYS": [("N","CA","CB","SG")],
    "GLN": [("N","CA","CB","CG"), ("CA","CB","CG","CD"), ("CB","CG","CD","OE1")],
    "GLU": [("N","CA","CB","CG"), ("CA","CB","CG","CD"), ("CB","CG","CD","OE1")],
    "HIS": [("N","CA","CB","CG"), ("CA","CB","CG","ND1")],
    "ILE": [("N","CA","CB","CG1"), ("CA","CB","CG1","CD1")],
    "LEU": [("N","CA","CB","CG"), ("CA","CB","CG","CD1")],
    "LYS": [("N","CA","CB","CG"), ("CA","CB","CG","CD"), ("CB","CG","CD","CE"), ("CG","CD","CE","NZ")],
    "MET": [("N","CA","CB","CG"), ("CA","CB","CG","SD"), ("CB","CG","SD","CE")],
    "PHE": [("N","CA","CB","CG"), ("CA","CB","CG","CD1")],
    "PRO": [("N","CA","CB","CG"), ("CA","CB","CG","CD")],
    "SER": [("N","CA","CB","OG")],
    "THR": [("N","CA","CB","OG1")],
    "TRP": [("N","CA","CB","CG"), ("CA","CB","CG","CD1")],
    "TYR": [("N","CA","CB","CG"), ("CA","CB","CG","CD1")],
    "VAL": [("N","CA","CB","CG1")],
}

def parse_args(argv):
    o = dict(model=None, data=None, f_label="", free_label="", cut=10.0, nref=12, truth="", plant=0,
             overrides="", outprefix="")
    for a in argv:
        if "=" in a:
            k, v = a.split("=", 1)
            if k not in o or k in ("model", "data"):
                sys.exit("unknown option %s" % k)
            o[k] = v if isinstance(o[k], str) else type(o[k])(v)
        elif o["model"] is None:
            o["model"] = a
        else:
            o["data"] = a
    if not o["model"] or not o["data"]:
        sys.exit(__doc__)
    if not o["outprefix"]:
        o["outprefix"] = os.path.splitext(os.path.basename(o["model"]))[0]
    return o

# ---------------------------------------------------------------------------
# data and model
# ---------------------------------------------------------------------------

def load_data(path, f_label, free_label):
    """F (with sigmas) and free flags (True = test set; all False if none)."""
    fobs = flags = None
    for a in iotbx.mtz.object(path).as_miller_arrays():
        lab = a.info().labels
        if fobs is None and a.is_real_array() and \
           (lab[0] == f_label or (not f_label and lab[0] in ("F", "FP", "F-obs", "FOBS"))):
            fobs = a
        if a.is_integer_array() and (lab[0] == free_label or (not free_label and "free" in lab[0].lower())):
            flags = a
    if fobs is None:
        sys.exit("no amplitudes in %s (f_label=)" % path)
    fobs = fobs.map_to_asu().set_observation_type_xray_amplitude()
    fobs = fobs.select(fobs.data() > 0)
    if flags is None:
        flags = fobs.array(data=flex.bool(fobs.size(), False))
    else:
        flags = flags.map_to_asu()
        test = 0 if flex.max(flags.data()) > 1 else 1      # CCP4 0..N-1 (0 = test) or phenix 0/1
        flags = flags.array(data=(flags.data() == test))
        fobs, flags = fobs.common_sets(flags)
    return fobs, flags

def conformer_index(h):
    """(chain, resseq, altloc) -> (the conformer's amino-acid residues, index); altloc '' = the first conformer.
    Residues without a CA (waters, ligands) are left out, so a water numbered like a residue cannot take its place."""
    idx = {}
    for ch in h.models()[0].chains():
        for conf in ch.conformers():
            res = [r for r in conf.residues() if atom_by_name(r, "CA") is not None]
            for i, r in enumerate(res):
                idx[(ch.id.strip(), r.resseq_as_int(), conf.altloc.strip())] = (res, i)
                idx.setdefault((ch.id.strip(), r.resseq_as_int(), ""), (res, i))
    return idx

def residue_of(idx, chain, resseq, altloc):
    got = idx.get((chain, resseq, altloc)) or idx.get((chain, resseq, ""))
    return got[0][got[1]] if got else None

def atom_by_name(residue, name):
    for a in residue.atoms():
        if a.name.strip() == name:
            return a
    return None

def is_h(atom):
    return atom.element.strip().upper() in ("H", "D")

def item_atoms(idx, chain, resseq, altloc, kind):
    """Atoms tested for one item, as (key, atom) with key = (residue offset, name): the side chain beyond CB (rota),
    or C O of i-1, N CA C O CB of i, N of i+1 (rama); H included, since they are omitted too."""
    got = idx.get((chain, resseq, altloc)) or idx.get((chain, resseq, ""))
    if not got:
        return []
    res, i = got
    if kind == "rota":
        return [((0, a.name.strip()), a) for a in res[i].atoms() if a.name.strip() not in BACKBONE]
    if i == 0 or i == len(res) - 1:
        return []
    prev, this, nxt = res[i - 1], res[i], res[i + 1]
    if nxt.resseq_as_int() - this.resseq_as_int() != 1 or this.resseq_as_int() - prev.resseq_as_int() != 1:
        return []
    out = [((-1, a.name.strip()), a) for a in prev.atoms() if a.name.strip() in ("C", "O")]
    out += [((0, a.name.strip()), a) for a in this.atoms()
            if a.name.strip() in ("N", "CA", "C", "O", "CB", "H", "HA", "HA2", "HA3") or a.name.strip().startswith("HB")]
    out += [((1, a.name.strip()), a) for a in nxt.atoms() if a.name.strip() in ("N", "H")]
    return out

# ---------------------------------------------------------------------------
# maps
# ---------------------------------------------------------------------------

class OmitMaps:
    def __init__(self, xrs, fobs, flags):
        self.xrs = xrs
        self.fmodel = mmtbx.f_model.manager(f_obs=fobs, r_free_flags=flags, xray_structure=xrs)
        self.fmodel.update_all_scales()
        self.fm_full = self.f_model()
        self.gridding = maptbx.crystal_gridding(unit_cell=xrs.unit_cell(), d_min=fobs.d_min(),
                                                resolution_factor=0.25, space_group_info=xrs.space_group_info())
        self.uc = xrs.unit_cell()

    def f_model(self):
        f = getattr(self.fmodel, "f_model_scaled_with_k1", None)
        return f() if f else self.fmodel.f_model()

    def fft(self, coeffs):
        fm = coeffs.fft_map(crystal_gridding=self.gridding)
        fm.apply_volume_scaling()
        return fm.real_map_unpadded()

    def omit(self, iseqs):
        """(omit mFo-DFc map, the omitted atoms' own Fmodel map), both e/A^3."""
        x = self.xrs.deep_copy_scatterers()
        scs = x.scatterers()
        for i in iseqs:
            scs[i].occupancy = 0.0
        self.fmodel.update_xray_structure(xray_structure=x, update_f_calc=True, update_f_mask=True)
        edm = self.fmodel.electron_density_map()
        try:
            mc = edm.map_coefficients(map_type="mFo-DFc", fill_missing=False, isotropize=False)
        except TypeError:
            mc = edm.map_coefficients(map_type="mFo-DFc")
        fm_omit = self.f_model()
        own = self.fm_full.customized_copy(data=self.fm_full.data() - fm_omit.data())
        obs, exp = self.fft(mc), self.fft(own)
        self.fmodel.update_xray_structure(xray_structure=self.xrs, update_f_calc=True, update_f_mask=True)
        self.sigma = obs.as_1d().standard_deviation_of_the_sample()
        return obs, exp

    def in_sigma(self, m, xyzs):
        """(mean, min) of the map at these sites in units of the last omit map's rms."""
        v = [self.value(m, x) / self.sigma for x in xyzs]
        return sum(v) / len(v), min(v)

    def value(self, m, xyz):
        return maptbx.eight_point_interpolation(m, self.uc.fractionalize(xyz))

    def peak_shift(self, m, xyz, radius=0.5, step=0.05):
        """Distance from xyz to the highest map point within radius."""
        best, bestd = self.value(m, xyz), 0.0
        n = int(radius / step + 0.5)
        for i in range(-n, n + 1):
            for j in range(-n, n + 1):
                for k in range(-n, n + 1):
                    d = step * math.sqrt(i * i + j * j + k * k)
                    if d > radius or d == 0:
                        continue
                    v = self.value(m, (xyz[0] + i * step, xyz[1] + j * step, xyz[2] + k * step))
                    if v > best:
                        best, bestd = v, d
        return bestd

# ---------------------------------------------------------------------------
# geometry helpers
# ---------------------------------------------------------------------------

def dihedral(p1, p2, p3, p4):
    b1 = [p2[i] - p1[i] for i in range(3)]
    b2 = [p3[i] - p2[i] for i in range(3)]
    b3 = [p4[i] - p3[i] for i in range(3)]
    def cross(a, b): return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
    def dot(a, b): return sum(a[i]*b[i] for i in range(3))
    n1, n2 = cross(b1, b2), cross(b2, b3)
    m1 = cross(n1, [x / math.sqrt(dot(b2, b2)) for x in b2])
    return -math.degrees(math.atan2(dot(m1, n2), dot(n1, n2)))

def chis_of(resname, xyz_by_name):
    out = []
    for quad in CHIS.get(resname, []):
        if not all(q in xyz_by_name for q in quad):
            break
        out.append(dihedral(*[xyz_by_name[q] for q in quad]) % 360)
    return out

def rms(a, b):
    keys = [k for k in a if k in b]
    if not keys:
        return None
    return math.sqrt(sum(sum((a[k][i] - b[k][i])**2 for i in range(3)) for k in keys) / len(keys))

def heavy_xyz(pairs):
    return {k: a.xyz for k, a in pairs if not is_h(a)}

def favored_rotamers(mon, reval, residue, fine):
    """(chis, score, sites by name) of every library rotamer RotamerEval calls Favored, on this backbone."""
    resname = residue.resname.strip()
    names = [n.strip() for n in residue.atoms().extract_name()]
    it = rotamer_utils.rotamer_iterator(comp_comp_id=mon.get_comp_comp_id_direct(resname),
                                        atom_names=residue.atoms().extract_name(),
                                        sites_cart=residue.atoms().extract_xyz(), fine_sampling=fine)
    out = []
    if it is None or it.problem_message is not None:
        return out
    for rot, sites in it:
        xyz = dict(zip(names, sites))
        chis = chis_of(resname, xyz)
        sc = reval.evaluate(resname.lower(), chis) if chis else None
        if sc is not None and sc >= 0.02:
            out.append((chis, sc, xyz, sites))
    return out

# ---------------------------------------------------------------------------
# tests
# ---------------------------------------------------------------------------

class Tester:
    def __init__(self, h, maps, mon, reval):
        self.h, self.maps, self.mon, self.reval = h, maps, mon, reval
        self.idx = conformer_index(h)

    def rota(self, chain, resseq, altloc):
        pairs = item_atoms(self.idx, chain, resseq, altloc, "rota")
        heavy = [(k, a) for k, a in pairs if not is_h(a)]
        if not heavy:
            return None
        obs, exp = self.maps.omit([a.i_seq for k, a in pairs])
        expv = {k[1]: self.maps.value(exp, a.xyz) for k, a in heavy}
        names = [n for n in expv if expv[n] > 0]
        if not names:
            return None
        cur_xyz = {k[1]: a.xyz for k, a in heavy}
        def ratio(xyz):
            return [self.maps.value(obs, xyz[n]) / expv[n] for n in names]
        cur = ratio(cur_xyz)
        out = dict(cur=sum(cur) / len(cur), cur_min=min(cur), far=None, near=None, nfav=0, pairs=pairs,
                   sig=self.maps.in_sigma(obs, [cur_xyz[n] for n in names]))
        for chis, sc, xyz, sites in favored_rotamers(self.mon, self.reval, residue_of(self.idx, chain, resseq, altloc),
                                                     fine=True):
            out["nfav"] += 1
            r = ratio(xyz)
            r = sum(r) / len(r)
            d = rms({n: xyz[n] for n in names}, {n: cur_xyz[n] for n in names})
            which = "near" if d <= NEAR else "far"
            if out[which] is None or r > out[which][0]:
                out[which] = (r, chis, d, sc, self.maps.in_sigma(obs, [xyz[n] for n in names])[0])
        return out

    def rama(self, chain, resseq, altloc):
        pairs = item_atoms(self.idx, chain, resseq, altloc, "rama")
        heavy = [(k, a) for k, a in pairs if not is_h(a)]
        if not heavy:
            return None
        obs, exp = self.maps.omit([a.i_seq for k, a in pairs])
        rat = {}
        for k, a in heavy:
            e = self.maps.value(exp, a.xyz)
            rat[k] = self.maps.value(obs, a.xyz) / e if e > 0 else 0.0
        shifts = {k: self.maps.peak_shift(obs, a.xyz) for k, a in heavy}
        kmin = min(rat, key=rat.get)
        kmax = max(shifts, key=shifts.get)
        return dict(cur=sum(rat.values()) / len(rat), cur_min=rat[kmin], min_atom=kmin, shift=shifts[kmax],
                    shift_atom=kmax, pairs=pairs, sig=self.maps.in_sigma(obs, [a.xyz for k, a in heavy]))

def truth_rms(truth_idx, resseq, kind, model_pairs):
    """Smallest heavy-atom rms of the item's atoms to any conformer of the truth (any chain: a truth may keep its
    conformers as separate chains, as the 1aho Challenge truth does with A and B)."""
    mine = heavy_xyz(model_pairs)
    best = None
    for (c, r, alt) in list(truth_idx):
        if r != resseq:
            continue
        d = rms(mine, heavy_xyz(item_atoms(truth_idx, c, r, alt, kind)))
        if d is not None and (best is None or d < best):
            best = d
    return best

def truth_atoms(th):
    """(resseq, name) -> xyz of that atom in every conformer and chain of the truth's amino-acid residues, and all
    heavy atoms (xyz, label)."""
    by, allh = {}, []
    for ch in th.models()[0].chains():
        for rg in ch.residue_groups():
            aa = any(a.name.strip() == "CA" for a in rg.atoms())
            for ag in rg.atom_groups():
                for a in ag.atoms():
                    if is_h(a):
                        continue
                    if aa:
                        by.setdefault((rg.resseq_as_int(), a.name.strip()), []).append(a.xyz)
                    allh.append((a.xyz, "%s%d%s %s" % (ag.resname.strip(), rg.resseq_as_int(), ag.altloc.strip(),
                                                      a.name.strip())))
    return by, allh

def dist(a, b):
    return math.sqrt(sum((a[i] - b[i])**2 for i in range(3)))

def truth_atom_rms(tby, tall, resseq, pairs):
    """rms over the item's heavy atoms of the distance to the nearest truth atom of the same name and residue (any
    conformer or chain: tangled conformer labels do not count), and to the nearest truth heavy atom of any kind."""
    same, anyd = [], []
    for (off, name), a in pairs:
        if is_h(a):
            continue
        c = tby.get((resseq + off, name))
        if c:
            same.append(min(dist(a.xyz, x) for x in c))
        anyd.append(min(dist(a.xyz, x) for x, lab in tall))
    def r(v): return math.sqrt(sum(x * x for x in v) / len(v)) if v else None
    return r(same), r(anyd)

def angdiff(a, b):
    return abs((a - b + 180) % 360 - 180)

def truth_angles(truth_res, resseq, kind, angles):
    """Smallest over the truth's conformers (any chain) of the largest |difference| of chis (rota) or phi/psi
    (rama)."""
    best = None
    for r in truth_res.get((kind, resseq), []):
        if len(r) != len(angles):
            continue
        d = max(angdiff(x, y) for x, y in zip(angles, r))
        if best is None or d < best:
            best = d
    return best

def fmt_res(chain, resseq, altloc, resname):
    return "%s%d%s %s" % (chain + ":" if chain else "", resseq, altloc or "_", resname)

def pct(v, p):
    v = sorted(v)
    return v[min(len(v) - 1, max(0, int(p * (len(v) - 1) + 0.5)))] if v else None

# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def plant_wrong_rotamers(h, n, mon, reval):
    """Move the side chain of n well-fitting conformers (one per residue; side-chain atoms all of that conformer's
    own altloc, so the other conformer stays) to their farthest Favored library rotamer."""
    rots = rotalyze(pdb_hierarchy=h, outliers_only=False, out=io.StringIO()).results
    idx = conformer_index(h)
    cands, seen = [], set()
    for r in rots:
        key = (r.chain_id.strip(), r.resseq_as_int())
        if key in seen or r.score < 30 or r.resname.strip() not in CHIS or r.resname.strip() == "PRO":
            continue
        residue = residue_of(idx, key[0], key[1], r.altloc.strip())
        if residue is None:
            continue
        alts = set(a.parent().altloc.strip() for a in residue.atoms() if a.name.strip() not in BACKBONE)
        if len(alts) != 1 or (r.altloc.strip() and alts != {r.altloc.strip()}):
            continue
        seen.add(key)
        cands.append(r)
    planted = {}
    for r in cands[::max(1, len(cands) // n)][:n]:
        chain, resseq, alt = r.chain_id.strip(), r.resseq_as_int(), r.altloc.strip()
        residue = residue_of(idx, chain, resseq, alt)
        side = [a.name.strip() for a in residue.atoms() if a.name.strip() not in BACKBONE and not is_h(a)]
        cur = {a.name.strip(): a.xyz for a in residue.atoms()}
        far = None
        for chis, sc, xyz, sites in favored_rotamers(mon, reval, residue, fine=False):
            d = rms({s: xyz[s] for s in side}, {s: cur[s] for s in side})
            if d is not None and (far is None or d > far[0]):
                far = (d, sites)
        if far is None or far[0] < 1.0:
            continue
        # move only the side chain (backbone atoms may be shared with the other conformer)
        names = [a.name.strip() for a in residue.atoms()]
        moved = residue.atoms().extract_xyz()
        for i, nm in enumerate(names):
            if nm not in BACKBONE:
                moved[i] = far[1][i]
        planted[(chain, resseq, alt)] = dict(original={(0, s): cur[s] for s in side}, moved=far[0])
        residue.atoms().set_xyz(moved)
    return planted

def main():
    o = parse_args(sys.argv[1:])
    pdb_inp = iotbx.pdb.input(file_name=o["model"])
    h = pdb_inp.construct_hierarchy()
    h.atoms().reset_i_seq()
    cs = pdb_inp.crystal_symmetry()
    fobs, flags = load_data(o["data"], o["f_label"], o["free_label"])
    mon = server.server()
    reval = RotamerEval()

    planted = {}
    if o["plant"] > 0:
        planted = plant_wrong_rotamers(h, o["plant"], mon, reval)
        h.write_pdb_file(file_name=o["outprefix"] + "_planted.pdb", crystal_symmetry=cs)
        print("planted %d wrong rotamers: %s" % (len(planted), " ".join(
            "%d%s(%.1fA)" % (r, a or "_", v["moved"]) for (c, r, a), v in sorted(planted.items()))))

    xrs = h.extract_xray_structure(crystal_symmetry=cs)
    xrs.scattering_type_registry(table="n_gaussian", d_min=fobs.d_min())
    maps = OmitMaps(xrs, fobs, flags)
    print("model %s, data %s: %d reflections (%d free), %.2f A; R work %.4f" % (
        o["model"], o["data"], fobs.size(), flags.data().count(True), fobs.d_min(), maps.fmodel.r_work()))

    truth_idx, truth_res, tby, tall = None, {}, {}, []
    if o["truth"]:
        th = iotbx.pdb.input(file_name=o["truth"]).construct_hierarchy()
        truth_idx = conformer_index(th)
        tby, tall = truth_atoms(th)
        for r in rotalyze(pdb_hierarchy=th, outliers_only=False, out=io.StringIO()).results:
            truth_res.setdefault(("rota", r.resseq_as_int()), []).append(
                [c % 360 for c in r.chi_angles if c is not None])
        for r in ramalyze(pdb_hierarchy=th, outliers_only=False, out=io.StringIO()).results:
            truth_res.setdefault(("rama", r.resseq_as_int()), []).append([r.phi, r.psi])

    overridden = set()
    if o["overrides"] and os.path.exists(o["overrides"]):
        for line in open(o["overrides"]):
            if "OVERRIDE" in line and "|" in line:
                w = line.split("|", 1)[1].split()
                if w and "_" in w[0]:
                    overridden.add(int(w[0].split("_")[1]))

    tester = Tester(h, maps, mon, reval)
    rots = rotalyze(pdb_hierarchy=h, outliers_only=False, out=io.StringIO()).results
    ramas = ramalyze(pdb_hierarchy=h, outliers_only=False, out=io.StringIO()).results

    # items: low scores, the planted residues, and nref Favored references of each kind
    items = []
    planted_res = set((c, r) for c, r, a in planted)
    for r in rots:
        if r.occupancy is not None and r.occupancy <= 0:
            continue
        if (r.chain_id.strip(), r.resseq_as_int(), r.altloc.strip()) in planted:
            items.append(("rota", "planted", r))
        elif r.score < o["cut"]:
            items.append(("rota", "item", r))
    for r in ramas:
        if r.score < o["cut"]:
            items.append(("rama", "item", r))
    for kind, results in (("rota", rots), ("rama", ramas)):
        good = [r for r in results if r.score >= 30 and (r.chain_id.strip(), r.resseq_as_int()) not in planted_res]
        for r in good[::max(1, len(good) // max(1, o["nref"]))][:o["nref"]]:
            items.append((kind, "ref", r))

    rows = []
    chi_check = []      # this script's chis of the current side chains vs rotalyze's
    for kind, role, r in items:
        chain, resseq, alt, resname = r.chain_id.strip(), r.resseq_as_int(), r.altloc.strip(), r.resname.strip()
        t = tester.rota(chain, resseq, alt) if kind == "rota" else tester.rama(chain, resseq, alt)
        if t is None:
            continue
        if kind == "rota":
            angles = [c % 360 for c in r.chi_angles if c is not None]
            conf = "chi " + "/".join("%.0f" % c for c in angles)
            mine = chis_of(resname, {a.name.strip(): a.xyz
                                     for a in residue_of(tester.idx, chain, resseq, alt).atoms()})
            for i, (x, y) in enumerate(zip(mine, angles)):
                d = angdiff(x, y)
                if resname in ("ASP", "GLU", "PHE", "TYR") and i == len(CHIS[resname]) - 1:
                    d = min(d, 180 - d)      # symmetric last chi: rotalyze may report either
                chi_check.append(d)
        else:
            angles = [r.phi, r.psi]
            conf = "phi/psi %.0f/%.0f" % (r.phi, r.psi)
        ta = tatom = tany = None
        if role == "planted":
            tr = rms(heavy_xyz(t["pairs"]), planted[(chain, resseq, alt)]["original"])
        elif truth_idx is not None:
            tr = truth_rms(truth_idx, resseq, kind, t["pairs"])
            ta = truth_angles(truth_res, resseq, kind, angles)
            tatom, tany = truth_atom_rms(tby, tall, resseq, t["pairs"])
        else:
            tr = None
        rows.append(dict(kind=kind, role=role, chain=chain, resseq=resseq, alt=alt, resname=resname, score=r.score,
                         conf=conf, t=t, truth=tr, truth_ang=ta, truth_atom=tatom, truth_any=tany,
                         psi=getattr(r, "psi", None), phi=getattr(r, "phi", None)))

    print("chi self-check: %d chis, max |this script - rotalyze| %.2f deg" % (
        len(chi_check), max(chi_check) if chi_check else 0))
    if chi_check and max(chi_check) > 1.0:
        print("WARNING: chi convention differs from rotalyze's; Favored alternatives and targets are wrong")

    # yardsticks from the references
    ref_far = [x["t"]["cur"] - x["t"]["far"][0] for x in rows
               if x["kind"] == "rota" and x["role"] == "ref" and x["t"]["far"]]
    ref_shift = [x["t"]["shift"] for x in rows if x["kind"] == "rama" and x["role"] == "ref"]
    ref_min = [x["t"]["cur_min"] for x in rows if x["kind"] == "rama" and x["role"] == "ref"]
    shift_ok = (pct(ref_shift, 0.9) if ref_shift else 0.1) + 0.05
    min_ok = (pct(ref_min, 0.1) if ref_min else 0.8) - 0.1
    print("yardsticks from the references: rota cur - best far Favored min/median %s/%s;"
          " rama keep if max shift <= %.2f A and min ratio >= %.2f" % (
              "%.2f" % min(ref_far) if ref_far else "-", "%.2f" % pct(ref_far, 0.5) if ref_far else "-",
              shift_ok, min_ok))

    for x in rows:
        t = x["t"]
        if x["kind"] == "rota":
            far = t["far"][0] if t["far"] else -9
            near = t["near"][0] if t["near"] else -9
            if x["role"] == "ref":
                # already Favored: only the question of another conformation applies
                x["verdict"], x["target"] = ("far-ok" if far >= t["cur"] - 0.05 else "ok"), None
            elif far >= t["cur"] - 0.05:
                x["verdict"], x["target"] = "fix", t["far"]
            elif near >= t["cur"] - 0.05:
                x["verdict"], x["target"] = "fix", t["near"]     # a nudge
            elif t["cur"] - max(far, near) >= 0.2:
                x["verdict"], x["target"] = "keep", None
            else:
                x["verdict"], x["target"] = "unsure", None
        else:
            x["target"] = None
            if t["shift"] <= shift_ok and t["cur_min"] >= min_ok:
                x["verdict"] = "keep"
            elif t["shift"] > shift_ok + 0.15 or t["cur_min"] < min_ok - 0.2:
                x["verdict"] = "fix"
            else:
                x["verdict"] = "unsure"

    lines = ["kind role    residue        score% conformation        | ratio min | omit mean/min (rms) |"
             " far Favored: ratio rms chis (rms) |"
             " near Favored: ratio rms | rama max shift | verdict | truth: conformer rms, atom rms, any-atom rms,"
             " max |d angle|"]
    for x in rows:
        t = x["t"]
        s = "%-4s %-7s %-14s %6.2f %-19s | %.2f %.2f |" % (
            x["kind"], x["role"], fmt_res(x["chain"], x["resseq"], x["alt"], x["resname"]), x["score"], x["conf"],
            t["cur"], t["cur_min"])
        s += " %5.1f %5.1f |" % t["sig"]
        if x["kind"] == "rota":
            f, n = t["far"], t["near"]
            s += (" %.2f %.2fA %s %.1f |" % (f[0], f[2], "/".join("%.0f" % c for c in f[1]), f[4])) if f else " none |"
            s += (" %.2f %.2fA |" % (n[0], n[2])) if n else " none |"
            s += " - |"
        else:
            s += " - | - | %.2fA %s%+d |" % (t["shift"], t["shift_atom"][1], t["shift_atom"][0])
        def f2(v, u="A"): return "-" if v is None else "%.2f%s" % (v, u)
        s += " %-6s | %s %s %s %s" % (x["verdict"], f2(x["truth"]), f2(x["truth_atom"]), f2(x["truth_any"]),
                                      "-" if x["truth_ang"] is None else "%.0fdeg" % x["truth_ang"])
        if x["resseq"] in overridden:
            s += " (overridden)"
        lines.append(s)
    out = "\n".join(lines) + "\n"
    print(out)
    open(o["outprefix"] + "_outliers.txt", "w").write(out)

    # suggested overrides (keep) and fixes
    ov, fx, done = [], [], set()
    for x in rows:
        if x["role"] == "ref":
            continue
        res = x["resseq"]
        residue = residue_of(tester.idx, x["chain"], res, x["alt"])
        if x["verdict"] == "keep" and (x["kind"], res) not in done:
            done.add((x["kind"], res))
            if x["kind"] == "rota" and x["resname"] in CHIS:
                quad = CHIS[x["resname"]][0]
                atoms = [atom_by_name(residue, n) for n in quad]
                if all(atoms):
                    ov.append("TORSION OVERRIDE %.2f 15 | %s" % (dihedral(*[a.xyz for a in atoms]),
                                                                " ".join("%s_%d" % (n, res) for n in quad)))
            elif x["kind"] == "rama":
                ov.append("TORSION OVERRIDE %.2f 15 | N_%d CA_%d C_%d N_%d" % (x["psi"], res, res, res, res + 1))
        elif x["verdict"] == "fix":
            if x["kind"] == "rota" and x["target"]:
                for quad, chi in zip(CHIS[x["resname"]], x["target"][1]):
                    atoms = [atom_by_name(residue, n) for n in quad]
                    if not all(atoms):
                        break
                    spec = " ".join("%s %d %s %s" % (x["chain"] or "_", res, a.name.strip(),
                                                     a.parent().altloc.strip() or "_") for a in atoms)
                    fx.append("TORSION %s %.4f 10.000000 0" % (spec, ((chi + 180) % 360) - 180))
            elif x["kind"] == "rama":
                fx.append("# RAMA %s phi/psi %.0f/%.0f: restrain toward Favored (ramachandran_plot_restraints, "
                          "selection resseq %d)" % (fmt_res(x["chain"], res, x["alt"], x["resname"]),
                                                    x["phi"], x["psi"], res))
    open(o["outprefix"] + "_suggested_overrides.txt", "w").write("".join(l + "\n" for l in ov))
    open(o["outprefix"] + "_suggested_fixes.txt", "w").write("".join(l + "\n" for l in fx))
    print("%d suggested overrides, %d suggested fix lines" % (len(ov), len(fx)))

if __name__ == "__main__":
    main()
