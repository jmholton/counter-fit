"""
rotarama_targets.py  - James Holton  Nov-26

Rotamer and Ramachandran proposals for fudgeify.py (ground_factory rotarama=1).  Nothing in phenix restrains either,
so without these the factory cannot move a residue out of a rotamer or Rama outlier.

  phenix.python rotarama_targets.py model.pdb [overridefile=overrides.txt] [cut=2] [fav=5] [sigma=10] [out=FILE]

Every rotalyze / ramalyze item scored below cut % (MolProbity's Favored line is 2 %) gets the nearest conformation
scored at least fav % (rotarama_pressure.py's grid search: chis for a rotamer, phi and psi for a Rama residue).  A
rotamer's must also be clash-free on its backbone in this model (SideChain: the side chain turned about its chis, H
included, against its own atoms more than 3 bonds away and the residues and waters around it), since the nearest
Favored point can be sterically impossible: on Mac1 every "mm" rotamer of Lys29 B puts HD3 1.9-2.0 A from HA, and the
first version of the handler drove it there (HA...HD3 1.7-1.8 A in refinement, v2 NONBOND 24-32).  A
residue named in the override file is left alone: a TORSION OVERRIDE whose atoms are all N, CA or C protects that
residue's Rama item, one naming any other atom its rotamer (the scorer's rule, but by the residue number itself).

One output line per dihedral (default <model>_rotarama.txt), worst residue first:
  ROTA|RAMA energy item  TORSION C1 R1 A1 F1  C2 R2 A2 F2  C3 R3 A3 F3  C4 R4 A4 F4  target sigma 0
energy = the scorer's (z^2 with p = score %/100 two-sided); item names the residue conformer; target is the current
angle plus the change to the nearest Favored point.  fudgeify.py picks whole residues and sets the sigma.
"""

import sys
import os
import io
import re
import math
import itertools
from statistics import NormalDist

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import iotbx.pdb
from scitbx import matrix
from mmtbx.rotamer.rotamer_eval import RotamerEval
from mmtbx.rotamer import ramachandran_eval
from mmtbx.validation.ramalyze import ramalyze
from mmtbx.validation.rotalyze import rotalyze
from outlier_test import CHIS, conformer_index, dihedral
from rotarama_pressure import SYM, rota_score, nearest_rama, rama_type_string, rota_quads, rama_quads, spec, wrap

CLEAN = 0.1         # A: summed overlap inside the residue below which a conformation counts as clash-free (Lys29 B's
                    # 'mm' rotamers on ideal geometry: 0.3)
ENV_OK = 0.5        # A: summed overlap with the surroundings accepted (refinement moves neighbours; it cannot fix a
                    # clash inside the residue)
INTRA_HH = 2.3      # A: closest H...H inside the residue (phenix's vdw is 2.44; at 1.8 A v2 charged 24)

def element(a):
    e = a.element.strip().upper()
    return e if e else a.name.strip()[0]

def contact_min(e1, p1, e2, p2):
    """Closest acceptable distance between two atoms not bonded through <= 3 bonds (elements, p = hydrogen on N/O)."""
    if e1 == "H" and e2 == "H":
        return 2.15
    if "H" in (e1, e2):
        polar, other = (p1, e2) if e1 == "H" else (p2, e1)
        if other in ("N", "O"):
            return 1.7 if polar else 2.3
        return 2.4
    if e1 in ("N", "O") and e2 in ("N", "O"):
        return 2.55
    if "S" in (e1, e2):
        return 3.1
    if e1 in ("N", "O") or e2 in ("N", "O"):
        return 2.9
    return 3.1

_IDEAL = {}

def ideal_residue(resname):
    """name -> xyz of phenix's ideal residue (mmtbx/idealized_aa_residues/data, heavy atoms), or {}"""
    if resname not in _IDEAL:
        import mmtbx.idealized_aa_residues
        path = os.path.join(os.path.dirname(mmtbx.idealized_aa_residues.__file__), "data", resname.lower() + ".pdb")
        _IDEAL[resname] = {}
        if os.path.exists(path):
            _IDEAL[resname] = {a.name.strip(): a.xyz for a in iotbx.pdb.input(file_name=path).atoms()}
    return _IDEAL[resname]

def idealized(names, el, adj, xyz, resname):
    """The residue with ideal side-chain geometry: phenix's ideal residue superposed on its N, CA, C replaces CB and
    beyond, and each hydrogen not on N is carried over in its parent's local frame (the parent and two heavy
    neighbours), so phenix's names and riding positions are kept.  None if the ideal residue lacks an atom.
    Needed because a model's side chain can be bent: Mac1 Lys29 B in start_001 had CA-CB-CG 118.5, CB-CG-CD 115.3
    degrees (crowbars), where an 'mm' rotamer looked clash-free; with normal angles HA...HD3 is 1.8 A."""
    ideal = ideal_residue(resname)
    side = [i for i, n in enumerate(names) if el[i] != "H" and n not in ("N", "CA", "C", "O", "OXT")]
    if not ideal or not side or any(names[i] not in ideal for i in side) or \
            any(k not in ideal or k not in names for k in ("N", "CA", "C")):
        return None
    from scitbx.math import superpose
    from scitbx.array_family import flex
    lsq = superpose.least_squares_fit(reference_sites=flex.vec3_double([xyz[names.index(k)] for k in ("N", "CA", "C")]),
                                      other_sites=flex.vec3_double([ideal[k] for k in ("N", "CA", "C")]))
    new = list(xyz)
    for i in side:
        new[i] = tuple(lsq.r * matrix.col(ideal[names[i]]) + lsq.t)
    for i in range(len(names)):
        if el[i] != "H":
            continue
        par = [j for j in adj[i] if el[j] != "H"]
        if not par or names[par[0]] in ("N", "C", "O"):
            continue
        p = par[0]
        refs = sorted([j for j in adj[p] if el[j] != "H"], key=lambda j: names[j])
        if len(refs) < 2:       # a methyl, NH3 or OH: the neighbour and one of its neighbours
            more = sorted([j for j in adj[refs[0]] if el[j] != "H" and j != p], key=lambda j: names[j]) if refs else []
            if not more:
                continue
            refs = [refs[0], more[0]]

        def frame(x):
            o, a, b = matrix.col(x[p]), matrix.col(x[refs[0]]), matrix.col(x[refs[1]])
            e1 = (a - o).normalize()
            v = b - o
            e2 = (v - e1 * e1.dot(v)).normalize()
            return o, e1, e2, e1.cross(e2)
        o, e1, e2, e3 = frame(xyz)
        hv = matrix.col(xyz[i]) - o
        c = (hv.dot(e1), hv.dot(e2), hv.dot(e3))
        o2, f1, f2, f3 = frame(new)
        new[i] = tuple(o2 + f1 * c[0] + f2 * c[1] + f3 * c[2])
    return new

class SideChain:
    """One residue conformer whose side chain is turned about its chis, checked for clashes with itself (atoms more
    than 3 bonds apart) and with the model around it (other residues, waters; other conformers of the same residue
    and the conformers of others that cannot coexist with it are left out; no symmetry mates).  The side chain is
    built with ideal geometry (idealized) when phenix has the residue."""
    def __init__(self, h, residue, quads):
        self.atoms = list(residue.atoms())
        self.loc = {a.i_seq: i for i, a in enumerate(self.atoms)}
        self.xyz = [tuple(a.xyz) for a in self.atoms]
        self.offset = [0.0] * len(quads)
        self.el = [element(a) for a in self.atoms]
        n = len(self.atoms)
        adj = [set() for i in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                cut = 1.3 if "H" in (self.el[i], self.el[j]) else (2.2 if "S" in (self.el[i], self.el[j]) else 1.95)
                if self._d2(self.xyz[i], self.xyz[j]) < cut * cut:
                    adj[i].add(j)
                    adj[j].add(i)
        self.polar = [self.el[i] == "H" and any(self.el[j] in ("N", "O") for j in adj[i]) for i in range(n)]
        self.axes, self.down = [], []
        for q in quads:
            b, c = self.loc[q[1].i_seq], self.loc[q[2].i_seq]
            seen, todo = {c}, [c]
            while todo:
                k = todo.pop()
                for m in adj[k]:
                    if m != b and m not in seen:
                        seen.add(m)
                        todo.append(m)
            self.axes.append((b, c))
            self.down.append(sorted(seen - {c}))
        self.moving = sorted(set().union(*self.down)) if self.down else []
        sep = []    # bonds between atoms, up to 4
        for i in range(n):
            d, todo = {i: 0}, [i]
            while todo:
                k = todo.pop(0)
                if d[k] >= 4:
                    continue
                for m in adj[k]:
                    if m not in d:
                        d[m] = d[k] + 1
                        todo.append(m)
            sep.append(d)
        mv = set(self.moving)
        # pairs more than 4 bonds apart, or 4 apart (1-5) if both heavy: a hydrogen 1-5 contact (Val's two methyls'
        # H) depends on how phenix turns the methyls, not on the chis
        self.pairs = [(i, j, INTRA_HH if self.el[i] == self.el[j] == "H" else
                       contact_min(self.el[i], self.polar[i], self.el[j], self.polar[j]))
                      for i in range(n) for j in range(i + 1, n) if (i in mv or j in mv) and
                      (j not in sep[i] or (sep[i][j] == 4 and "H" not in (self.el[i], self.el[j])))]
        # surroundings: within 11 A of CA, not this residue, only conformers that can coexist with this one
        rg = self.atoms[0].parent().parent()
        me = (rg.parent().id, rg.resseq, rg.icode)
        alt = next((a.parent().altloc for a in self.atoms if a.parent().altloc.strip()), "")
        ca = next((a.xyz for a in self.atoms if a.name.strip() == "CA"), self.xyz[0])
        env = []
        for a in h.atoms():
            ag = a.parent()
            if (ag.parent().parent().id, ag.parent().resseq, ag.parent().icode) == me:
                continue
            if alt and ag.altloc.strip() and ag.altloc != alt:
                continue
            if self._d2(a.xyz, ca) < 121:
                env.append(a)
        ex = [tuple(a.xyz) for a in env]
        eel = [element(a) for a in env]
        epol = [eel[i] == "H" and any(eel[j] in ("N", "O") and self._d2(ex[i], ex[j]) < 1.3 * 1.3 for j in range(len(env)))
                for i in range(len(env))]
        self.env = [(ex[i], eel[i], epol[i]) for i in range(len(env))]
        self.sign = 1.0
        if quads:   # which way a positive rotation turns the dihedral
            c0 = self.chi(self.xyz, 0, quads)
            c1 = self.chi(self.build([10.0] + [0.0] * (len(quads) - 1)), 0, quads)
            self.sign = 1.0 if abs(wrap(c1 - c0 - 10)) < 1 else -1.0
        self.quads = quads
        # ideal geometry; build(d) then turns each chi to the model's + d
        names = [a.name.strip() for a in self.atoms]
        ideal = idealized(names, self.el, adj, self.xyz, self.atoms[0].parent().resname.strip())
        self.ideal = ideal is not None
        if ideal is not None:
            model = self.xyz
            self.xyz = ideal
            self.offset = [wrap(self.chi(model, k, quads) - self.chi(ideal, k, quads)) for k in range(len(quads))]

    @staticmethod
    def _d2(p, q):
        return (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2

    def chi(self, xyz, k, quads):
        return dihedral(*[xyz[self.loc[a.i_seq]] for a in quads[k]])

    def build(self, deltas):
        """the side chain with each chi turned to the model's + deltas"""
        xyz = list(self.xyz)
        for (b, c), down, d0, off in zip(self.axes, self.down, deltas, self.offset):
            d = d0 + off
            if not d:
                continue
            o = matrix.col(xyz[c])
            r = (o - matrix.col(xyz[b])).axis_and_angle_as_r3_rotation_matrix(self.sign * d, deg=True)
            for k in down:
                xyz[k] = tuple(r * (matrix.col(xyz[k]) - o) + o)
        return xyz

    def penalty(self, xyz, env=True):
        """summed overlap (A) of the moving atoms' contacts inside the residue and with the surroundings, and the
        worst contact"""
        tot, worst = 0.0, (0.0, "")
        for i, j, m in self.pairs:
            d2 = self._d2(xyz[i], xyz[j])
            if d2 < m * m:
                o = m - math.sqrt(d2)
                tot += o
                if o > worst[0]:
                    worst = (o, "%s-%s %.2f" % (self.atoms[i].name.strip(), self.atoms[j].name.strip(), math.sqrt(d2)))
        intra, tot = tot, 0.0
        if not env:
            return intra, 0.0, worst[1]
        for i in self.moving:
            p, e, pol = xyz[i], self.el[i], self.polar[i]
            for q, e2, pol2 in self.env:
                if abs(p[0] - q[0]) > 3.1 or abs(p[1] - q[1]) > 3.1 or abs(p[2] - q[2]) > 3.1:
                    continue
                m = contact_min(e, pol, e2, pol2)
                d2 = self._d2(p, q)
                if d2 < m * m:
                    o = m - math.sqrt(d2)
                    tot += o
                    if o > worst[0]:
                        worst = (o, "%s-other %.2f" % (self.atoms[i].name.strip(), math.sqrt(d2)))
        return intra, tot, worst[1]

ROBUST = 15.0       # degrees: inside the residue a target must stay clash-free with any one chi this far off
                    # (refinement misses targets: Lys29 B's chi1 ended 13 degrees from its)

def overlap(sc, d):
    """(overlap inside the residue, the largest with any one chi ROBUST off included; overlap with the surroundings;
    worst contact) of the conformation d"""
    intra, env, w = sc.penalty(sc.build(d))
    if intra > CLEAN:
        return intra, env, w
    for k in range(len(d)):
        for s in (-ROBUST, ROBUST):
            dd = list(d)
            dd[k] += s
            q, _, wq = sc.penalty(sc.build(dd), env=False)
            if q > CLEAN:
                return q, env, "%s with chi%d %+g" % (wq, k + 1, s)
    return intra, env, w

def acceptable(intra, env):
    return intra <= CLEAN and env <= ENV_OK

def nearest_clean_rotamer(reval, resname, cur, fav, sc, maxcheck=400):
    """Smallest chi change (degrees, Euclidean) to a conformation scored >= fav that is clash-free inside the residue
    (also with any one chi ROBUST degrees off) and overlaps its surroundings by at most ENV_OK
    (rotarama_pressure.nearest_rotamer's grid, each hit built and checked, nearest first); if none of the nearest
    maxcheck is, the least clashing.  Returns (dist2, deltas, score, intra overlap, surroundings overlap, worst)."""
    n, sym = len(cur), SYM.get(resname)
    coarse = [range(-90, 90, 15) if i == sym else range(-180, 180, 15) for i in range(n)]
    hits = sorted((sum(x * x for x in d), d) for d in itertools.product(*coarse)
                  if rota_score(reval, resname, [cur[i] + d[i] for i in range(n)]) >= fav)

    def key(dist, intra, env):
        return (0, dist) if acceptable(intra, env) else (1, intra + env)

    best = None
    for dist, d in hits[:maxcheck]:
        intra, env, w = overlap(sc, d)
        if best is None or key(dist, intra, env) < key(best[0], best[3], best[4]):
            best = (dist, list(d), rota_score(reval, resname, [cur[i] + d[i] for i in range(n)]), intra, env, w)
        if acceptable(intra, env):
            break
    if best is None:
        return None
    # 3-degree steps around it toward the current conformation, keeping it acceptable (or no worse)
    base = best[1]
    for dist, d in sorted((sum((base[i] + dd[i]) ** 2 for i in range(n)), [base[i] + dd[i] for i in range(n)])
                          for dd in itertools.product(*[range(-15, 16, 3)] * n)):
        if dist >= best[0]:
            break
        s = rota_score(reval, resname, [cur[i] + d[i] for i in range(n)])
        if s < fav:
            continue
        intra, env, w = overlap(sc, d)
        if acceptable(intra, env) or (not acceptable(best[3], best[4]) and intra + env <= best[3] + best[4]):
            best = (dist, d, s, intra, env, w)
            break
    return best

def energy(score):
    """The scorer's energy of a rotalyze/ramalyze score in %: z^2, p = score/100 two-sided."""
    p = score / 100.0
    if p <= 0:
        return 99.0
    return min(99.0, NormalDist().inv_cdf(1 - p / 2) ** 2)

def protected(path):
    """{'rama': residue numbers, 'rota': residue numbers} named by the override file's TORSION OVERRIDE lines."""
    out = dict(rama=set(), rota=set())
    if not path or not os.path.exists(path):
        return out
    for line in open(path):
        if not line.startswith("TORS") or "OVERRIDE" not in line or "|" not in line:
            continue
        atoms = line.split("|", 1)[1].split()
        names = [a.split("_")[0] for a in atoms]
        if len(atoms) < 4 or "_" not in atoms[0]:
            continue
        if names[0] == "CA" and names[-1] == "CA":
            continue                                    # an omega
        kind = "rama" if all(n in ("N", "CA", "C") for n in names[:4]) else "rota"
        out[kind].add(int(re.sub("[^0-9-]", "", atoms[0].split("_")[1])))
    return out

def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    model = sys.argv[1]
    o = dict(overridefile="", cut=2.0, fav=5.0, sigma=10.0, out="")
    for a in sys.argv[2:]:
        k, v = a.split("=", 1)
        if k not in o:
            sys.exit("unknown option %s" % k)
        o[k] = v if isinstance(o[k], str) else float(v)
    out = o["out"] or re.sub(r"\.pdb$", "", model) + "_rotarama.txt"
    h = iotbx.pdb.input(file_name=model).construct_hierarchy()
    h.atoms().reset_i_seq()
    idx = conformer_index(h)
    reval, rama_eval = RotamerEval(), ramachandran_eval.RamachandranEval()
    prot = protected(o["overridefile"])

    def residue(r):
        got = idx.get((r.chain_id.strip(), r.resseq_as_int(), r.altloc.strip())) or \
              idx.get((r.chain_id.strip(), r.resseq_as_int(), ""))
        return got[0][got[1]] if got else None

    def label(r):
        return "%s%d%s" % (r.chain_id.strip() or "_", r.resseq_as_int(), r.altloc.strip() or "_")

    items, skipped = [], []
    for r in rotalyze(pdb_hierarchy=h, outliers_only=False, out=io.StringIO()).results:
        rn = r.resname.strip()
        if r.score >= o["cut"] or rn not in CHIS or rn == "PRO" or not (r.occupancy or 0) > 0:
            continue
        if r.resseq_as_int() in prot["rota"]:
            skipped.append("rota %s (override)" % label(r))
            continue
        res = residue(r)
        if res is None:
            continue
        quads = rota_quads(res, rn)
        cur = [dihedral(*[a.xyz for a in q]) for q in quads]
        best = nearest_clean_rotamer(reval, rn, cur, o["fav"] / 100.0, SideChain(h, res, quads))
        if best is None or not acceptable(best[3], best[4]):
            # pushing it into another clash would not help: left to the other categories (or an override)
            skipped.append("rota %s (no clash-free Favored rotamer%s)" % (
                label(r), "" if best is None else "; least overlap %.2f inside, %.2f around" % (best[3], best[4])))
            continue
        items.append(("ROTA", energy(r.score), label(r), rn, r.score, quads, cur, best))
    for r in ramalyze(pdb_hierarchy=h, outliers_only=False, out=io.StringIO()).results:
        if r.score >= o["cut"]:
            continue
        if r.resseq_as_int() in prot["rama"]:
            skipped.append("rama %s (override)" % label(r))
            continue
        got = rama_quads(idx, r.chain_id.strip(), r.resseq_as_int(), r.altloc.strip())
        if not got:
            continue
        quads = got[0]
        best = nearest_rama(rama_eval, rama_type_string(r), r.phi, r.psi, o["fav"] / 100.0)
        if best is None:
            print("rotarama: no Favored phi/psi near %s %s" % (label(r), r.resname.strip()), file=sys.stderr)
            continue
        cur = [dihedral(*[a.xyz for a in q]) for q in quads]
        items.append(("RAMA", energy(r.score), label(r), r.resname.strip(), r.score, quads, cur, best))

    items.sort(key=lambda x: -x[1])
    lines = []
    for cat, e, lab, rn, score, quads, cur, best in items:
        for q, c, d in zip(quads, cur, best[1]):
            atoms = " ".join(" ".join(spec(a)) for a in q)
            lines.append("%s %.4f %s TORSION %s %.4f %.6f 0" % (cat, e, lab, atoms, wrap(c + d), o["sigma"]))
        clash = ""
        if cat == "ROTA":
            clash = "; overlap inside %.2f, with surroundings %.2f A%s%s" % (
                best[3], best[4], "" if acceptable(best[3], best[4]) else ", NOT clean",
                "; worst " + best[5] if best[5] else "")
        print("rotarama: %s %-8s %-3s %6.2f %% (E %5.2f) %s -> change %s (%.1f %%%s)" % (
            cat, lab, rn, score, e, "/".join("%.0f" % (x % 360 if cat == "ROTA" else x) for x in cur),
            "/".join("%+.0f" % x for x in best[1]), 100 * best[2], clash))
    open(out, "w").write("".join(l + "\n" for l in lines))
    print("rotarama: %d rotamer and %d Rama items below %g %% -> %s (%d dihedrals); left alone: %s" % (
        sum(1 for x in items if x[0] == "ROTA"), sum(1 for x in items if x[0] == "RAMA"), o["cut"], out, len(lines),
        ", ".join(skipped) or "none"))

if __name__ == "__main__":
    main()
