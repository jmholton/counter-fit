"""
rotarama_pressure.py  - James Holton  Nov-26

What does the density say if the factory corrects the rotamer and Rama items it cannot fix today?  Every rotalyze /
ramalyze item of the model scored below cut % (MolProbity's Favored line is 2 %) is restrained to the nearest
conformation scored at least fav %: a rotamer through its chis, a Rama residue through phi and psi.  The yardstick:
for each item, nref well-fitting Favored residues (score >= 30 %) of the same kind (same residue name for rotamers, same
Rama class for Rama), closest in occupancy and at least 3 residues from every other test, pushed by the same angle
changes: what moving a residue the data like that far does to the density.

  phenix.python rotarama_pressure.py model.pdb default.geo phenix_fudge.eff [cut=2] [fav=5] [sigma=2] [nref=2]
      [out=pressure]

Writes <out>.eff (harmonic dihedral edits, sigma degrees, to current + change), <out>_fudge.eff (phenix_fudge.eff
without its own edits of those dihedrals, for the pressured refinement) and <out>_items.jsonl (one line per tested
residue for rotarama_attrib.py).  Needs outlier_test.py and fudgeify.py next to it.
"""

import sys
import os
import io
import json
import itertools

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import iotbx.pdb
from mmtbx.rotamer.rotamer_eval import RotamerEval
from mmtbx.rotamer import ramachandran_eval
from mmtbx.validation import ramalyze as ramalyze_module
from mmtbx.validation.ramalyze import ramalyze
from mmtbx.validation.rotalyze import rotalyze
from outlier_test import CHIS, BACKBONE, conformer_index, atom_by_name, dihedral, is_h
from fudgeify import load_dihedrals, asel, blank

SYM = {"PHE": 1, "TYR": 1, "ASP": 1, "GLU": 2}     # chi whose atoms are named symmetrically (180 deg equivalent)

def wrap(x):
    return (x + 180.0) % 360.0 - 180.0

def rota_score(reval, resname, chis):
    """rotalyze's score: RotamerEval wants every chi in -180..180 (0..360 is wrong for the symmetric chis of
    Asp/Glu/Phe/Tyr; checked on all 216 rotamers of the Mac1 control's start_165)."""
    return reval.evaluate(resname.lower(), [wrap(c) for c in chis]) or 0.0

def nearest_rotamer(reval, resname, cur, fav):
    """Smallest chi change (degrees, Euclidean) to a point scored >= fav: a 15-degree grid, then 3-degree steps
    around its 5 nearest hits."""
    n, sym = len(cur), SYM.get(resname)
    coarse = [range(-90, 90, 15) if i == sym else range(-180, 180, 15) for i in range(n)]
    hits = []
    for d in itertools.product(*coarse):
        if rota_score(reval, resname, [cur[i] + d[i] for i in range(n)]) >= fav:
            hits.append((sum(x * x for x in d), d))
    hits.sort()
    best = None
    for dist0, d0 in hits[:5]:
        for dd in itertools.product(*[range(-15, 16, 3)] * n):
            d = [d0[i] + dd[i] for i in range(n)]
            dist = sum(x * x for x in d)
            if best is not None and dist >= best[0]:
                continue
            s = rota_score(reval, resname, [cur[i] + d[i] for i in range(n)])
            if s >= fav:
                best = (dist, d, s)
    return best

def nearest_rama(rama_eval, rtype, phi, psi, fav):
    best = None
    for dphi in range(-120, 121, 2):
        for dpsi in range(-120, 121, 2):
            dist = dphi * dphi + dpsi * dpsi
            if best is not None and dist >= best[0]:
                continue
            s = rama_eval.evaluate(rtype, [wrap(phi + dphi), wrap(psi + dpsi)])
            if s is not None and s >= fav:
                best = (dist, [dphi, dpsi], s)
    return best

def rama_type_string(r):
    """The RamaEval table name of a ramalyze result (phenix keeps it as an index into res_types)."""
    names = getattr(ramalyze_module, "res_types", None)
    for attr in ("res_type", "rama_type"):
        v = getattr(r, attr, None)
        if isinstance(v, int) and names and 0 <= v < len(names):
            return names[v]
        if isinstance(v, str) and v:
            return v
    sys.exit("cannot tell the Rama class of %s" % r.id_str())

def spec(atom):
    rg = atom.parent().parent()
    return (blank(rg.parent().id), rg.resseq.strip(), atom.name.strip(), blank(atom.parent().altloc))

def rota_quads(residue, resname):
    out = []
    for names in CHIS[resname]:
        atoms = [atom_by_name(residue, n) for n in names]
        if not all(atoms):
            break
        out.append(atoms)
    return out

def rama_quads(idx, chain, resseq, alt):
    got = idx.get((chain, resseq, alt)) or idx.get((chain, resseq, ""))
    if not got:
        return None
    res, i = got
    if i == 0 or i == len(res) - 1:
        return None
    prev, this, nxt = res[i - 1], res[i], res[i + 1]
    if nxt.resseq_as_int() - this.resseq_as_int() != 1 or this.resseq_as_int() - prev.resseq_as_int() != 1:
        return None
    a = [atom_by_name(prev, "C"), atom_by_name(this, "N"), atom_by_name(this, "CA"), atom_by_name(this, "C"),
         atom_by_name(nxt, "N")]
    if not all(a):
        return None
    moved = [x for x in [atom_by_name(prev, "C"), atom_by_name(prev, "O")] + [atom_by_name(this, n) for n in
             ("N", "CA", "C", "O", "CB")] + [atom_by_name(nxt, "N")] if x is not None]
    return [a[0:4], a[1:5]], moved

def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    model, geo, fudge = sys.argv[1:4]
    o = dict(cut=2.0, fav=5.0, sigma=2.0, nref=2, out="pressure")
    for a in sys.argv[4:]:
        k, v = a.split("=", 1)
        o[k] = v if k == "out" else type(o[k])(v)
    h = iotbx.pdb.input(file_name=model).construct_hierarchy()
    idx = conformer_index(h)
    reval, rama_eval = RotamerEval(), ramachandran_eval.RamachandranEval()
    rots = rotalyze(pdb_hierarchy=h, outliers_only=False, out=io.StringIO()).results
    ramas = ramalyze(pdb_hierarchy=h, outliers_only=False, out=io.StringIO()).results

    def residue(r):
        got = idx.get((r.chain_id.strip(), r.resseq_as_int(), r.altloc.strip())) or \
              idx.get((r.chain_id.strip(), r.resseq_as_int(), ""))
        return got[0][got[1]] if got else None

    def occ_of(res):
        ca = atom_by_name(res, "CA")
        return ca.occ if ca is not None else 1.0

    def label(r):
        return "%s%d%s %s" % (r.chain_id.strip(), r.resseq_as_int(), r.altloc.strip() or "_", r.resname.strip())

    items, used = [], set()
    for r in rots:
        rn = r.resname.strip()
        if r.score >= o["cut"] or rn not in CHIS or rn == "PRO" or (r.occupancy is not None and r.occupancy <= 0):
            continue
        res = residue(r)
        if res is None:
            continue
        quads = rota_quads(res, rn)
        cur = [dihedral(*[a.xyz for a in q]) for q in quads]
        best = nearest_rotamer(reval, rn, cur, o["fav"] / 100.0)
        if best is None:
            print("no Favored rotamer found for %s" % label(r), file=sys.stderr)
            continue
        moved = [a for a in res.atoms() if a.name.strip() not in BACKBONE and not is_h(a)]
        items.append(dict(kind="rota", role="item", r=r, res=res, quads=quads, cur=cur, delta=best[1],
                          target_score=100 * best[2], moved=moved, occ=occ_of(res)))
        used.add(r.resseq_as_int())
    for r in ramas:
        if r.score >= o["cut"]:
            continue
        rtype = rama_type_string(r)
        got = rama_quads(idx, r.chain_id.strip(), r.resseq_as_int(), r.altloc.strip())
        if not got:
            continue
        quads, moved = got
        best = nearest_rama(rama_eval, rtype, r.phi, r.psi, o["fav"] / 100.0)
        if best is None:
            print("no Favored phi/psi found for %s" % label(r), file=sys.stderr)
            continue
        cur = [dihedral(*[a.xyz for a in q]) for q in quads]
        items.append(dict(kind="rama", role="item", r=r, res=residue(r), quads=quads, cur=cur, delta=best[1],
                          target_score=100 * best[2], moved=moved, occ=occ_of(residue(r)), rtype=rtype))
        used.add(r.resseq_as_int())

    # references: same kind, Favored (>= 30 %), nearest occupancy, >= 3 residues from every other tested residue
    refs = []
    for it in [x for x in items]:
        n = it["r"].resseq_as_int()
        if it["kind"] == "rota":
            cands = [r for r in rots if r.resname.strip() == it["r"].resname.strip() and r.score >= 30]
        else:
            cands = [r for r in ramas if r.score >= 30 and rama_type_string(r) == it["rtype"]]
        cands = [r for r in cands if residue(r) is not None]
        cands.sort(key=lambda r: (abs(occ_of(residue(r)) - it["occ"]), r.resseq_as_int()))
        got = 0
        for r in cands:
            if got >= o["nref"]:
                break
            if any(abs(r.resseq_as_int() - u) < 3 for u in used):
                continue
            res = residue(r)
            if it["kind"] == "rota":
                quads = rota_quads(res, r.resname.strip())
                if len(quads) != len(it["quads"]):
                    continue
                moved = [a for a in res.atoms() if a.name.strip() not in BACKBONE and not is_h(a)]
            else:
                q = rama_quads(idx, r.chain_id.strip(), r.resseq_as_int(), r.altloc.strip())
                if not q:
                    continue
                quads, moved = q
            cur = [dihedral(*[a.xyz for a in q]) for q in quads]
            refs.append(dict(kind=it["kind"], role="ref", of=label(it["r"]), r=r, res=res, quads=quads, cur=cur,
                             delta=it["delta"], target_score=None, moved=moved, occ=occ_of(res)))
            used.add(r.resseq_as_int())
            got += 1

    dihedrals = load_dihedrals(geo)
    eff = ["refinement {", "  geometry_restraints.edits {"]
    pressed = set()
    with open(o["out"] + "_items.jsonl", "w") as f:
        for x in items + refs:
            targets = [x["cur"][i] + x["delta"][i] for i in range(len(x["quads"]))]
            for q, t in zip(x["quads"], targets):
                sp = tuple(spec(a) for a in q)
                if frozenset(asel(*a) for a in sp) in pressed:
                    continue        # conformers sharing these atoms (e.g. a blank backbone): one edit
                action = "change" if (sp in dihedrals or sp[::-1] in dihedrals) else "add"
                eff += ["    dihedral {", "      action = *%s" % action]
                eff += ['      atom_selection_%d = "%s"' % (i + 1, asel(*a)) for i, a in enumerate(sp)]
                eff += ["      angle_ideal = %.4f" % wrap(t), "      sigma = %.4f" % o["sigma"], "      periodicity = 0",
                        "    }"]
                pressed.add(frozenset(asel(*a) for a in sp))
            f.write(json.dumps(dict(
                kind=x["kind"], role=x["role"], label=label(x["r"]), of=x.get("of", ""),
                chain=x["r"].chain_id.strip(), resseq=x["r"].resseq_as_int(), altloc=x["r"].altloc.strip(),
                resname=x["r"].resname.strip(), occ=round(x["occ"], 2), score=round(x["r"].score, 2),
                target_score=None if x["target_score"] is None else round(x["target_score"], 1),
                cur=[round(c, 1) for c in x["cur"]], delta=[round(d, 1) for d in x["delta"]],
                quads=[[list(spec(a)) for a in q] for q in x["quads"]],
                atoms=[[a.parent().parent().resseq_as_int(), a.parent().altloc.strip(), a.name.strip()]
                       for a in x["moved"]])) + "\n")
            print("%-4s %-4s %-14s occ %.2f score %6.2f %%  %s  change %s -> %s%s" % (
                x["kind"], x["role"], label(x["r"]), x["occ"], x["r"].score,
                "/".join("%.0f" % (c % 360 if x["kind"] == "rota" else c) for c in x["cur"]),
                "/".join("%+.0f" % d for d in x["delta"]),
                "" if x["target_score"] is None else " %.1f %%" % x["target_score"],
                "" if x["role"] == "item" else "  (ref for %s)" % x["of"]))
    eff += ["  }", "}"]
    open(o["out"] + ".eff", "w").write("\n".join(eff) + "\n")

    # the pressured run's fudge eff: drop the factory's own edits of the pressed dihedrals (two edits of one dihedral)
    lines, out, dropped, i = open(fudge).read().split("\n"), [], 0, 0
    while i < len(lines):
        if lines[i].strip() == "dihedral {":
            j = i
            while lines[j].strip() != "}":
                j += 1
            sels = frozenset(l.split('"')[1] for l in lines[i:j] if "atom_selection_" in l and '"' in l)
            if sels in pressed:
                dropped += 1
                i = j + 1
                continue
        out.append(lines[i])
        i += 1
    open(o["out"] + "_fudge.eff", "w").write("\n".join(out))
    print("%d items (%d rota, %d rama), %d references, %d dihedral edits; %d of the factory's edits of them dropped" % (
        len(items), sum(1 for x in items if x["kind"] == "rota"), sum(1 for x in items if x["kind"] == "rama"),
        len(refs), len(pressed), dropped))

if __name__ == "__main__":
    main()
