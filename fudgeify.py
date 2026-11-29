#!/usr/bin/env python3
"""
fudgeify.py  - James Holton  Oct-26

Read the fullgeo output of molprobify and generate phenix geometry
correction restraints, accumulating sigma-tightening state in fudge_table.txt.

Each call is one ground_factory cycle: the worst maxadd outliers of each type
(or bonds=N, angles=N, torsions=N, planes=N, crowbars=N for one category)
are added or tightened (sigma/1.5, or sigma/X with tighten=X, which
ground_factory's backoff lowers; down to the floors reweight_opts uses), and
every other entry is relaxed (sigma*1.01); NONBOND, BOND and PLANE entries are
dropped once relaxed to sigma 5.  A new BOND, ANGLE or TORSION entry changes
phenix's own restraint, so it starts at natural sigma/1.5; such an entry is
dropped once relaxed back to that restraint's own sigma (the scorer's for
bonds and angles, default.geo's for dihedrals, so omega_esd for omegas), and
is tightened from it if it is looser: past it the edit would make the
restraint looser than phenix's own.  Every cycle, each
BOND and ANGLE entry takes the scorer's current ideal from fullgeo: with CDL
on in scoring, backbone ideals follow phi/psi, so an entry keeps the value the
model is scored against now, not the one it had when it was added.  Every
other bond and angle whose scorer ideal or sigma differs from phenix's own
(default.geo, refinement with CDL off) gets an edit with the scorer's values,
rebuilt each cycle and not kept in the table, so refinement aims at what is
scored.  Refinement needs CDL off for this (ground_factory refine_cdl=False):
phenix's CDL rewrites backbone bonds every macro-cycle, undoing their edits.

Contacts get crowbars (NONBOND entries): a bond that only pushes, from dmin
out to dmin+2 (distance_ideal dmin+1, slack 1).  The worst probe clashes
(<prefix>_clashes.txt) and the worst scored contacts (fullgeo NONBOND
lines) are chosen separately, crowbars=N of each per cycle (default maxadd).  A hydrogen is replaced by its parent
heavy atom, since crowbarring a hydrogen only bends it, and dmin is the
parents' contact distance plus the overlap (plus 0.1 per hydrogen replaced,
for scored contacts).  Parents that phenix does not treat as a contact
(bonded or angle neighbours) get no crowbar.  A new crowbar starts at
sigma 0.4.  A crowbar chosen again once it is at the sigma floor is
lengthened instead: dmin grows by 0.1 per cycle, as in gf7.

phenix puts a crowbar in its bond graph, so the contacts between each
crowbar atom and the other atom's bonded neighbours (1-3) are switched off,
and the next shell (1-4) is scaled down.  Those contacts are still scored;
each cycle they are listed under their crowbar in <prefix>_crowbars.txt.

Planes out of plane get a second planarity restraint (PLANE entries), on the
heavy atoms of phenix's plane (default.geo), measured in the model
(<prefix>.pdb).  phenix refuses a plane it already has, so a heavy-atom copy
of one of its own planes drops its best-fitting atom; a 4-atom copy (a
peptide's CA, C, O, N) is restrained instead by an improper dihedral on the
same 4 atoms (a TORSION entry), which is the one way 4 atoms leave a plane.
Like crowbars, they add a restraint, so they start at phenix's sigma.

Omegas (CA C N CA torsions) are their own category (omegas=N per cycle,
default maxadd), ranked by molprobify's omega energy rather than phenix's:
molprobify's sigma is 4.01 degrees, phenix's 5, so an omega phenix calls
fine can still score.  Next to a proline the energy is divided by 3, as
molprobify does.  The scored average over all omegas is phenix's sigma
showing; ground_factory omega_esd=X changes that sigma for every omega.

Rotamers and Ramachandran residues (rotarama=FILE from rotarama_targets.py;
ground_factory rotarama=1) are two more categories, ROTA and RAMA: rotas=N
and ramas=N residues per cycle (default maxadd), every dihedral of a picked
residue (its chis, or phi and psi) restrained harmonically to the nearest
Favored conformation.  Their table entries are TORSION lines marked rr=ROTA
or rr=RAMA; each time a residue is picked its entries take its current
target (and, if that target is new to the entry, the starting sigma again).
A chi changes phenix's own restraint, so it follows the rules above
(starts at natural sigma/1.5, dropped when relaxed back to it); phi and psi
are added restraints, starting at the file's sigma and dropped once relaxed
to 30 degrees.  Picks of these come before the torsion category's, so a chi
both name is restrained to the rotamer target.  A residue whose rotamer is
restrained or proposed keeps no crowbar between its own atoms, old or new: a
crowbar learned in the old rotamer hides contacts of the new one from phenix.
Their sigma stops at RR_FLOOR (2 degrees); their entries count the residue's
picks (picks=N), which ground_factory's graduation step (grad_step.py) reads;
and no other category's proposal tightens them.

Table format (fudge_table.txt):
  NONBOND  C1 R1 A1 F1  C2 R2 A2 F2  dmin sigma
  BOND     C1 R1 A1 F1  C2 R2 A2 F2  value sigma
  ANGLE    C1 R1 A1 F1  C2 R2 A2 F2  C3 R3 A3 F3  value sigma
  TORSION  C1 R1 A1 F1  C2 R2 A2 F2  C3 R3 A3 F3  C4 R4 A4 F4  value sigma period
  PLANE    sigma  C1 R1 A1 F1  C2 R2 A2 F2  ...
A NONBOND with a symmetry mate ends in sym=OP, the operator applied to the
second atom.

Atom fields: C=chain, R=resi, A=atomname, F=altid  ("_" = blank)
"""

import sys
import os
import re
import math
import shutil
import argparse
from fractions import Fraction
from functools import lru_cache

# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("fullgeo", help="fullgeo file from molprobify")
    p.add_argument("--table",       default="fudge_table.txt")
    p.add_argument("--maxadd",      type=int,   default=1)
    p.add_argument("--crowbars",    type=int,   default=-1,
                   help="clashes and contacts crowbarred per cycle, each (default maxadd)")
    p.add_argument("--bonds",       type=int,   default=-1, help="bonds per cycle (default maxadd)")
    p.add_argument("--angles",      type=int,   default=-1, help="angles per cycle (default maxadd)")
    p.add_argument("--torsions",    type=int,   default=-1,
                   help="torsions, CB deviations included, per cycle (default maxadd)")
    p.add_argument("--planes",      type=int,   default=-1, help="planes per cycle (default maxadd)")
    p.add_argument("--omegas",      type=int,   default=-1, help="omegas per cycle (default maxadd)")
    p.add_argument("--rotarama",    default="", help="rotamer/Rama proposals from rotarama_targets.py")
    p.add_argument("--rotas",       type=int,   default=-1, help="rotamer residues per cycle (default maxadd)")
    p.add_argument("--ramas",       type=int,   default=-1, help="Rama residues per cycle (default maxadd)")
    p.add_argument("--omega_esd",   type=float, default=0.0,
                   help="phenix's omega sigma in refinement, if overridden (ground_factory omega_esd)")
    p.add_argument("--tighten",     type=float, default=1.5,
                   help="sigma is divided by this when an entry is added or tightened (ground_factory backoff)")
    p.add_argument("--sigma_fudge", type=float, default=1.0)
    p.add_argument("--outfile",     default="phenix_fudge.eff")
    p.add_argument("--geo",         default="default.geo")
    p.add_argument("--cbetadev",    default="")
    p.add_argument("--overridefile",default="")
    p.add_argument("--clashes",     default="", help="probe clashes (default <prefix>_clashes.txt)")
    p.add_argument("--watch",       default="", help="crowbar side effects (default <prefix>_crowbars.txt)")
    p.add_argument("--pdb",         default="", help="model, for plane deviations (default <prefix>.pdb)")

    # Accept "key=val" positional arguments in tcsh style
    argv_clean = []
    kv_args = {}
    for a in sys.argv[1:]:
        if "=" in a and not a.startswith("-"):
            k, v = a.split("=", 1)
            kv_args[k] = v
        else:
            argv_clean.append(a)

    args = p.parse_args(argv_clean)
    for k, v in kv_args.items():
        if hasattr(args, k):
            attr = getattr(args, k)
            if isinstance(attr, int):
                setattr(args, k, int(v))
            elif isinstance(attr, float):
                setattr(args, k, float(v))
            else:
                setattr(args, k, v)
        elif k == "fullgeo":
            args.fullgeo = v
    return args

# ---------------------------------------------------------------------------
# Atom field helpers
# ---------------------------------------------------------------------------

def blank(s):
    s = s.strip()
    return "_" if s == "" else s

def parse_atom(spec_word_list):
    """Given split words from one atom in the fullgeo pipe section:
       ATOM ALTID RESNAME CHAIN RESI
    Return (chain, resi, atomname, altid) normalized, resi as int string.
    """
    if len(spec_word_list) < 5:
        return None
    atom = spec_word_list[0].strip()
    altid = blank(spec_word_list[1])
    chain = blank(spec_word_list[3])
    resi  = spec_word_list[4].strip()
    return (chain, resi, atom, altid)

def parse_atom_specs(pipe_section):
    """Split the pipe-section into per-atom tuples.
    Atoms are separated by ' - '.
    Returns list of (C, R, A, F) tuples.
    """
    parts = re.split(r'\s+-\s+', pipe_section.strip())
    atoms = []
    for p in parts:
        words = p.split()
        a = parse_atom(words)
        if a:
            atoms.append(a)
    return atoms

def is_heavy(atomname):
    return not atomname.startswith("H")

def load_dihedrals(geo_path):
    """Every dihedral phenix already restrains, from a phenix.refine .geo
    file: its atoms as a tuple of (C, R, A, F), mapped to its sigma (None if
    unreadable).  phenix refuses to *add these."""
    dihedrals = {}
    if not geo_path or not os.path.exists(geo_path):
        return dihedrals
    with open(geo_path) as f:
        lines = iter(f)
        for line in lines:
            if not line.startswith("dihedral pdb="):
                continue
            ids = [line] + [next(lines, "") for i in range(3)]
            atoms = []
            for s in ids:
                w = s.split('"')
                if len(w) < 2 or len(w[1]) < 15:
                    break
                pid = w[1]
                atoms.append((blank(pid[9]), pid[10:15].strip(), pid[0:4].strip(), blank(pid[4])))
            if len(atoms) == 4:
                # ideal model delta periodicity sigma weight residual
                next(lines, "")
                values = next(lines, "").split()
                try:
                    sigma = float(values[4])
                except (IndexError, ValueError):
                    sigma = None
                dihedrals[tuple(atoms)] = sigma
    return dihedrals

# ---------------------------------------------------------------------------
# Step 1: Extract proposals from fullgeo
# ---------------------------------------------------------------------------

def entry_key(fields, attrs):
    """Identity of an entry (atoms and symmetry, not sigma/value), as text."""
    t = fields[0]
    if t == "NONBOND" and not attrs.get("sym"):
        k = [t] + min(fields[1:5], fields[5:9]) + max(fields[1:5], fields[5:9])
    elif t in ("NONBOND", "BOND"):
        k = fields[:9]      # type + 2 atoms (4 fields each)
    elif t == "ANGLE":
        k = fields[:13]     # type + 3 atoms
    elif t == "TORSION":
        k = fields[:17]     # type + 4 atoms
    elif t == "PLANE":
        k = [t] + fields[2:]    # type sigma then atoms; key = atoms only
    else:
        k = fields
    if attrs.get("sym"):
        k = k + [attrs["sym"]]
    return " ".join(k)

def sigma_index(fields):
    """0-based index of sigma field in a fields list."""
    t = fields[0]
    if t == "TORSION":
        return len(fields) - 2
    elif t == "PLANE":
        return 1
    else:
        return len(fields) - 1

def load_resnames(fullgeo_path):
    """Residue name of every residue number in the fullgeo atom specs."""
    resnames = {}
    with open(fullgeo_path) as f:
        for line in f:
            if "|" in line:
                for p in re.split(r'\s+-\s+', line.split("|", 1)[1].strip()):
                    w = p.split()
                    if len(w) >= 5 and w[4].lstrip("-").isdigit():
                        resnames[int(w[4])] = w[2]
    return resnames

def omega_energy(omega, resi, resnames):
    """molprobify's omega energy (its allomegas): sigma 4.01 degrees, divided
    by 3 for each proline next to residue resi (the omega's first CA)."""
    om = math.radians(omega)
    npro = sum(resnames.get(resi + d) == "PRO" for d in (-1, 1))
    return ((math.sin(om) / math.sin(math.radians(4.01398721805631)))**2
            + (1 + math.cos(om))**10) / (2 * npro + 1)

def extract_proposals(fullgeo_path, sigma_fudge, geo_path="", cbetadev_path="", override_path="",
                      omega_esd=0.0):
    """Return list of (fields, attrs) proposals from fullgeo, worst first."""
    proposals = []

    # Overridden torsions:  TORSION OVERRIDE target sigma | A_resi A_resi A_resi A_resi
    overridden = set()
    if override_path and os.path.exists(override_path):
        with open(override_path) as f:
            for line in f:
                if line.startswith("TORSION") and "OVERRIDE" in line and "|" in line:
                    overridden.add(tuple(line.split("|", 1)[1].split()))

    resnames = load_resnames(fullgeo_path)
    with open(fullgeo_path) as f:
        for line in f:
            line = line.rstrip()
            if not line or "|" not in line:
                continue
            head, pipe = line.split("|", 1)
            fields_head = head.split()
            if not fields_head:
                continue
            typ = fields_head[0]
            # contacts are handled by crowbar_proposals
            if typ not in ("BOND", "ANGLE", "TORSION", "PLANE"):
                continue

            try:
                energy = float(fields_head[1])
                delta  = float(fields_head[2])
                obs    = float(fields_head[3])
                ideal  = float(fields_head[4])
                sigma_nat = float(fields_head[5])
            except (IndexError, ValueError):
                continue

            # omegas are judged by their scored energy, below
            if energy <= sigma_fudge and typ != "TORSION":
                continue

            # contact with a symmetry mate: operator applies to the second atom
            sym = ""
            m = re.search(r"\s+symop=(\S+)", pipe)
            if m:
                sym = m.group(1)
                pipe = pipe[:m.start()]

            atoms = parse_atom_specs(pipe)

            if typ == "BOND":
                if len(atoms) < 2:
                    continue
                # phenix cannot *change a bond between symmetry mates
                if sym:
                    continue
                c1,r1,a1,f1 = atoms[0]
                c2,r2,a2,f2 = atoms[1]
                if not (is_heavy(a1) and is_heavy(a2)):
                    continue
                if a1 == "SG" and a2 == "SG":
                    continue
                sigma_use = max(sigma_nat, 0.001)
                proposals.append((["BOND", c1,r1,a1,f1, c2,r2,a2,f2, f"{ideal:.4f}", f"{sigma_use:.6f}"], {"_energy": energy}))

            elif typ == "ANGLE":
                if len(atoms) < 3:
                    continue
                c1,r1,a1,f1 = atoms[0]
                c2,r2,a2,f2 = atoms[1]
                c3,r3,a3,f3 = atoms[2]
                if not all(is_heavy(a) for a in (a1,a2,a3)):
                    continue
                sigma_use = max(sigma_nat, 0.001)
                proposals.append((["ANGLE", c1,r1,a1,f1, c2,r2,a2,f2, c3,r3,a3,f3, f"{ideal:.4f}", f"{sigma_use:.6f}"], {"_energy": energy}))

            elif typ == "TORSION":
                if len(atoms) < 4:
                    continue
                c1,r1,a1,f1 = atoms[0]
                c2,r2,a2,f2 = atoms[1]
                c3,r3,a3,f3 = atoms[2]
                c4,r4,a4,f4 = atoms[3]
                if not all(is_heavy(a) for a in (a1,a2,a3,a4)):
                    continue
                # Skip N/C-CA-CB (CBdev)
                if a3 == "CA" and a4 == "CB" and a1 in ("N","C") and a2 in ("N","C"):
                    continue
                # Skip torsions named in the override file (either direction)
                ov = tuple(f"{a}_{r}" for c, r, a, f in atoms[:4])
                if ov in overridden or ov[::-1] in overridden:
                    continue
                # omega (CA C N CA): its own category, ranked by molprobify's omega
                # energy (sigma 4.01 deg; phenix restrains it at 5).  A cis peptide
                # scores ~1000 there, but tightening it cannot help, so it is left out
                attrs = {"_energy": energy}
                if (a1,a2,a3,a4) in (("CA","C","N","CA"), ("CA","N","C","CA")):
                    if abs(ideal) < 90:
                        continue
                    energy = omega_energy(obs, int(r1), resnames)
                    attrs = {"_via": "OMEGA", "_energy": energy}
                    # fullgeo has phenix's default sigma; omega_esd overrides it in refinement
                    if omega_esd > 0:
                        sigma_nat = min(sigma_nat, omega_esd)
                if energy <= sigma_fudge:
                    continue
                sigma_use = max(sigma_nat, 0.001)
                proposals.append((["TORSION", c1,r1,a1,f1, c2,r2,a2,f2, c3,r3,a3,f3, c4,r4,a4,f4,
                                   f"{ideal:.4f}", f"{sigma_use:.6f}", "0"], attrs))

    # CBdev pseudo-dihedrals, from phenix.cbetadev output (molprobify's <prefix>_cbetadev.log):
    #   pdb:alt:res:chainID:resnum:dev:dihedralNABB:Occ:ALT:
    # energy = (dev/0.05)^2, as molprobify scores it; ideals as phenix c_beta.py
    if cbetadev_path and os.path.exists(cbetadev_path):
        ideal_ncab = {
            "ala":122.9, "pro":115.1, "val":123.4, "thr":123.4,
            "ile":123.4, "gly":121.6,
        }
        ideal_cnab = {
            "ala":-122.6, "pro":-120.7, "val":-122.0, "thr":-122.0,
            "ile":-122.0, "gly":-121.6,
        }
        with open(cbetadev_path) as f:
            for line in f:
                cols = line.split(":")
                if len(cols) < 6 or line.startswith(("pdb:", "SUMMARY")):
                    continue
                try:
                    en = (float(cols[5]) / 0.05)**2
                except ValueError:
                    continue
                if en <= sigma_fudge:
                    continue
                alt = blank(cols[1]); res = cols[2].strip().lower()
                c   = blank(cols[3]); r   = cols[4].strip()
                ncab = ideal_ncab.get(res, 122.8)
                cnab = ideal_cnab.get(res, -122.6)
                for v, desc in [(ncab,"N"), (cnab,"C")]:
                    proposals.append((["TORSION", c,r,desc,alt, c,r,("C" if desc=="N" else "N"),alt,
                                       c,r,"CA",alt, c,r,"CB",alt, f"{v:.4f}", "2.5", "0"],
                                      {"_via": "CBDEV", "_energy": en}))

    # worst first across fullgeo and CBdev (stable, so ties keep file order)
    proposals.sort(key=lambda p: -p[1].get("_energy", 0.0))
    return proposals

def rotarama_proposals(path):
    """Rotamer and Rama proposals from rotarama_targets.py, one per dihedral, worst residue first:
       ROTA|RAMA energy item TORSION C1 R1 A1 F1 ... C4 R4 A4 F4 target sigma period"""
    proposals = []
    if not path or not os.path.exists(path):
        return proposals
    with open(path) as f:
        for line in f:
            w = line.split()
            if len(w) != 23 or w[0] not in ("ROTA", "RAMA") or w[3] != "TORSION":
                continue
            proposals.append((w[3:], {"_via": w[0], "_energy": float(w[1]), "_item": w[2]}))
    proposals.sort(key=lambda p: -p[1]["_energy"])
    return proposals

def rotamer_residues(entries):
    """(chain, resi) -> altids of every residue whose rotamer the table restrains (rr=ROTA) or a ROTA proposal names
    (the altid of its chis' last atom: the side chain's conformer)."""
    out = {}
    for fields, attrs in entries:
        if fields[0] == "TORSION" and "ROTA" in (attrs.get("rr"), attrs.get("_via")):
            c, r, a, f = fields[13:17]
            out.setdefault((c, r), set()).add(f)
    return out

def intra_rotamer(fields, attrs, residues):
    """A crowbar between two atoms of one of those residues (its conformer or blank).  A crowbar is in phenix's bond
    graph, so one learned in the old rotamer switches off contacts of the new one: Mac1 Lys29 B's CA...CD crowbar hid
    HA...HD3 from phenix's nonbonded terms, and it sat at 1.7-1.8 A once the residue reached its Favored rotamer."""
    if fields[0] != "NONBOND" or attrs.get("sym"):
        return False
    (c1, r1, a1, f1), (c2, r2, a2, f2) = fields[1:5], fields[5:9]
    alts = residues.get((c1, r1))
    return (c1, r1) == (c2, r2) and alts is not None and f1 in alts | {"_"} and f2 in alts | {"_"}

# ---------------------------------------------------------------------------
# Planes
# ---------------------------------------------------------------------------

def load_planes(geo_path):
    """Every planarity phenix restrains, from a phenix.refine .geo file, as
    lists of ((C, R, A, F), sigma)."""
    planes, cur = [], None
    if not geo_path or not os.path.exists(geo_path):
        return planes
    with open(geo_path) as f:
        for line in f:
            if line.startswith("plane pdb="):
                cur = []
                planes.append(cur)
            elif cur is None or not line.startswith("      pdb="):
                cur = None
                continue
            w = line.split('"')
            pid = w[1]
            cur.append(((blank(pid[9]), pid[10:15].strip(), pid[0:4].strip(), blank(pid[4])),
                        float(w[2].split()[1])))
    return planes

def load_sites(pdb_path):
    """Coordinates of each atom (C, R, A, F) in a PDB file."""
    sites = {}
    with open(pdb_path) as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")):
                atom = (blank(line[21]), line[22:27].strip(), line[12:16].strip(), blank(line[16]))
                sites[atom] = tuple(float(line[i:i+8]) for i in (30, 38, 46))
    return sites

def sub(a, b):
    return [x - y for x, y in zip(a, b)]

def dot(a, b):
    return sum(x * y for x, y in zip(a, b))

def cross(a, b):
    return [a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]]

def smallest_eigenvector(m):
    """Unit eigenvector of the smallest eigenvalue of a symmetric 3x3 matrix,
    by Jacobi rotations."""
    a = [list(row) for row in m]
    v = [[float(i == j) for j in range(3)] for i in range(3)]
    for sweep in range(50):
        if sum(a[i][j]**2 for i in range(3) for j in range(3) if i != j) < 1e-30:
            break
        for p in range(2):
            for q in range(p + 1, 3):
                if a[p][q] == 0:
                    continue
                theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
                t = (1 if theta >= 0 else -1) / (abs(theta) + math.sqrt(theta*theta + 1))
                c = 1 / math.sqrt(t*t + 1)
                s = t * c
                for k in range(3):
                    a[k][p], a[k][q] = c*a[k][p] - s*a[k][q], s*a[k][p] + c*a[k][q]
                for k in range(3):
                    a[p][k], a[q][k] = c*a[p][k] - s*a[q][k], s*a[p][k] + c*a[q][k]
                for k in range(3):
                    v[k][p], v[k][q] = c*v[k][p] - s*v[k][q], s*v[k][p] + c*v[k][q]
    i = min(range(3), key=lambda i: a[i][i])
    return [v[k][i] for k in range(3)]

def plane_deviations(xyz, weights):
    """Distance of each site from the weighted least-squares plane, as phenix
    computes it."""
    w = sum(weights)
    centre = [sum(wi * p[k] for wi, p in zip(weights, xyz)) / w for k in range(3)]
    d = [sub(p, centre) for p in xyz]
    m = [[sum(wi * di[r] * di[c] for wi, di in zip(weights, d)) for c in range(3)] for r in range(3)]
    n = smallest_eigenvector(m)
    return [dot(di, n) for di in d]

def dihedral(p1, p2, p3, p4):
    b1, b2, b3 = sub(p2, p1), sub(p3, p2), sub(p4, p3)
    n1, n2 = cross(b1, b2), cross(b2, b3)
    m = cross(n1, [x / math.sqrt(dot(b2, b2)) for x in b2])
    return math.degrees(math.atan2(dot(m, n2), dot(n1, n2)))

def plane_proposals(fullgeo_path, planes, sites, neighbours, dihedrals, threshold):
    """Restraints for the planes whose atoms are out of plane, worst first.

    An atom is out of plane when both its score in fullgeo (after overrides)
    and its distance from the plane, measured here, exceed threshold: fullgeo
    does not say which of an atom's planes it is out of.  Planes are ranked
    by the fullgeo score, since molprobify scores its own hydrogens, which
    can move a plane's fit away from the one measured here.  The restraint is
    the plane's heavy atoms.  phenix refuses a plane it already has, so a
    copy of one of its own planes loses its best-fitting atom; a 4-atom copy
    (a peptide's CA, C, O, N) has one way out of plane, and the same 4 atoms
    are restrained by an improper dihedral instead: 0 or 180 degrees, sigma
    the plane's sigma over the 4th atom's distance from the dihedral axis.
    """
    scored = {}
    with open(fullgeo_path) as f:
        for line in f:
            if not line.startswith("PLANE") or "|" not in line:
                continue
            head, pipe = line.split("|", 1)
            try:
                energy = float(head.split()[1])
            except (IndexError, ValueError):
                continue
            atoms = parse_atom_specs(pipe)
            if atoms:
                scored[atoms[0]] = max(energy, scored.get(atoms[0], 0.0))

    own = {frozenset(a for a, s in plane) for plane in planes}
    found = []
    for plane in planes:
        atoms = [a for a, s in plane]
        if not all(a in sites for a in atoms):
            continue
        sigma = min(s for a, s in plane)
        dev = plane_deviations([sites[a] for a in atoms], [1 / s**2 for a, s in plane])
        energy = {a: scored.get(a, 0.0) if (d / s)**2 > threshold else 0.0
                  for (a, s), d in zip(plane, dev)}
        heavy = [a for a in atoms if is_heavy(a[2])]
        worst = max((energy[a] for a in heavy), default=0.0)
        if worst <= threshold or len(heavy) < 4:
            continue
        if frozenset(heavy) in own and len(heavy) > 4:
            heavy.remove(min(heavy, key=lambda a: abs(dev[atoms.index(a)])))
        if frozenset(heavy) not in own:
            fields = ["PLANE", f"{sigma:.6f}"] + [x for a in sorted(heavy) for x in a]
        elif len(heavy) == 4:
            # improper: the atom bonded to the other three goes last
            quad = tuple(sorted(heavy, key=lambda a: len(neighbours.get(a, set()) & set(heavy))))
            if quad in dihedrals or quad[::-1] in dihedrals:
                continue
            xyz = [sites[a] for a in quad]
            axis = sub(xyz[2], xyz[1])
            arm = sub(xyz[3], xyz[1])
            h = math.sqrt(dot(cross(axis, arm), cross(axis, arm)) / dot(axis, axis))
            ideal = 0.0 if abs(dihedral(*xyz)) < 90 else 180.0
            fields = (["TORSION"] + [x for a in quad for x in a] +
                      [f"{ideal:.4f}", f"{math.degrees(sigma / h):.6f}", "0"])
        else:
            continue
        found.append((worst, (fields, {"_via": "PLANE"})))
    found.sort(key=lambda e: -e[0])
    return [p for worst, p in found]

# ---------------------------------------------------------------------------
# Crowbars: restraints that push contacts apart
# ---------------------------------------------------------------------------

CROWBAR_SIGMA = 0.4   # sigma of a new crowbar
CROWBAR_STEP  = 0.1   # dmin added each cycle a crowbar at the floor is chosen

@lru_cache(maxsize=None)
def parse_symop(op):
    """A symmetry operator such as "-x+1/2,y,z+1" as a comparable
    (rotation, translation) pair; "" is the identity."""
    rot, trans = [], []
    for comp in (op or "x,y,z").lower().replace(" ", "").split(","):
        row, t = [0, 0, 0], Fraction(0)
        for sign, term in re.findall(r"([+-]?)([^+-]+)", comp):
            s = -1 if sign == "-" else 1
            if term in ("x", "y", "z"):
                row["xyz".index(term)] += s
            else:
                t += s * Fraction(term)
        rot.append(tuple(row))
        trans.append(t)
    return tuple(rot), tuple(trans)

IDENTITY = parse_symop("")

@lru_cache(maxsize=None)
def inverse_symop(op):
    """Inverse of a parse_symop operator (integer rotation, determinant +-1)."""
    (a, b, c), (d, e, f), (g, h, i) = op[0]
    det = a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g)
    adj = ((e*i - f*h, c*h - b*i, b*f - c*e),
           (f*g - d*i, a*i - c*g, c*d - a*f),
           (d*h - e*g, b*g - a*h, a*e - b*d))
    rot = tuple(tuple(x // det for x in row) for row in adj)
    trans = tuple(-sum(rot[r][k] * op[1][k] for k in range(3)) for r in range(3))
    return rot, trans

def load_geometry(fullgeo_path):
    """Bonded neighbours of each atom, and every scored contact, from fullgeo.

    Contacts are keyed (atom1, atom2, operator applied to atom2) and hold
    (energy, delta, obs, ideal, sym text, fullgeo line).
    """
    neighbours, contacts = {}, {}
    with open(fullgeo_path) as f:
        for line in f:
            typ = line.split(None, 1)[0] if line.strip() else ""
            if typ not in ("BOND", "NONBOND") or "|" not in line:
                continue
            head, pipe = line.rstrip().split("|", 1)
            sym = ""
            m = re.search(r"\s+symop=(\S+)", pipe)
            if m:
                sym = m.group(1)
                pipe = pipe[:m.start()]
            atoms = parse_atom_specs(pipe)
            if len(atoms) < 2:
                continue
            x, y = atoms[0], atoms[1]
            if typ == "BOND":
                if not sym:
                    neighbours.setdefault(x, set()).add(y)
                    neighbours.setdefault(y, set()).add(x)
                continue
            try:
                energy, delta, obs, ideal = (float(w) for w in head.split()[1:5])
            except ValueError:
                continue
            contacts[(x, y, parse_symop(sym))] = (energy, delta, obs, ideal, sym, line.rstrip())
    return neighbours, contacts

def find_contact(contacts, x, y, op):
    """The scored contact between x and y (op applied to y) as
    (atom1, atom2, entry) in fullgeo's order, or None."""
    hit = contacts.get((x, y, op))
    if hit:
        return x, y, hit
    hit = contacts.get((y, x, inverse_symop(op)))
    if hit:
        return y, x, hit
    return None

def parent_atoms(neighbours):
    """Parent heavy atom of each hydrogen (the one in the hydrogen's own
    altloc when there is a choice)."""
    parent = {}
    for h, bonded in neighbours.items():
        heavy = sorted(a for a in bonded if is_heavy(a[2]))
        if not is_heavy(h[2]) and heavy:
            same = [a for a in heavy if a[3] == h[3]]
            parent[h] = (same or heavy)[0]
    return parent

def parse_probe_atom(s):
    """(C, R, A, F) from a probe atom id such as " A   3 BVAL HG21"."""
    s = s.ljust(16)
    return (blank(s[1]), s[2:6].strip(), s[12:16].strip(), blank(s[7]))

def crowbar_proposals(neighbours, contacts, clashes_path, threshold):
    """Crowbars for the probe clashes and for the scored contacts, each list
    worst first and tagged, so accumulate() picks from each separately."""
    parent = parent_atoms(neighbours)

    def crowbar(x, y, op, overlap, per_h):
        found = find_contact(contacts, parent.get(x, x), parent.get(y, y), op)
        if not found:
            return None
        (c1,r1,a1,f1), (c2,r2,a2,f2), hit = found
        dmin = hit[3] + overlap + per_h * ((x in parent) + (y in parent))
        attrs = {"sym": hit[4]} if hit[4] else {}
        return ["NONBOND", c1,r1,a1,f1, c2,r2,a2,f2, f"{dmin:.4f}", f"{CROWBAR_SIGMA:.4f}"], attrs

    lists = {"CLASH": [], "NONBOND": []}
    if clashes_path and os.path.exists(clashes_path):
        with open(clashes_path) as f:
            for line in f:
                w = line.split("|")
                if not line.startswith("CLASH") or len(w) < 3:
                    continue
                try:
                    energy, overlap = (float(v) for v in w[0].split()[1:3])
                except ValueError:
                    continue
                p = crowbar(parse_probe_atom(w[1]), parse_probe_atom(w[2]), IDENTITY, overlap, 0.0)
                if p:
                    lists["CLASH"].append((energy, p))
    for (x, y, op), (energy, delta, obs, ideal, sym, line) in contacts.items():
        if energy > threshold:
            p = crowbar(x, y, op, delta, 0.1)
            if p:
                lists["NONBOND"].append((energy, p))

    proposals = []
    for via, found in lists.items():
        found.sort(key=lambda e: -e[0])
        proposals += [(fields, dict(attrs, _via=via)) for energy, (fields, attrs) in found]
    return proposals

def watch_crowbars(entries, neighbours, contacts, watch_path, threshold):
    """Write, under each crowbar, the scored contacts phenix no longer
    restrains because of it: each crowbar atom against the other's bonded
    neighbours (1-3, switched off) and the next shell (1-4, scaled down).
    Contacts a crowbar covers (between crowbar atoms or their hydrogens) and
    contacts already 1-4 through covalent bonds are left out.  Returns how
    many were listed, and those scored above threshold, worst first."""
    def shells(a):
        n1 = neighbours.get(a, set())
        n2 = set().union(*(neighbours.get(b, set()) for b in n1)) - n1 - {a}
        return n1, n2

    def covalent_1_4(x, y):
        n1, n2 = shells(x)
        return y in n1 | n2 | set().union(*(neighbours.get(b, set()) for b in n2))

    parent = parent_atoms(neighbours)
    covered = set()
    for fields, attrs in entries:
        if fields[0] == "NONBOND":
            a, b = tuple(fields[1:5]), tuple(fields[5:9])
            op = parse_symop(attrs.get("sym", ""))
            covered |= {(a, b, op), (b, a, inverse_symop(op))}

    out, listed, close = [], 0, []
    for fields, attrs in entries:
        if fields[0] != "NONBOND":
            continue
        a, b = tuple(fields[1:5]), tuple(fields[5:9])
        op = parse_symop(attrs.get("sym", ""))
        a1, a2 = shells(a)
        b1, b2 = shells(b)
        pairs = ([("1-3", a, y) for y in b1] + [("1-3", x, b) for x in a1] +
                 [("1-4", a, y) for y in b2] + [("1-4", x, b) for x in a2] +
                 [("1-4", x, y) for x in a1 for y in b1])
        hits = []
        for kind, x, y in pairs:
            if (parent.get(x, x), parent.get(y, y), op) in covered:
                continue
            if kind == "1-4" and op == IDENTITY and covalent_1_4(x, y):
                continue
            found = find_contact(contacts, x, y, op)
            if found:
                hits.append((found[2][0], kind, found[2][5]))
        now = find_contact(contacts, a, b, op)
        out.append("CROWBAR " + " ".join(fields[1:] + [f"{k}={v}" for k, v in attrs.items()])
                   + (f"  now {now[2][2]:.3f} (contact distance {now[2][3]:.3f})" if now else ""))
        for energy, kind, line in sorted(hits, reverse=True):
            out.append(f"  {kind}  {line}")
            if energy > threshold:
                close.append((energy, kind, line))
        listed += len(hits)
    with open(watch_path, "w") as f:
        f.write("\n".join(out) + "\n")
    return listed, sorted(close, reverse=True)

# ---------------------------------------------------------------------------
# Step 2: Accumulate into fudge_table.txt
# ---------------------------------------------------------------------------

def load_table(table_path):
    """Return list of (fields, attrs) from existing table."""
    entries = []
    if not os.path.exists(table_path):
        return entries
    with open(table_path) as f:
        for line in f:
            line = line.rstrip()
            if not line or line.startswith("#"):
                continue
            words  = line.split()
            fields = [w for w in words if "=" not in w]
            attrs  = dict(w.split("=", 1) for w in words if "=" in w)
            if len(fields) >= 4:
                entries.append((fields, attrs))
    return entries

# Tightening floors, the same as reweight_opts_runme.com except crowbars (NONBOND),
# which can get as tight as a torsion before they are lengthened
FLOORS = {"NONBOND": 0.01, "BOND": 0.001, "ANGLE": 0.01, "TORSION": 0.01, "PLANE": 0.001}
# an added rotamer/Rama restraint (phi, psi: phenix has none) this loose does nothing: dropped
RR_DROP = 30.0
# a rotamer/Rama restraint is never tightened past this: a residue the data hold short of its target is re-picked
# every cycle, and at the TORSION floor (0.01 deg) its chis bent bonds instead (Mac1 rr3, 23 Nov)
RR_FLOOR = 2.0

def load_ideals(fullgeo_path):
    """The scorer's ideal for every bond and angle in fullgeo, keyed like
    entry_key in either atom order (symmetry contacts left out)."""
    ideals = {}
    with open(fullgeo_path) as f:
        for line in f:
            if "|" not in line:
                continue
            head, pipe = line.rstrip().split("|", 1)
            w = head.split()
            if len(w) < 5 or w[0] not in ("BOND", "ANGLE") or "symop=" in pipe:
                continue
            try:
                ideal = float(w[4])
            except ValueError:
                continue
            n = 2 if w[0] == "BOND" else 3
            atoms = parse_atom_specs(pipe)[:n]
            if len(atoms) < n:
                continue
            for order in (atoms, atoms[::-1]):
                ideals[" ".join([w[0]] + [x for a in order for x in a])] = ideal
    return ideals

def load_geo_ideals(geo_path):
    """Ideal and sigma of every bond and angle phenix restrains in refinement,
    from a phenix .geo file, keyed like entry_key in either atom order
    (symmetry bonds left out)."""
    out = {}
    if not geo_path or not os.path.exists(geo_path):
        return out
    with open(geo_path) as f:
        lines = iter(f)
        for line in lines:
            if line.startswith("bond pdb="):
                t, n = "BOND", 2
            elif line.startswith("angle pdb="):
                t, n = "ANGLE", 3
            else:
                continue
            ids = [line] + [next(lines, "") for i in range(n - 1)]
            atoms = []
            for s in ids:
                w = s.split('"')
                if len(w) < 2 or len(w[1]) < 15:
                    break
                pid = w[1]
                atoms.append((blank(pid[9]), pid[10:15].strip(), pid[0:4].strip(), blank(pid[4])))
            header = next(lines, "")
            values = next(lines, "").split()
            if len(atoms) < n or "sym" in header or len(values) < 4:
                continue
            try:
                ideal, sigma = float(values[0]), float(values[3])
            except ValueError:
                continue
            for order in (atoms, atoms[::-1]):
                out[" ".join([t] + [x for a in order for x in a])] = (ideal, sigma)
    return out

def scorer_targets(fullgeo_path, refine_ideals, table_keys):
    """BOND and ANGLE edits that give phenix the scorer's ideal and sigma
    wherever they differ from its own (CDL on in scoring and off in refinement:
    the backbone), except those the table already edits.  Rebuilt every cycle,
    not kept in the table."""
    targets = []
    with open(fullgeo_path) as f:
        for line in f:
            if "|" not in line:
                continue
            head, pipe = line.rstrip().split("|", 1)
            w = head.split()
            if len(w) < 6 or w[0] not in ("BOND", "ANGLE") or "symop=" in pipe:
                continue
            n = 2 if w[0] == "BOND" else 3
            atoms = parse_atom_specs(pipe)[:n]
            if len(atoms) < n or not all(is_heavy(a[2]) for a in atoms):
                continue
            key = " ".join([w[0]] + [x for a in atoms for x in a])
            if key in table_keys or key not in refine_ideals:
                continue
            try:
                ideal, sigma = float(w[4]), float(w[5])
            except ValueError:
                continue
            r_ideal, r_sigma = refine_ideals[key]
            tol = 0.0005 if w[0] == "BOND" else 0.05
            if abs(ideal - r_ideal) > tol or abs(sigma - r_sigma) > 0.01 * r_sigma:
                targets.append(([w[0]] + [x for a in atoms for x in a] + [f"{ideal:.4f}", f"{sigma:.6f}"], {}))
    return targets

def natural_sigmas(fullgeo_path, geo_ideals, dihedrals):
    """The sigma each restraint a table entry *changes* has in refinement
    without the entry, keyed like entry_key in either atom order: for bonds
    and angles the scorer's (fullgeo; scorer_targets passes it on), else
    phenix's own (default.geo); for dihedrals phenix's own (default.geo, so
    omega_esd for omegas).  Restraints the table adds (crowbars, planes,
    CB-deviation and plane dihedrals phenix lacks) have none."""
    natural = {k: s for k, (i, s) in geo_ideals.items()}
    with open(fullgeo_path) as f:
        for line in f:
            if "|" not in line:
                continue
            head, pipe = line.rstrip().split("|", 1)
            w = head.split()
            if len(w) < 6 or w[0] not in ("BOND", "ANGLE") or "symop=" in pipe:
                continue
            try:
                sigma = float(w[5])
            except ValueError:
                continue
            n = 2 if w[0] == "BOND" else 3
            atoms = parse_atom_specs(pipe)[:n]
            if len(atoms) < n:
                continue
            for order in (atoms, atoms[::-1]):
                natural[" ".join([w[0]] + [x for a in order for x in a])] = sigma
    for quad, sigma in dihedrals.items():
        if sigma:
            for order in (quad, quad[::-1]):
                natural[" ".join(["TORSION"] + [x for a in order for x in a])] = sigma
    return natural

def refresh_ideals(entries, ideals):
    """Give each BOND and ANGLE entry the scorer's current ideal.  Returns how
    many changed."""
    nchanged = 0
    for fields, attrs in entries:
        if fields[0] not in ("BOND", "ANGLE") or attrs.get("sym"):
            continue
        vi = 9 if fields[0] == "BOND" else 13
        ideal = ideals.get(" ".join(fields[:vi]))
        if ideal is not None and abs(float(fields[vi]) - ideal) >= 0.00005:
            fields[vi] = f"{ideal:.4f}"
            nchanged += 1
    return nchanged

def tighten(fields, sig, factor=1.5, floor=None):
    """sigma/factor, not below the floor for its type (or floor), and never looser."""
    return max(sig / factor, min(sig, floor if floor is not None else FLOORS.get(fields[0], 0.001)))

def accumulate(proposals, table_entries, maxadd, limits={}, factor=1.5, natural={}):
    """Tighten or add the worst proposals of each category: limits[category]
    of them, default maxadd.  The categories are the types, except that the
    crowbar lists are CLASH and NONBOND and planes are PLANE.  Tightening
    divides sigma by factor.  Relax the rest 1%.  A crowbar tightened past
    its floor is lengthened instead.  An entry that changes one of phenix's
    restraints (natural[key] = that restraint's own sigma) is never looser
    than it: relaxed back to it, it is dropped, since past it the edit would
    loosen the restraint; tightened, it starts from it.

    Rotamer and Rama proposals (_item set) are counted by residue: a picked
    residue gets all its dihedrals, and their entries take the proposal's
    target and are marked rr=ROTA/RAMA, count the residue's picks (picks=N,
    for ground_factory's graduation step), and are not tightened past
    RR_FLOOR.  An added one (no natural sigma) is dropped once relaxed to
    RR_DROP.  Another category's proposal for an rr entry is passed over: the
    scorer's torsion term can rate a rotamer target an outlier (Mac1 Asp22 A
    chi2 -76 vs -30 +- 20), and the torsion category then tightened the entry
    every cycle while it kept the rotamer target, down to the 0.01 deg floor.

    Returns the new entries and how many were tightened, lengthened, added,
    relaxed back to natural (dropped), and passed over as rr entries.
    """
    chosen = {}
    count  = {}
    items  = {}
    rr_keys = set(entry_key(f, a) for f, a in table_entries if a.get("rr"))
    nconflict = 0
    for p in proposals:
        t = p[1].get("_via", p[0][0])     # crowbars: clash or contact list; planes
        limit = limits.get(t, maxadd)
        k = entry_key(*p)
        if k in chosen:
            continue
        if p[1].get("_item") is None and k in rr_keys:
            nconflict += 1
            continue
        item = p[1].get("_item")
        if item is not None:
            picked = items.setdefault(t, set())
            if item not in picked:
                if len(picked) >= limit:
                    continue
                picked.add(item)
            chosen[k] = p
        elif count.get(t, 0) < limit:
            chosen[k] = p
            count[t] = count.get(t, 0) + 1

    new_entries = []
    in_table = set()
    nlengthened = 0
    nnatural = 0
    for fields, attrs in table_entries:
        fields = list(fields)
        k   = entry_key(fields, attrs)
        t   = fields[0]
        si  = sigma_index(fields)
        sig = float(fields[si])
        nat = natural.get(k)
        in_table.add(k)
        if k in chosen:
            cattrs = chosen[k][1]
            if cattrs.get("_item") is not None:
                # rotamer/Rama: the residue's current nearest Favored target.  A new target (an entry of another
                # category taken over, or a jump of > 30 degrees) starts again from the restraint's own sigma (or
                # the proposal's): the old one's sigma was earned toward another angle (Mac1 Lys29 B's chi3 entry
                # pulled to the periodic minimum at sigma 1.2 became a rotamer target at 0.8)
                old, new = float(fields[17]), float(chosen[k][0][17])
                picks = int(attrs.get("picks", 0)) + 1
                if attrs.get("rr") != cattrs["_via"] or abs((new - old + 180) % 360 - 180) > 30:
                    sig = nat if nat is not None else float(chosen[k][0][si]) * factor
                    picks = 1
                    attrs = {a: v for a, v in attrs.items() if a != "trial"}
                fields[17] = chosen[k][0][17]
                attrs = dict(attrs, rr=cattrs["_via"], picks=picks)
            if t == "NONBOND" and sig / factor < FLOORS[t]:
                fields[9] = f"{float(fields[9]) + CROWBAR_STEP:.4f}"
                nlengthened += 1
            if nat is not None:
                sig = min(sig, nat)
            sig = tighten(fields, sig, factor, RR_FLOOR if attrs.get("rr") else None)
        else:
            # Relax; drop loose nonbond/bond/plane, and edits relaxed back to phenix's own sigma
            sig *= 1.01
            if t in ("NONBOND","BOND","PLANE") and sig >= 5.0:
                continue
            if nat is not None and sig >= nat:
                nnatural += 1
                continue
            if attrs.get("rr") and nat is None and sig >= RR_DROP:
                continue
        fields[si] = f"{sig:.6f}"
        new_entries.append((fields, attrs))
    ntightened = len(in_table & chosen.keys())

    # Add new proposals not yet in table.  Crowbars and planes add a restraint;
    # the others change an existing one, so start them one step tighter than
    # natural or the change does nothing.
    nadded = 0
    for k, (fields, attrs) in chosen.items():
        if k not in in_table:
            fields = list(fields)
            adds = attrs.get("_via") in ("CLASH", "NONBOND", "PLANE", "CBDEV")
            rr = attrs.get("_via") if attrs.get("_item") is not None else None
            attrs = {a: v for a, v in attrs.items() if not a.startswith("_")}
            si = sigma_index(fields)
            if rr:
                # a chi changes phenix's restraint (start one step tighter than its sigma); phi/psi are added
                attrs["rr"] = rr
                attrs["picks"] = 1
                nat = natural.get(k)
                if nat is not None:
                    fields[si] = f"{tighten(fields, nat, factor, RR_FLOOR):.6f}"
            elif not adds:
                fields[si] = f"{tighten(fields, float(fields[si]), factor):.6f}"
            new_entries.append((fields, attrs))
            nadded += 1

    return new_entries, ntightened, nlengthened, nadded, nnatural, nconflict

def write_table(entries, table_path):
    if os.path.exists(table_path):
        shutil.copy(table_path, table_path + ".bak")
    with open(table_path, "w") as f:
        for fields, attrs in entries:
            words = list(fields) + [f"{k}={v}" for k, v in attrs.items()]
            f.write(" ".join(words) + "\n")

# ---------------------------------------------------------------------------
# Step 3: Convert table to phenix_fudge.eff
# ---------------------------------------------------------------------------

def asel(c, r, a, f):
    """Build phenix atom_selection string, omitting chain/altid when blank."""
    s = f"name {a} and resseq {r}"
    if c != "_":
        s += f" and chain {c}"
    if f != "_":
        s += f" and altid {f}"
    return s

def write_phenix(entries, outfile, dihedrals=frozenset()):
    lines = ["refinement {", "  geometry_restraints.edits {"]

    for fields, attrs in entries:
        t = fields[0]

        if t == "NONBOND":
            c1,r1,a1,f1 = fields[1],fields[2],fields[3],fields[4]
            c2,r2,a2,f2 = fields[5],fields[6],fields[7],fields[8]
            dmin  = float(fields[9])
            sigma = max(float(fields[10]), 0.001)
            lines += [
                "    bond {",
                "      action = *add",
                f'      atom_selection_1 = "{asel(c1,r1,a1,f1)}"',
                f'      atom_selection_2 = "{asel(c2,r2,a2,f2)}"',
            ]
            if attrs.get("sym"):
                lines += [f"      symmetry_operation = {attrs['sym']}"]
            lines += [
                f"      distance_ideal = {dmin+1:.4f}",
                f"      sigma = {sigma:.6f}",
                "      slack = 1",
                "    }",
            ]

        elif t == "BOND":
            c1,r1,a1,f1 = fields[1],fields[2],fields[3],fields[4]
            c2,r2,a2,f2 = fields[5],fields[6],fields[7],fields[8]
            value = float(fields[9]); sigma = max(float(fields[10]), 0.001)
            lines += [
                "    bond {",
                "      action = *change",
                f'      atom_selection_1 = "{asel(c1,r1,a1,f1)}"',
                f'      atom_selection_2 = "{asel(c2,r2,a2,f2)}"',
                f"      distance_ideal = {value:.4f}",
                f"      sigma = {sigma:.6f}",
                "    }",
            ]

        elif t == "ANGLE":
            c1,r1,a1,f1 = fields[1],fields[2],fields[3],fields[4]
            c2,r2,a2,f2 = fields[5],fields[6],fields[7],fields[8]
            c3,r3,a3,f3 = fields[9],fields[10],fields[11],fields[12]
            value = float(fields[13]); sigma = max(float(fields[14]), 0.001)
            lines += [
                "    angle {",
                "      action = *change",
                f'      atom_selection_1 = "{asel(c1,r1,a1,f1)}"',
                f'      atom_selection_2 = "{asel(c2,r2,a2,f2)}"',
                f'      atom_selection_3 = "{asel(c3,r3,a3,f3)}"',
                f"      angle_ideal = {value:.4f}",
                f"      sigma = {sigma:.6f}",
                "    }",
            ]

        elif t == "TORSION":
            c1,r1,a1,f1 = fields[1],fields[2],fields[3],fields[4]
            c2,r2,a2,f2 = fields[5],fields[6],fields[7],fields[8]
            c3,r3,a3,f3 = fields[9],fields[10],fields[11],fields[12]
            c4,r4,a4,f4 = fields[13],fields[14],fields[15],fields[16]
            value  = float(fields[17])
            sigma  = max(float(fields[18]), 0.001)
            # change a dihedral phenix already has (it refuses a duplicate add);
            # periodicity 0 = harmonic (phenix's default of 1 is sinusoidal)
            quad = ((c1,r1,a1,f1), (c2,r2,a2,f2), (c3,r3,a3,f3), (c4,r4,a4,f4))
            action = "change" if (quad in dihedrals or quad[::-1] in dihedrals) else "add"
            lines += [
                "    dihedral {",
                f"      action = *{action}",
                f'      atom_selection_1 = "{asel(c1,r1,a1,f1)}"',
                f'      atom_selection_2 = "{asel(c2,r2,a2,f2)}"',
                f'      atom_selection_3 = "{asel(c3,r3,a3,f3)}"',
                f'      atom_selection_4 = "{asel(c4,r4,a4,f4)}"',
                f"      angle_ideal = {value:.4f}",
                f"      sigma = {sigma:.6f}",
                f"      periodicity = {fields[19]}",
                "    }",
            ]

        elif t == "PLANE":
            sigma = max(float(fields[1]), 0.001)
            atom_fields = fields[2:]
            atom_sels = []
            for i in range(0, len(atom_fields)-3, 4):
                c,r,a,f = atom_fields[i],atom_fields[i+1],atom_fields[i+2],atom_fields[i+3]
                atom_sels.append(asel(c,r,a,f))
            sel_str = "\n        or ".join(f"({s})" for s in atom_sels)
            lines += [
                "    planarity {",
                f'      atom_selection = "{sel_str}"',
                f"      sigma = {sigma:.6f}",
                "    }",
            ]

    lines += ["  }", "}"]
    with open(outfile, "w") as f:
        f.write("\n".join(lines) + "\n")

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    args = parse_args()

    if not os.path.exists(args.fullgeo):
        print(f"ERROR: fullgeo file not found: {args.fullgeo}", file=sys.stderr)
        sys.exit(1)
    prefix = re.sub(r"_fullgeo\.txt$", "", args.fullgeo)

    neighbours, contacts = load_geometry(args.fullgeo)
    dihedrals = load_dihedrals(args.geo)
    proposals = extract_proposals(args.fullgeo, args.sigma_fudge,
                                  args.geo, args.cbetadev, args.overridefile, args.omega_esd)
    proposals += crowbar_proposals(neighbours, contacts,
                                   args.clashes or prefix + "_clashes.txt", args.sigma_fudge)
    pdb = args.pdb or prefix + ".pdb"
    if os.path.exists(pdb):
        proposals += plane_proposals(args.fullgeo, load_planes(args.geo), load_sites(pdb),
                                     neighbours, dihedrals, args.sigma_fudge)
    else:
        print(f"fudgeify: no {pdb}, so no planes", file=sys.stderr)
    # first, so a chi the torsion category also names gets the rotamer target
    proposals = rotarama_proposals(args.rotarama) + proposals
    limits = {t: n for t, n in (("CLASH", args.crowbars), ("NONBOND", args.crowbars),
                                ("BOND", args.bonds), ("ANGLE", args.angles),
                                ("TORSION", args.torsions), ("PLANE", args.planes),
                                ("OMEGA", args.omegas), ("ROTA", args.rotas), ("RAMA", args.ramas)) if n >= 0}
    # a CB deviation is a pair of pseudo-dihedrals, counted against the torsion limit
    limits["CBDEV"] = 2 * limits.get("TORSION", args.maxadd)
    table = load_table(args.table)
    # a residue the rotamer handler works on keeps no crowbar inside itself (see intra_rotamer)
    rres = rotamer_residues(table + [p for p in proposals if p[1].get("_via") == "ROTA"])
    nintra = sum(1 for f, a in table if intra_rotamer(f, a, rres))
    table = [(f, a) for f, a in table if not intra_rotamer(f, a, rres)]
    proposals = [p for p in proposals if not intra_rotamer(p[0], p[1], rres)]
    nrefreshed = refresh_ideals(table, load_ideals(args.fullgeo))
    geo_ideals = load_geo_ideals(args.geo)
    natural = natural_sigmas(args.fullgeo, geo_ideals, dihedrals)
    new_entries, ntightened, nlengthened, nadded, nnatural, nconflict = accumulate(proposals, table, args.maxadd,
                                                                                   limits, args.tighten, natural)

    write_table(new_entries, args.table)
    table_keys = set()
    for fields, attrs in new_entries:
        if fields[0] in ("BOND", "ANGLE") and not attrs.get("sym"):
            n = 9 if fields[0] == "BOND" else 13
            atoms = [fields[i:i + 4] for i in range(1, n, 4)]
            for order in (atoms, atoms[::-1]):
                table_keys.add(" ".join([fields[0]] + [x for a in order for x in a]))
    targets = scorer_targets(args.fullgeo, geo_ideals, table_keys)
    write_phenix(new_entries + targets, args.outfile, dihedrals)
    listed, close = watch_crowbars(new_entries, neighbours, contacts,
                                   args.watch or prefix + "_crowbars.txt", args.sigma_fudge)

    ncrowbars = sum(1 for fields, attrs in new_entries if fields[0] == "NONBOND")
    print(f"fudgeify: wrote {args.outfile} from {args.fullgeo} ({len(new_entries)} table entries,"
          f" {nadded} added, {ntightened} tightened (sigma/{args.tighten:g}), {nlengthened} crowbars lengthened,"
          f" {nnatural} relaxed back to phenix's sigma and dropped,"
          f" {nrefreshed} ideals updated, {len(targets)} scorer targets)")
    worst = ""
    if close:
        worst = f"; worst {' '.join(close[0][2].split('|', 1)[1].split())} (energy {close[0][0]:g})"
    print(f"fudgeify: {ncrowbars} crowbars switch off or weaken {listed} other scored contacts,"
          f" {len(close)} of them now too close{worst}")
    if args.rotarama:
        rr = [(a.get("rr"), f) for f, a in new_entries if a.get("rr")]
        print(f"fudgeify: rotamer/Rama: {sum(1 for t, f in rr if t == 'ROTA')} chi and"
              f" {sum(1 for t, f in rr if t == 'RAMA')} phi/psi entries in the table, from"
              f" {len(set(p[1]['_item'] for p in proposals if p[1].get('_item')))} residues proposed;"
              f" {nintra} crowbars inside {len(rres)} rotamer residues dropped;"
              f" {nconflict} other-category proposals for rr entries passed over")

if __name__ == "__main__":
    main()
