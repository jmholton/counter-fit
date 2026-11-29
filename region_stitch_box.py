"""
region_stitch_box.py: puts each boxed region's refined residues (coordinates back in the original frame, and B) into
the whole model, and compares each region with the same region refined in the full cell.
  phenix.python region_stitch_box.py full=MODEL.pdb boxes=box8 cells=reg8 out=stitched_box8.pdb
"""
import sys, os
import numpy as np
import iotbx.pdb

args = dict(a.split("=", 1) for a in sys.argv[1:])
pin = iotbx.pdb.input(args["full"])
uc = pin.crystal_symmetry().unit_cell()
h = pin.construct_hierarchy()
by_id = {a.id_str(): a for a in h.atoms()}
i, n = 0, 0
while os.path.exists("%s_%d/transform.txt" % (args["boxes"], i)):
    d = "%s_%d" % (args["boxes"], i)
    t = [int(x) for x in open(d + "/transform.txt").read().split()]
    g0, N, nb = np.array(t[0:3]), np.array(t[3:6]), np.array(t[6:9])
    pb = iotbx.pdb.input(d + "/r_001.pdb")
    ub = pb.crystal_symmetry().unit_cell()
    hb = pb.construct_hierarchy()
    sel = hb.atom_selection_cache().selection(open(d + "/refsel.txt").read().strip())
    def akey(a):
        ag = a.parent(); rg = ag.parent()
        return (rg.parent().id, rg.resseq.strip(), ag.altloc, a.name.strip())
    cell = {}
    cd = "%s_%d/r_001.pdb" % (args.get("cells", ""), i)
    if os.path.exists(cd):
        hc = iotbx.pdb.input(cd).construct_hierarchy()      # kept alive: a temporary's atoms lose their parents
        cell = {akey(a): np.array(a.xyz) for a in hc.atoms()}
    by_key = {akey(a): a for a in h.atoms()}
    dev, nd = [], 0
    for a in hb.select(sel).atoms():
        fb = np.array(ub.fractionalize(a.xyz))
        xyz = uc.orthogonalize(tuple(fb * nb / N + g0 / N))
        b = by_key.get(akey(a))
        if b is None:
            print("not in the whole model: " + a.id_str()); continue
        b.xyz = xyz; b.b = a.b; nd += 1
        if akey(a) in cell and a.element.strip() not in ("H", "D"):
            dev.append(np.linalg.norm(np.array(xyz) - cell[akey(a)]))
    dev = np.array(dev)
    print("%s: %d atoms back; heavy atoms vs the same region refined in the full cell: rms %.3f, max %.3f A" % (
        d, nd, np.sqrt((dev ** 2).mean()) if len(dev) else -1, dev.max() if len(dev) else -1))
    n += nd; i += 1
print("stitched %d of %d atoms" % (n, h.atoms().size()))
h.write_pdb_file(file_name=args["out"], crystal_symmetry=pin.crystal_symmetry())
