"""
prepass.py: the factory's region pre-pass (JH 24 Nov: a factory iteration of overlap-box pre-pass + full-body cycles,
so that fudgeify learns its restraints along that path).  Before an iteration's full-body phenix.refine, the model it
refines from is refined as overlapping regions, each in its own small P1 box against JH's masked add-back data, all in
one phenix.python session (lean_box.py), and each region's own residues are put back into the model; the full-body
run then starts from that stitched model.

  phenix.python prepass.py start=MODEL.pdb data=DATA.mtz out=prepass_NNN partition=START.pdb \
      effs="noocc.eff phenix_holdme.eff phenix_fudge.eff" [cifs="ss_link.cif"] args="<phenix.refine arguments>" \
      [regions=prepass_regions] [nreg=16] [overlap=4] [r_env=3.5] [margin=0.5] [r_mask=3] [cycles=5] [nproc=16] \
      [groups=4] [keep=0]

partition: the model the residue partition is made from (region_prep.py, k-means over every residue, waters
included), once per run (regions_i/refsel.txt), so the regions stay the same from iteration to iteration.
Boxes: region_box.py with the given overlap, shell, margin and mask, `groups` processes in parallel (each computes the
whole model's difference map once).  Refinement: lean_box.py, `cycles` macro-cycles, every box at once (nproc), with
the run's effs (filtered to each box) and args (weights, target, omega esd, cdl), no bulk solvent.  Stitch:
region_stitch_box.py into a copy of `start`.  Writes out/stitched.pdb and the logs of each step in out/; keep=0
removes the box directories afterwards (each box's lean.log kept as out/lean_i.log).  Exit 0 only if every box was
made and refined and every region stitched; the last line starts "prepass:".
"""
import sys, os, re, time, shutil, subprocess

here = os.path.dirname(os.path.abspath(__file__))
o = dict(a.split("=", 1) for a in sys.argv[1:])
start, data, out = o["start"], o["data"], o["out"]
regs = o.get("regions", "prepass_regions")
nreg, groups, nproc = int(o.get("nreg", 16)), int(o.get("groups", 4)), int(o.get("nproc", 16))
cycles = int(o.get("cycles", 5))
keep = o.get("keep", "0") == "1"
t0 = time.time()


def run(cmd, log):
    with open(log, "w") as f:
        return subprocess.call(cmd, stdout=f, stderr=subprocess.STDOUT)


def fail(msg):
    print("prepass: FAILED, %s (%.0f s)" % (msg, time.time() - t0), flush=True)
    sys.exit(1)


os.makedirs(out, exist_ok=True)

# ---- the regions, once per run
if not os.path.exists("%s_0/refsel.txt" % regs):
    rc = run(["phenix.python", os.path.join(here, "region_prep.py"), "full=" + o["partition"], "nreg=%d" % nreg,
              "waters=kmeans", "refsel_only=1", "out=" + regs], regs + ".log")
    if rc:
        fail("region_prep.py exit %d, see %s.log" % (rc, regs))
n = 0
while os.path.exists("%s_%d/refsel.txt" % (regs, n)):
    n += 1
if n == 0:
    fail("no regions in %s_*" % regs)

# ---- the boxes
t1 = time.time()
ids = list(range(n))
chunks = [ids[g::groups] for g in range(groups) if ids[g::groups]]
procs = []
for g, c in enumerate(chunks):
    cmd = ["phenix.python", os.path.join(here, "region_box.py"), "full=" + start, "data=" + data, "regions=" + regs,
           "effs=" + o.get("effs", ""), "r_env=" + o.get("r_env", "3.5"), "margin=" + o.get("margin", "0.5"),
           "r_mask=" + o.get("r_mask", "3"), "overlap=" + o.get("overlap", "4"),
           "which=" + ",".join(str(i) for i in c), "out=" + os.path.join(out, "box")]
    procs.append(subprocess.Popen(cmd, stdout=open(os.path.join(out, "box_g%d.log" % g), "w"),
                                  stderr=subprocess.STDOUT))
codes = [p.wait() for p in procs]
boxes = [os.path.join(out, "box_%d" % i) for i in ids]
missing = [b for b in boxes if not all(os.path.exists(os.path.join(b, f))
                                       for f in ("model.pdb", "box.mtz", "effs.txt", "local.eff", "transform.txt"))]
if any(codes) or missing:
    fail("region_box.py exits %s, %d boxes incomplete (%s)" % (codes, len(missing), " ".join(missing[:4])))
t_box = time.time() - t1

# ---- the refinement, every box at once
t1 = time.time()
cifs = " ".join(os.path.abspath(c) for c in o.get("cifs", "").split())
lean_args = "model.pdb box.mtz @effs local.eff %s bulk_solvent_and_scale.bulk_solvent=False %s" % (
    cifs, o.get("args", ""))
rc = run(["phenix.python", os.path.join(here, "lean_box.py"), "nproc=%d" % nproc, "cycles=%d" % cycles,
          "boxes=" + " ".join(boxes), "args=" + lean_args], os.path.join(out, "lean_box.log"))
res = {}
for line in open(os.path.join(out, "lean_box.log")):
    m = re.match(r"(\S+) exit (\d+) (\d+) s (.*)", line)
    if m:
        res[m.group(1)] = (int(m.group(2)), int(m.group(3)), m.group(4).strip())
bad = [b for b in boxes if res.get(b, (1,))[0] != 0 or not os.path.exists(os.path.join(b, "r_001.pdb"))]
t_lean = time.time() - t1
if rc or bad:
    for b in bad:
        print("%s: %s" % (b, res.get(b, ("no result line",))[-1]), flush=True)
    fail("lean_box.py exit %d, %d of %d boxes not refined" % (rc, len(bad), len(boxes)))
secs = [res[b][1] for b in boxes]

# ---- back into the whole model
t1 = time.time()
stitched = os.path.join(out, "stitched.pdb")
rc = run(["phenix.python", os.path.join(here, "region_stitch_box.py"), "full=" + start,
          "boxes=" + os.path.join(out, "box"), "out=" + stitched], os.path.join(out, "stitch.log"))
txt = open(os.path.join(out, "stitch.log")).read()
m = re.search(r"stitched (\d+) of (\d+) atoms", txt)
if rc or not m or int(m.group(1)) == 0 or "not in the whole model" in txt or not os.path.exists(stitched):
    fail("region_stitch_box.py exit %d, see %s" % (rc, os.path.join(out, "stitch.log")))
t_stitch = time.time() - t1

if not keep:
    for i, b in enumerate(boxes):
        if os.path.exists(os.path.join(b, "lean.log")):
            shutil.copy(os.path.join(b, "lean.log"), os.path.join(out, "lean_%d.log" % i))
        shutil.rmtree(b)
print("\n".join("%s %d s %s" % (b, res[b][1], res[b][2]) for b in boxes), flush=True)
print("prepass: ok, %d boxes (boxes %.0f s, refinement %.0f s (%d-%d s each), stitch %.0f s), %s of %s atoms "
      "stitched, %.0f s" % (n, t_box, t_lean, min(secs), max(secs), t_stitch, m.group(1), m.group(2),
                            time.time() - t0), flush=True)
