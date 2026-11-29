"""
lean_box.py  - refine region boxes in one phenix.python session, doing only the refinement arithmetic

usage: phenix.python lean_box.py nproc=N boxes="dir1 dir2 ..." args="phenix.refine arguments" \
         [cycles=5] [fitrh=1] [check=0]

Each box dir is one written by region_box.py (model.pdb, box.mtz with F-obs and R-free-flags, effs.txt,
local.eff); @effs in args stands for the names in its effs.txt.  phenix is imported once, here; each box
runs in a child forked from this process (nproc at a time).  Per box the child
  - parses the arguments with phenix.refine's own parser and builds the model and its restraints with
    phenix.refine's own finalize_model (pdb_interpretation, edits, holdme, d_min rules) and its H rule;
  - takes the refined atoms from local.eff (refine.sites.individual; ADP from refine.adp.individual
    .isotropic) and puts every other atom (the fixed shell and the symmetry copies) into a constant
    structure-factor term, fmodel's f_part1, computed once: only the refined atoms are sampled and
    differentiated at each step, while the geometry term still sees the whole box;
  - runs, per macro-cycle, what phenix.refine runs at this resolution with fixed weights and no
    scaling: fit of rotatable H (macro-cycle < cycles/2, as phenix), L-BFGS on the refined sites
    (x-ray target * fix_wxc + restraints * wc), L-BFGS on the refined isotropic ADPs (target * fix_wxu *
    wxu_scale + ADP restraints * wu, phenix's B-shift clamp for partial occupancies), max_number_of_
    iterations each;
  - writes r_001.pdb (the whole box, as phenix.refine would) and lean.log.
No scaling, bulk solvent or outlier rejection (the box data are on the box model's absolute scale) and no
statistics.  check=1 also compares analytic and finite-difference gradients before refining.
Prints one line per box (dir, exit, seconds, R work/free start and end) and the wall time of the batch.
"""
import sys, os, time, shlex, multiprocessing

opts = dict(a.split("=", 1) for a in sys.argv[1:])
nproc = int(opts.get("nproc", 1))
boxes = opts["boxes"].split()
args = shlex.split(opts.get("args", ""))
cycles = int(opts.get("cycles", 5))
do_fitrh = opts.get("fitrh", "1") == "1"
check = opts.get("check", "0") == "1"
t0 = time.time()

import iotbx.cli_parser, iotbx.mtz
import mmtbx.f_model, mmtbx.hydrogens
import scitbx.lbfgs
from cctbx import adptbx
from cctbx.array_family import flex
import phenix.programs.phenix_refine
import phenix.refinement.fsr.preprocess as preprocess
print("imports: %.1f s" % (time.time() - t0), flush=True)


def selection_string(s):
    if s is None:
        return None
    if isinstance(s, (list, tuple)):
        s = [x for x in s if x]
        return " or ".join("(%s)" % x for x in s) if s else None
    return s


class box_refinement(object):

    def __init__(self, argv, log):
        self.log = log
        t = time.time()
        parser = iotbx.cli_parser.CCTBXParser(
            program_class=phenix.programs.phenix_refine.Program, logger=log)
        parser.parse_args(argv)
        params = parser.working_phil.extract()
        rp = self.rp = params.refinement
        self.t_parse = time.time() - t
        # data: the box's F-obs and free flags as written by region_box.py
        arrays = iotbx.mtz.object("box.mtz").as_miller_arrays()
        fobs = [a for a in arrays if a.info().labels[0].startswith("F-obs")][0]
        fl = [a for a in arrays if a.info().labels[0].startswith("R-free")][0]
        fobs = fobs.set_observation_type_xray_amplitude()
        fobs, fl = fobs.common_sets(fl)
        self.fobs, self.flags = fobs, fl.customized_copy(data=fl.data() == 1)
        d_min = fobs.d_min()
        # model and restraints exactly as phenix.refine makes them
        t = time.time()
        model = self.model = parser.data_manager.get_model()
        preprocess.finalize_model(model, d_min, params=rp, params_global=params, log=log)
        preprocess.hydrogens(rp, model, d_min, log)
        preprocess.set_refinement_flags(model=model, params=rp, log=log)
        print("hydrogens.refine=%s nonbonded_weight=%s c_beta=%s" % (
            rp.hydrogens.refine, rp.pdb_interpretation.nonbonded_weight,
            rp.pdb_interpretation.c_beta_restraints), file=log)
        self.t_model = time.time() - t
        xrs = self.xrs = model.get_xray_structure()
        sel = model.selection(selection_string(rp.refine.sites.individual))
        sel_adp = model.selection(selection_string(rp.refine.adp.individual.isotropic)) & sel
        self.isel = sel.iselection()
        self.isel_adp_full = sel_adp.iselection()
        self.adp_in_mob = sel_adp.select(self.isel).iselection()   # positions within the refined atoms
        self.sel = sel
        print("atoms %d, refined %d (ADP %d), fixed %d" % (
            sel.size(), sel.count(True), sel_adp.count(True), sel.count(False)), file=log)
        # weights (fixed), as mmtbx.refinement.weights gives them with fix_wxc/fix_wxu
        twp = rp.target_weights
        self.wx_xyz, self.w_xyz = twp.fix_wxc * 1.0, twp.wc
        self.wx_adp, self.w_adp = twp.fix_wxu * twp.wxu_scale, twp.wu
        self.max_iter = rp.main.max_number_of_iterations
        self.iso = rp.adp_restraints.iso
        self.setup_fmodel()

    def setup_fmodel(self):
        # fixed atoms -> constant f_part1; refined atoms -> the only ones fmodel samples
        xrs_fix = self.xrs.select(~self.sel)
        f_fix = mmtbx.f_model.manager(f_obs=self.fobs, r_free_flags=self.flags,
                                      xray_structure=xrs_fix).f_calc()
        self.xrs_mob = self.xrs.select(self.sel)
        self.fmodel = mmtbx.f_model.manager(f_obs=self.fobs, r_free_flags=self.flags,
                                            xray_structure=self.xrs_mob, target_name="ml", f_part1=f_fix)

    def r(self):
        return self.fmodel.r_work(), self.fmodel.r_free()

    def check_split(self):
        full = mmtbx.f_model.manager(f_obs=self.fobs, r_free_flags=self.flags, xray_structure=self.xrs,
                                     target_name="ml")
        return full.r_work(), full.r_free()

    def sync_from_model(self):
        # after something changed the model's own coordinates (the rotatable-H fit)
        self.xrs = self.model.get_xray_structure()
        self.setup_fmodel()

    def fitrh(self, macro_cycle):
        if macro_cycle >= int(cycles / 2):
            return
        full = mmtbx.f_model.manager(f_obs=self.fobs, r_free_flags=self.flags, xray_structure=self.xrs,
                                     target_name="ml")
        mmtbx.hydrogens.run_fit_rotatable(fmodel=full, ref_model=self.model,
            angular_step=self.rp.hydrogens.local_real_space_fit_angular_step, log=self.log)
        self.sync_from_model()

    def set_grad_flags(self, kind):
        # cctbx gives x-ray gradients (packed: x y z per site, one value per u_iso) only for flagged
        # parameters, as mmtbx's managers set them before minimizing; without flags they are zero
        for xrs in (self.xrs_mob, self.xrs):
            xrs.scatterers().flags_set_grads(state=False)
        if kind == "site":
            self.xrs_mob.scatterers().flags_set_grad_site(
                iselection=flex.size_t_range(self.xrs_mob.scatterers().size()))
            self.xrs.scatterers().flags_set_grad_site(iselection=self.isel)
        else:
            self.xrs_mob.scatterers().flags_set_grad_u_iso(iselection=self.adp_in_mob)
            self.xrs.scatterers().flags_set_grad_u_iso(iselection=self.isel_adp_full)

    def target_functor(self):
        # one functor per minimization with alpha/beta frozen, as mmtbx's minimizer does
        tf = self.fmodel.target_functor()
        tf.prepare_for_minimization()
        return tf

    def xyz(self):
        return lbfgs_sites(self)

    def adp(self):
        self.xrs.tidy_us()
        self.xrs_mob.set_u_iso(values=self.xrs.extract_u_iso_or_u_equiv().select(self.isel))
        return lbfgs_adp(self)


class lbfgs_sites(object):

    def __init__(self, b):
        self.b = b
        self.sites0 = b.xrs_mob.sites_cart().deep_copy()
        self.x = flex.double(self.sites0.size() * 3, 0)
        self.n = 0
        b.set_grad_flags("site")
        self.tf = b.target_functor()
        self.minimizer = scitbx.lbfgs.run(target_evaluator=self,
            termination_params=scitbx.lbfgs.termination_parameters(max_iterations=b.max_iter),
            exception_handling_params=scitbx.lbfgs.exception_handling_parameters(
                ignore_line_search_failed_step_at_lower_bound=True))
        self.compute_functional_and_gradients(gradients=False)

    def apply(self, x):
        b = self.b
        s = self.sites0 + flex.vec3_double(x)
        b.xrs_mob.set_sites_cart(s)
        full = b.xrs.sites_cart()
        full.set_selected(b.isel, s)
        b.xrs.set_sites_cart(full)

    def compute_functional_and_gradients(self, gradients=True):
        b = self.b
        self.n += 1
        self.apply(self.x)
        b.fmodel.update_xray_structure(xray_structure=b.xrs_mob, update_f_calc=True)
        tg = self.tf(compute_gradients=gradients)
        f = tg.target_work() * b.wx_xyz
        es = b.model.restraints_manager_energies_sites(compute_gradients=gradients)
        f += es.target * b.w_xyz
        if not gradients:
            return f
        gx = tg.gradients_wrt_atomic_parameters().packed()      # x y z of every refined atom (flagged)
        assert gx.size() == self.x.size(), (gx.size(), self.x.size())
        g = gx * b.wx_xyz + es.gradients.select(b.isel).as_double() * b.w_xyz
        return f, g


class lbfgs_adp(object):

    def __init__(self, b):
        self.b = b
        self.u0 = b.xrs_mob.extract_u_iso_or_u_equiv().select(b.adp_in_mob)
        occ = b.xrs_mob.scatterers().extract_occupancies().select(b.adp_in_mob)
        # phenix 2.2's clamp: |dU| <= U(5 A^2) * occupancy for partially occupied atoms, per minimization
        lim = adptbx.b_as_u(5.0)
        self.dmax = flex.double([lim * o if 0 < o < 1 else 1.e9 for o in occ])
        self.u_min, self.u_max = adptbx.b_as_u(-5.0), adptbx.b_as_u(999.99)
        self.x = flex.double(self.u0.size(), 0)
        self.n = 0
        b.set_grad_flags("u_iso")
        self.tf = b.target_functor()
        self.minimizer = scitbx.lbfgs.run(target_evaluator=self,
            termination_params=scitbx.lbfgs.termination_parameters(max_iterations=b.max_iter),
            exception_handling_params=scitbx.lbfgs.exception_handling_parameters(
                ignore_line_search_failed_step_at_lower_bound=True))
        self.compute_functional_and_gradients(gradients=False)
        b.xrs.tidy_us()
        b.xrs_mob.set_u_iso(values=b.xrs.extract_u_iso_or_u_equiv().select(b.isel))

    def apply(self, x):
        b = self.b
        d = x.deep_copy()
        for i in range(d.size()):
            if d[i] > self.dmax[i]: d[i] = self.dmax[i]
            elif d[i] < -self.dmax[i]: d[i] = -self.dmax[i]
        u = self.u0 + d
        u = flex.double([min(max(v, self.u_min), self.u_max) for v in u])
        um = b.xrs_mob.extract_u_iso_or_u_equiv()
        um.set_selected(b.adp_in_mob, u)
        b.xrs_mob.set_u_iso(values=um)
        uf = b.xrs.extract_u_iso_or_u_equiv()
        uf.set_selected(b.isel_adp_full, u)
        b.xrs.set_u_iso(values=uf)

    def compute_functional_and_gradients(self, gradients=True):
        b = self.b
        self.n += 1
        self.apply(self.x)
        b.fmodel.update_xray_structure(xray_structure=b.xrs_mob, update_f_calc=True)
        tg = self.tf(compute_gradients=gradients)
        f = tg.target_work() * b.wx_adp
        ea = b.model.energies_adp(iso_restraints=b.iso, use_hd=False, compute_gradients=gradients)
        f += ea.target * b.w_adp
        if not gradients:
            return f
        gx = tg.gradients_wrt_atomic_parameters().packed()      # u_iso of the flagged atoms
        assert gx.size() == self.x.size(), (gx.size(), self.x.size())
        ga = pick(ea.u_iso_gradients, b.isel_adp_full, b.xrs.scatterers().size())
        g = gx * b.wx_adp + ga * b.w_adp
        return f, g


def score(b, fn, log):
    # this script's functional on another model of the same box (same atom order): x-ray target (alpha/beta
    # estimated for that model), restraints, ADP restraints, R; nothing refined
    import iotbx.pdb
    atoms = iotbx.pdb.input(fn).construct_hierarchy().atoms()
    assert atoms.size() == b.xrs.scatterers().size(), (fn, atoms.size())
    b.xrs.set_sites_cart(atoms.extract_xyz())
    b.xrs.set_u_iso(values=atoms.extract_b() / adptbx.u_as_b(1))
    b.xrs_mob.set_sites_cart(b.xrs.sites_cart().select(b.isel))
    b.xrs_mob.set_u_iso(values=b.xrs.extract_u_iso_or_u_equiv().select(b.isel))
    b.set_grad_flags("site")
    b.fmodel.update_xray_structure(xray_structure=b.xrs_mob, update_f_calc=True)
    t = b.target_functor()(compute_gradients=False).target_work()
    eg = b.model.restraints_manager_energies_sites(compute_gradients=False).target
    b.set_grad_flags("u_iso")
    ea = b.model.energies_adp(iso_restraints=b.iso, use_hd=False, compute_gradients=False).target
    print("score %s: xray %.6f  geo %.6f  adp %.6f | xyz f = %.6f, adp f = %.6f | R %.4f %.4f" % (
        (fn, t, eg, ea, t * b.wx_xyz + eg * b.w_xyz, t * b.wx_adp + ea * b.w_adp) + b.r()), file=log, flush=True)


def pick(values, isel, n_all):
    # a gradient array either for all atoms (select the refined ones) or already for the flagged ones only
    if values.size() == n_all:
        return values.select(isel)
    assert values.size() == isel.size(), (values.size(), isel.size(), n_all)
    return values


def gradient_check(b, log):
    # directional derivative along the whole gradient (FFT structure factors are too rough for single
    # components at tiny steps): (f(x + h d) - f(x - h d)) / 2h against g.d = |g|, d = g/|g|
    w = (b.wx_xyz, b.w_xyz, b.wx_adp, b.w_adp)
    for cls, name, eps, part in ((lbfgs_sites, "xyz", 2.e-3, "both"), (lbfgs_sites, "xyz", 2.e-3, "xray"),
                                 (lbfgs_sites, "xyz", 2.e-3, "geo"), (lbfgs_adp, "adp", 2.e-4, "both"),
                                 (lbfgs_adp, "adp", 2.e-4, "xray"), (lbfgs_adp, "adp", 2.e-4, "adp")):
        b.wx_xyz, b.w_xyz, b.wx_adp, b.w_adp = w
        if part == "xray":
            b.w_xyz = b.w_adp = 0.
        elif part in ("geo", "adp"):
            b.wx_xyz = b.wx_adp = 0.
        name = "%s/%s" % (name, part)
        ev = cls.__new__(cls)
        ev.b = b
        if name.startswith("xyz"):
            ev.sites0 = b.xrs_mob.sites_cart().deep_copy(); ev.x = flex.double(ev.sites0.size() * 3, 0)
        else:
            ev.u0 = b.xrs_mob.extract_u_iso_or_u_equiv().select(b.adp_in_mob)
            ev.dmax = flex.double(ev.u0.size(), 1.e9); ev.u_min, ev.u_max = -1.e9, 1.e9
            ev.x = flex.double(ev.u0.size(), 0)
        ev.n = 0
        b.set_grad_flags("site" if name.startswith("xyz") else "u_iso")
        ev.tf = b.target_functor()
        f0, g = ev.compute_functional_and_gradients()
        gn = g.norm()
        for h in (eps, eps / 4):
            ev.x = g * (h / gn); fp = ev.compute_functional_and_gradients(gradients=False)
            ev.x = g * (-h / gn); fm = ev.compute_functional_and_gradients(gradients=False)
            print("gradient check %s, step %.1e: |g| %.6g, finite (f+ - f-)/2h %.6g, ratio %.4f" % (
                name, h, gn, (fp - fm) / (2 * h), (fp - fm) / (2 * h) / gn), file=log)
        ev.x = g * 0
        ev.compute_functional_and_gradients(gradients=False)
    b.wx_xyz, b.w_xyz, b.wx_adp, b.w_adp = w


def one(d):
    t = time.time()
    os.chdir(d)
    log = open("lean.log", "w")
    effs = open("effs.txt").read().split() if os.path.exists("effs.txt") else []
    argv = []
    for a in args:
        argv.extend(effs if a == "@effs" else [a])
    try:
        b = box_refinement(argv, log)
        r0 = b.r()
        print("R start (split) %.4f %.4f, (all atoms) %.4f %.4f; parse %.1f s, model %.1f s" % (
            r0 + b.check_split() + (b.t_parse, b.t_model)), file=log, flush=True)
        if check:
            gradient_check(b, log)
        if opts.get("score"):
            for fn in opts["score"].split():
                score(b, fn, log)
            log.close()
            return d, 0, time.time() - t, "scored"
        for mc in range(1, cycles + 1):
            t1 = time.time()
            if do_fitrh:
                b.fitrh(mc)
            t2 = time.time()
            m1 = b.xyz()
            r_xyz = b.r()
            t3 = time.time()
            m2 = b.adp()
            t4 = time.time()
            print("cycle %d: fitrh %.1f s, xyz %d evals %.1f s (R %.4f %.4f), adp %d evals %.1f s, R %.4f %.4f" % (
                (mc, t2 - t1, m1.n, t3 - t2) + r_xyz + (m2.n, t4 - t3) + b.r()), file=log, flush=True)
        b.model.set_xray_structure(b.xrs)
        open("r_001.pdb", "w").write(b.model.model_as_pdb())
        r1 = b.r()
        print("R end %.4f %.4f; %.1f s" % (r1 + (time.time() - t,)), file=log)
        log.close()
        return d, 0, time.time() - t, "R %.4f/%.4f -> %.4f/%.4f" % (r0 + r1)
    except Exception as e:
        import traceback
        traceback.print_exc(file=log)
        log.close()
        return d, 1, time.time() - t, "%s: %s" % (type(e).__name__, str(e)[:150])


if __name__ == "__main__":
    ctx = multiprocessing.get_context("fork")
    t1 = time.time()
    with ctx.Pool(processes=nproc, maxtasksperchild=1) as pool:
        for d, code, sec, msg in pool.imap_unordered(one, boxes):
            print("%s exit %s %.0f s %s" % (d, code, sec, msg), flush=True)
    print("batch: %.0f s wall (imports %.1f s before it)" % (time.time() - t1, t1 - t0), flush=True)
