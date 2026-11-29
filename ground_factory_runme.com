#! /bin/tcsh -f
#
#   ground_factory_runme.com  - James Holton  6-27-26
#
#   Iteratively optimize a crystal structure model to have near-perfect
#   geometry while maintaining reasonable fit to X-ray data.
#
#   Strategy: phenix.refine with heavily downweighted X-ray term (wxc=0.1)
#   so geometry restraints dominate.  Each cycle: validate with molprobify,
#   update harmonic holdback restraints on good atoms, add/tighten one geometry
#   correction restraint per outlier type.  Run until energy converges.
#
#   Usage:
#     ground_factory_runme.com model.pdb data.mtz [options]
#
#   Options:
#     maxcycles=N        max iterations (default 300)
#     maxadd=N           new restraints per type per cycle (default 1)
#     wxc=0.1            X-ray coordinate weight scale
#     wxu=0.05           X-ray ADP weight scale
#     overrides=file     TORSION OVERRIDE file for genuine outliers
#     prefix=start       phenix output prefix
#     srun=1             submit phenix jobs via "srun -p debug" (default 1)
#     propagate=0        if 1, each iteration starts from previous output (default 0)
#     snap_interval=0    if >0, run a snap iteration every N cycles (default 0=off)
#     snap_wxc=1.0       wxc_scale used during snap iterations (default 1.0)
#     fudgeify=0         if 1, fudgeify.py writes phenix_fudge.eff instead of reweight_opts
#     crowbars=N         with fudgeify, clashes and contacts crowbarred per cycle,
#                        each (default maxadd)
#     bonds=N angles=N torsions=N planes=N
#                        with fudgeify, outliers of that kind restrained per
#                        cycle (default maxadd; torsions include CB deviations)
#     cdl=True           phenix conformation-dependent library in molprobify
#                        scoring (the Challenge scorer uses CDL)
#     cdl_interp=1       CDL ideals interpolated between phi/psi bins (phenix's
#                        "slow mode", via cdl_interp.py); 0 = binned, as the
#                        Challenge scorer
#     refine_cdl=False   CDL in phenix.refine.  CDL rewrites backbone bond
#                        restraints every macro-cycle, undoing edits to them, so
#                        it stays off: fudgeify instead gives refinement the
#                        scorer's bond and angle targets every cycle
#     fixweights=1       phenix's X-ray weights wxc and wxu fixed at their
#                        averages in iteration 001 (then scaled by wxc and wxu),
#                        with the ml target in every macro-cycle; 0 = phenix
#                        recomputes them every macro-cycle
#     fix_wxc=X          with fixweights, use X as phenix's fix_wxc instead of
#                        iteration 001's wxc times wxc (snaps: X*snap_wxc/wxc)
#     omegas=N           with fudgeify, omegas restrained per cycle (default maxadd)
#     omega_esd=X        phenix's sigma for every omega, in degrees (phenix: 5;
#                        molprobify scores omegas at 4.01)
#     macrocycles=5      refinement macro-cycles (refmac: cycles) per iteration
#     engine=phenix      program refining each iteration: phenix, or refmac, which
#                        reads the REFMAC restraints in refmac_opts.txt (no fudgeify)
#     labin=...          with engine=refmac, the LABIN assignments
#                        (default FP=FP SIGFP=SIGFP FREE=FreeR_flag)
#     refmac_weight=X    with engine=refmac, the matrix weight (default: refmac's
#                        automatic weight in its first iteration, times wxc)
#     lean=0             if 1, phenix skips the maps, mtz, cif and def files of each
#                        iteration (nothing reads them; ~13 s less per iteration)
#     backoff=0          if 1, the step follows progress: after an iteration that
#                        does not beat the best wE so far, the restraints added or
#                        tightened per cycle (maxadd, crowbars, bonds, ...) are
#                        halved again and fudgeify's tightening (sigma/1.5) shrinks
#                        to sigma/(1+0.5/2^n) for n halvings; after one that does,
#                        one halving is taken back.  With propagate=1 the next
#                        iteration starts from the best model so far.  The final
#                        REFMAC step starts from the best model.  Log: backoff.txt
#     backoff_max=4      most halvings (maxadd 3 -> 1, crowbars 30 -> 2, sigma/1.03)
#     scorer=molprobify  program that scores each model: molprobify (molprobify_runme.com
#                        with writefudge=1), or wE_v2 (wE_v2.py in-process under
#                        phenix.python: the same wE and fullgeo, clashes and cbetadev
#                        files, faster).  wE_v2 writes no refmac fudge files, so
#                        fudgelists_runme.com rebuilds the outlier lists redo_harmonics
#                        needs, and reweight_opts is skipped (with fudgeify=1 and
#                        engine=phenix, which wE_v2 requires, nothing reads its output)
#     clashsplit=1       with scorer=wE_v2, the clash term (reduce + probe) is run once
#                        per altloc letter (its atoms plus the blank ones) and joined:
#                        reduce's H placement with 3+ alternates at once falls back and
#                        makes clashes that fudgeify then crowbars.  0: all at once, as
#                        the Challenge scorer
#     rotarama=0        if 1 (with fudgeify), rotamer and Ramachandran items below
#                        rr_cut % are restrained toward the nearest conformation
#                        scored >= rr_fav % (rotarama_targets.py, then fudgeify's ROTA
#                        and RAMA categories); residues named in the override file
#                        are left alone
#     rotas=N ramas=N    with rotarama, residues restrained per cycle (default maxadd)
#     rr_cut=2 rr_fav=5  with rotarama, the score (%) below which an item is chosen,
#                        and the score of the conformation it is pulled to
#     graduate=0         if 1 (with rotarama), after scoring each iteration a residue
#                        picked grad_picks times or more and proposed again is tried
#                        (grad_step.py): a sphere around it is refined locally against
#                        masked add-back data with its rotamer/Rama restraints removed
#                        and at sigma grad_force; if the forced run raises mFo-DFc at
#                        its atoms by >= grad_abs local rms and >= median + grad_k MAD
#                        of the other residues, the data refuse it: TORSION OVERRIDE
#                        lines at the free run's angles go to overrides.txt and its
#                        rr entries leave the table.  Log: graduations.txt, grad_NNN.log
#     grad_picks=3 grad_max=1 grad_retry=30 grad_force=0.2 grad_k=10 grad_abs=5
#                        with graduate: picks before a trial, trials per iteration,
#                        iterations before an accepted residue is tried again, and
#                        the trial's forcing sigma (deg) and thresholds
#     prepass=0          if 1 (engine=phenix, fixweights=1), before each iteration's
#                        full-body refinement the model it refines from is refined as
#                        pp_nreg overlapping regions, each in its own P1 box against
#                        masked add-back data (prepass.py: region_box.py, lean_box.py,
#                        region_stitch_box.py), with this iteration's restraints and
#                        weights; the full-body refinement then starts from the stitched
#                        model, so fudgeify learns along that path.  A failed pre-pass
#                        is logged and the iteration refines from its own start.
#                        Logs: prepass_NNN.log, prepass_NNN/ (stitched.pdb, step logs)
#     pp_nreg=16 pp_overlap=4 pp_cycles=5 pp_nproc=16
#                        with prepass: regions (partitioned once, from the start model),
#                        overlap (A; residues that refine with a region but are not kept),
#                        box macro-cycles, boxes refined at once
#
#   Outputs:
#     start_NNN.pdb    phenix-refined model each iteration
#     fmodelme.pdb     final model after REFMAC B-factor convergence
#     fmodel.mtz       ideal structure factors (phenix.fmodel)
#     nonoise.mtz      clean Fcalc + free-R flags
#     simplenoise.mtz  ~3% noise added
#     itr_vs_energy.txt  energy per iteration

set pdbfile       = ""
set mtzfile       = ""
set maxcycles     = 300
set maxadd        = 1
set wxc           = 0.1
set wxu           = 0.05
set overrides     = ""
set prefix        = start
set srun          = 1
set propagate     = 0
set snap_interval = 0
set snap_wxc      = 1.0
set fudgeify      = 0
set crowbars      = ""
set bonds         = ""
set angles        = ""
set torsions      = ""
set planes        = ""
set cdl           = True
set cdl_interp    = 1
set refine_cdl    = False
set fixweights    = 1
set fix_wxc       = ""
set omegas        = ""
set omega_esd     = ""
set macrocycles   = 5
set engine        = phenix
set labin         = "FP=FP SIGFP=SIGFP FREE=FreeR_flag"
set refmac_weight = ""
set lean          = 0
set backoff       = 0
set backoff_max   = 4
set scorer        = molprobify
set clashsplit    = 1
set rotarama      = 0
set rotas         = ""
set ramas         = ""
set rr_cut        = 2
set rr_fav        = 5
set graduate      = 0
set grad_picks    = 3
set grad_max      = 1
set grad_retry    = 30
set grad_force    = 0.2
set grad_k        = 10
set grad_abs      = 5
set prepass       = 0
set pp_nreg       = 16
set pp_overlap    = 4
set pp_cycles     = 5
set pp_nproc      = 16

foreach Arg ( $* )
  set key = `echo $Arg | awk -F= '{print $1}'`
  set val = `echo $Arg | awk -F= '{print $2}'`
  if("$Arg" =~ *.pdb) set pdbfile = $Arg
  if("$Arg" =~ *.mtz) set mtzfile = $Arg
  if("$key" == "maxcycles")     set maxcycles     = $val
  if("$key" == "maxadd")        set maxadd        = $val
  if("$key" == "wxc")           set wxc           = $val
  if("$key" == "wxu")           set wxu           = $val
  if("$key" == "overrides")     set overrides     = $val
  if("$key" == "prefix")        set prefix        = $val
  if("$key" == "srun")          set srun          = $val
  if("$key" == "propagate")     set propagate     = $val
  if("$key" == "snap_interval") set snap_interval = $val
  if("$key" == "snap_wxc")      set snap_wxc      = $val
  if("$key" == "fudgeify")      set fudgeify      = $val
  if("$key" == "crowbars")      set crowbars      = $val
  if("$key" == "bonds")         set bonds         = $val
  if("$key" == "angles")        set angles        = $val
  if("$key" == "torsions")      set torsions      = $val
  if("$key" == "planes")        set planes        = $val
  if("$key" == "cdl")           set cdl           = $val
  if("$key" == "cdl_interp")    set cdl_interp    = $val
  if("$key" == "refine_cdl")    set refine_cdl    = $val
  if("$key" == "fixweights")    set fixweights    = $val
  if("$key" == "fix_wxc")       set fix_wxc       = $val
  if("$key" == "omegas")        set omegas        = $val
  if("$key" == "omega_esd")     set omega_esd     = $val
  if("$key" == "macrocycles")   set macrocycles   = $val
  if("$key" == "engine")        set engine        = $val
  if("$key" == "labin")         set labin         = `echo $Arg | cut -d= -f2- | tr ',' ' '`
  if("$key" == "refmac_weight") set refmac_weight = $val
  if("$key" == "lean")          set lean          = $val
  if("$key" == "backoff")       set backoff       = $val
  if("$key" == "backoff_max")   set backoff_max   = $val
  if("$key" == "scorer")        set scorer        = $val
  if("$key" == "clashsplit")    set clashsplit    = $val
  if("$key" == "rotarama")      set rotarama      = $val
  if("$key" == "rotas")         set rotas         = $val
  if("$key" == "ramas")         set ramas         = $val
  if("$key" == "rr_cut")        set rr_cut        = $val
  if("$key" == "rr_fav")        set rr_fav        = $val
  if("$key" == "graduate")      set graduate      = $val
  if("$key" == "grad_picks")    set grad_picks    = $val
  if("$key" == "grad_max")      set grad_max      = $val
  if("$key" == "grad_retry")    set grad_retry    = $val
  if("$key" == "grad_force")    set grad_force    = $val
  if("$key" == "grad_k")        set grad_k        = $val
  if("$key" == "grad_abs")      set grad_abs      = $val
  if("$key" == "prepass")       set prepass       = $val
  if("$key" == "pp_nreg")       set pp_nreg       = $val
  if("$key" == "pp_overlap")    set pp_overlap    = $val
  if("$key" == "pp_cycles")     set pp_cycles     = $val
  if("$key" == "pp_nproc")      set pp_nproc      = $val
end
if("$crowbars" == "") set crowbars = $maxadd
if("$bonds" == "")    set bonds    = $maxadd
if("$angles" == "")   set angles   = $maxadd
if("$torsions" == "") set torsions = $maxadd
if("$planes" == "")   set planes   = $maxadd
if("$omegas" == "")   set omegas   = $maxadd
if("$rotas" == "")    set rotas    = $maxadd
if("$ramas" == "")    set ramas    = $maxadd

if("$pdbfile" == "" || "$mtzfile" == "") then
  echo "Usage: ground_factory_runme.com model.pdb data.mtz [options]"
  exit 1
endif

set scriptdir = `dirname $0`

# Two runs in one directory corrupt each other's restraint state
set thishost = `hostname`
if(-e ground_factory.lock) then
  set lock = ( `cat ground_factory.lock` )
  set lockalive = 1
  if($#lock == 2) then
    if("$lock[1]" == "$thishost") then
      ps -p $lock[2] >& /dev/null
      if($status) set lockalive = 0
    endif
  endif
  if($lockalive) then
    echo "ERROR: ground_factory.lock says another run ($lock) is using this directory."
    echo "       Remove ground_factory.lock if that run is dead."
    exit 1
  endif
endif
echo "$thishost $$" >! ground_factory.lock

set PHENIXRUN = "phenix.refine"
# interpolated CDL in refinement only matters with CDL on there
set refine_cdl_on = `echo $refine_cdl | awk '{print (tolower($1)=="true" || $1=="1")}'`
if($cdl_interp && $refine_cdl_on) set PHENIXRUN = "phenix.python ${scriptdir}/cdl_interp.py phenix.command_line.phenix_refine"
# the graduation step's local refinements run inside this job
set GRADPHENIX = "$PHENIXRUN"
if($srun) set PHENIXRUN = "srun -p debug $PHENIXRUN"

# phenix's default target is least-squares for the first two macro-cycles and
# ml after, and its weights differ ~10x between them, so one fixed weight
# needs one target
set targetarg = ""
if($fixweights) set targetarg = "main.target=ml"

set omegaarg = ""
set omegafudge = ""
if("$omega_esd" != "") then
  set omegaarg = "pdb_interpretation.peptide_link.omega_esd_override_value=$omega_esd"
  set omegafudge = "omega_esd=$omega_esd"
endif

if("$engine" != "phenix" && "$engine" != "refmac") then
  echo "ERROR: engine=$engine is neither phenix nor refmac"
  exit 1
endif
if("$scorer" != "molprobify" && "$scorer" != "wE_v2") then
  echo "ERROR: scorer=$scorer is neither molprobify nor wE_v2"
  exit 1
endif
# without molprobify's fudge files only fudgeify can restrain the outliers
if("$rotarama" == "1" && ("$engine" != "phenix" || "$fudgeify" != "1")) then
  echo "ERROR: rotarama=1 needs engine=phenix and fudgeify=1"
  exit 1
endif
# graduation tries the rotamer/Rama handler's restraints
if("$graduate" == "1" && "$rotarama" != "1") then
  echo "ERROR: graduate=1 needs rotarama=1"
  exit 1
endif
if("$scorer" == "wE_v2" && ("$engine" != "phenix" || "$fudgeify" != "1")) then
  echo "ERROR: scorer=wE_v2 needs engine=phenix and fudgeify=1"
  exit 1
endif
# the boxes are refined at phenix's fixed weights, with phenix's restraint files
if("$prepass" == "1" && ("$engine" != "phenix" || "$fixweights" != "1")) then
  echo "ERROR: prepass=1 needs engine=phenix and fixweights=1"
  exit 1
endif
# refmac matches LABIN loosely (FP picked Fpart in a file holding both), so it gets an mtz with only its own columns
if("$engine" == "refmac" && ! -e refmac_data.mtz) then
  set cadin = `echo $labin | awk '{for(i=1;i<=NF;i++){split($i,a,"="); printf "E%d=%s ", i, a[2]}}'`
  cad hklin1 $mtzfile hklout refmac_data.mtz << EOF >! cad_refmac.log
labin file 1 $cadin
EOF
  if(! -s refmac_data.mtz) then
    echo "ERROR: cad could not write refmac_data.mtz — see cad_refmac.log"
    exit 1
  endif
endif

set leanargs = ""
if($lean) set leanargs = "electron_density_maps.apply_default_maps=False output.write_mtz_file=False output.write_model_cif_file=False output.write_def_file=False"

# (a one-line if would redirect even when false, emptying a saved weight)
if("$engine" == "refmac" && "$refmac_weight" != "" && ! -e refmac_weight.txt) then
  echo $refmac_weight >! refmac_weight.txt
endif

# -----------------------------------------------------------------------
# Step 1: SS bonds
# -----------------------------------------------------------------------
if(! -e ss_link.cif || ! -e ss_link.eff) then
  echo "=== Detecting SS bonds ==="
  ${scriptdir}/make_ss_link.com $pdbfile
endif

set ssargs = ""
if(-s ss_link.cif && -s ss_link.eff) set ssargs = "ss_link.cif ss_link.eff"

# -----------------------------------------------------------------------
# Step 2: Static control files
# -----------------------------------------------------------------------
if(! -e noocc.eff) then
cat >! noocc.eff << EOF
data_manager {
  fmodel {
    xray_data {
      r_free_flags {
        generate = True
      }
    }
  }
}

refinement {
  pdb_interpretation {
    c_beta_restraints = False
    chir_volume_esd = 0.1
  }
  refine {
    strategy = *individual_sites individual_sites_real_space rigid_body \
               *individual_adp group_adp tls occupancies group_anomalous den
    occupancies { remove_selection = All }
    adp {
      individual {
        isotropic = not (element H or element D)
      }
    }
  }
  geometry_restraints.edits {
    excessive_bond_distance_limit = 100
  }
}
EOF
endif

if(! -e phenix_holdme.eff) then
  echo 'refine {}' >! phenix_holdme.eff
endif
if(! -e phenix_fudge.eff) then
  echo 'refine {}' >! phenix_fudge.eff
endif
if(! -e refmac_opts.txt)   touch refmac_opts.txt
if(! -e overrides.txt && "$overrides" != "") cp $overrides overrides.txt
if(! -e overrides.txt) touch overrides.txt

set overridearg = ""
if(-s overrides.txt) set overridearg = "overridefile=overrides.txt"

# -----------------------------------------------------------------------
# Step 3: Validate starting model, save reference geometry
# -----------------------------------------------------------------------
echo "=== Validating starting model ==="
mkdir -p this start
if(! -e start/refmac_opts_debump.txt) then
  if("$scorer" == "wE_v2") then
    set startbase = `basename $pdbfile .pdb`
    phenix.python ${scriptdir}/wE_v2.py $pdbfile cdl=${cdl} cdl_interp=${cdl_interp} clashsplit=${clashsplit} \
      $overridearg outprefix=$startbase
    ${scriptdir}/fudgelists_runme.com $startbase
  else
    ${scriptdir}/molprobify_runme.com $pdbfile keepgeo=1 writefudge=1 cdl=${cdl} cdl_interp=${cdl_interp} $overridearg
  endif
  cp refmac_opts_de*.txt refmac_opts_fix*.txt start/
endif

if(! -e default.geo) then
  echo "=== Running first phenix cycle to get reference .geo ==="
  $PHENIXRUN $pdbfile $mtzfile \
    prefix=${prefix} serial=001 \
    $ssargs noocc.eff \
    wxc_scale=${wxc} wxu_scale=${wxu} $targetarg $omegaarg \
    main.number_of_macro_cycles=5 cdl=${refine_cdl} \
    write_geo_file=True \
    phenix_holdme.eff phenix_fudge.eff >! phenix_001.log
  if($status) then
    echo "ERROR: initial phenix.refine failed — see phenix_001.log"
    exit 1
  endif
  cp ${prefix}_001.geo default.geo
endif

# X-ray weights phenix chose in iteration 001, averaged over its ml
# macro-cycles: "wxc wxu", unscaled.  Kept on a restart: with a carried
# ${prefix}_001.log (default.geo carried, no reference run) iteration 001
# overwrites it with a fixed-weight run, already scaled by wxc_scale
if(! -s fixed_weights.txt) then
  awk '/using refinement target/{t=$NF}\
       /\| wxc = /{ac+=$4;++nac; if(t=="ml"){c+=$4;++nc}}\
       /\| wxu = /{au+=$4;++nau; if(t=="ml"){u+=$4;++nu}}\
       END{if(nc && nu) print c/nc, u/nu; else if(nac && nau) print ac/nac, au/nau}' \
    ${prefix}_001.log >! fixed_weights.txt
endif
if($fixweights) then
  if(! -s fixed_weights.txt) then
    echo "ERROR: no wxc and wxu in ${prefix}_001.log to fix the weights at"
    exit 1
  endif
  echo "fixed weights from iteration 001: wxc wxu = `cat fixed_weights.txt`"
  if("$fix_wxc" != "") echo "fix_wxc set to $fix_wxc instead"
endif

# -----------------------------------------------------------------------
# Step 4: Iterative geometry-correction loop
# -----------------------------------------------------------------------
set num = `ls -1rt ${prefix}_???.pdb | tail -n 1 | awk -F_ '{print substr($NF,1,3)+0}'`
if("$num" == "") set num = 0

echo "=== Starting iterative loop from iteration $num ==="
if(! -e itr_vs_energy.txt) touch itr_vs_energy.txt

# For forward propagation, resume from the last model that was kept (not a reverted snap)
set startpdb = $pdbfile
if($propagate) then
  set _last = `awk '$2+0==$2 && $3!="snap_reverted"{n=$1} END{print n}' itr_vs_energy.txt`
  if("$_last" != "") then
    if(-e ${prefix}_${_last}.pdb) set startpdb = ${prefix}_${_last}.pdb
  endif
endif

# Snap revert tracking: prev_energy = last non-snap wE, pre_snap_startpdb = model before snap
set prev_energy = `awk '$2+0==$2 && $3==""{e=$2} END{print e+0}' itr_vs_energy.txt`
if("$prev_energy" == "0") set prev_energy = 9999
set pre_snap_startpdb = $startpdb

# Back-off state: the best wE and model so far and the number of halvings,
# resumed from itr_vs_energy.txt and backoff.txt
set best_energy = 9999
set best_pdb    = ""
set level       = 0
if($backoff) then
  set _best = ( `awk '$2+0==$2 && $3!="snap_reverted"{if(b=="" || $2+0<e){b=$1; e=$2+0}} END{if(b!="") print b, e}' itr_vs_energy.txt` )
  if($#_best == 2) then
    if(-e ${prefix}_$_best[1].pdb) then
      set best_pdb    = ${prefix}_$_best[1].pdb
      set best_energy = $_best[2]
    endif
  endif
  if(-s backoff.txt) then
    set level = `tail -n 1 backoff.txt | awk '{print $4+0}'`
  endif
  if($propagate && "$best_pdb" != "") set startpdb = $best_pdb
endif

foreach x ( `seq 1 $maxcycles` )

  set num = `echo $num | awk '{printf("%03d",$1+1)}'`

  # Determine wxc for this iteration (snap if interval is set and num is a multiple)
  set wxc_now = $wxc
  set is_snap = `echo $num $snap_interval | awk '{print ($2>0 && $1%$2==0)}'`
  if($is_snap) then
    set wxc_now = $snap_wxc
    echo "=== SNAP iteration $num : wxc_scale=$snap_wxc ==="
  endif

  # the model this iteration refines from (the graduation step's trials start there too),
  # and the override file as it is now (the graduation step adds to it)
  set itrstart = $startpdb
  set overridearg = ""
  if(-s overrides.txt) set overridearg = "overridefile=overrides.txt"

  # phenix ignores wxc_scale when wxc is fixed, but still applies wxu_scale
  set weightargs = ""
  if($fixweights) set weightargs = `awk -v s=$wxc_now '{print "target_weights.fix_wxc=" $1*s, "target_weights.fix_wxu=" $2}' fixed_weights.txt`
  if($fixweights && "$fix_wxc" != "") set weightargs = `awk -v x=$fix_wxc -v s=$wxc_now -v w=$wxc '{print "target_weights.fix_wxc=" x*s/w, "target_weights.fix_wxu=" $2}' fixed_weights.txt`

  # Skip if this iteration's output already exists
  if(-e ${prefix}_${num}.pdb) goto already_done

  if("$engine" == "refmac") then
    # Val1 H1 renamed and LINK records dropped, as for the final REFMAC step;
    # the first iteration uses refmac's automatic weight, later ones that times wxc
    awk '/H1 .VAL .   1 /{gsub("  H1 ","  H  ")} {print}' $startpdb | egrep -v LINK >! refmac_in.pdb
    # "altecode _" (no altloc) makes refmac look for altloc "_" and stop
    sed 's/ altecode _//g' refmac_opts.txt >! refmac_opts_refmac.txt
    set weightline = "weight auto"
    if(-s refmac_weight.txt) set weightline = "weight matrix `cat refmac_weight.txt`"
    refmac5 xyzin refmac_in.pdb xyzout ${prefix}_${num}.pdb \
      hklin refmac_data.mtz hklout ${prefix}_${num}.mtz << EOF >! refmac_${num}.log
labin $labin
make hydr Y
make hout Y
ncyc $macrocycles
refi bref iso
$weightline
@refmac_opts_refmac.txt
end
EOF
    if($status) then
      echo "refmac5 failed at iteration $num — stopping"
      break
    endif
    if(! -s refmac_weight.txt) then
      awk -v s=$wxc_now '/Weight matrix/{w=$NF} END{if(w+0>0) print w*s}' refmac_${num}.log >! refmac_weight.txt
      if(! -s refmac_weight.txt) then
        echo "ERROR: no 'Weight matrix' in refmac_${num}.log to scale"
        break
      endif
      echo "refmac matrix weight from iteration $num times ${wxc_now}: `cat refmac_weight.txt`"
    endif
  else
    # pre-pass: overlapping regions refined in small boxes first, the full-body run from the stitched model
    set refinestart = $startpdb
    if("$prepass" == "1") then
      set ppeffs = "noocc.eff phenix_holdme.eff phenix_fudge.eff"
      set ppcifs = ""
      if("$ssargs" != "") then
        set ppeffs = "noocc.eff ss_link.eff phenix_holdme.eff phenix_fudge.eff"
        set ppcifs = "ss_link.cif"
      endif
      phenix.python ${scriptdir}/prepass.py start=$startpdb data=$mtzfile out=prepass_${num} \
        partition=$pdbfile regions=prepass_regions effs="$ppeffs" cifs="$ppcifs" \
        args="$targetarg $omegaarg $weightargs wxu_scale=${wxu} cdl=${refine_cdl}" \
        nreg=$pp_nreg overlap=$pp_overlap cycles=$pp_cycles nproc=$pp_nproc >&! prepass_${num}.log
      set ppstatus = $status
      grep -a '^prepass:' prepass_${num}.log
      if($ppstatus == 0 && -s prepass_${num}/stitched.pdb) then
        set refinestart = prepass_${num}/stitched.pdb
      else
        echo "WARNING: pre-pass failed at iteration $num (prepass_${num}.log): refining from $startpdb"
      endif
    endif
    $PHENIXRUN $refinestart $mtzfile \
      prefix=${prefix} serial=${num} \
      $ssargs noocc.eff \
      wxc_scale=${wxc_now} wxu_scale=${wxu} $targetarg $omegaarg $weightargs \
      main.number_of_macro_cycles=${macrocycles} cdl=${refine_cdl} \
      write_geo_file=True $leanargs \
      phenix_holdme.eff phenix_fudge.eff >! phenix_${num}.log
    if($status) then
      echo "phenix.refine failed at iteration $num — stopping"
      break
    endif
  endif
  # NFS cache may lag after srun returns; wait up to 60s for the file to appear
  set _wait = 0
  while(! -e ${prefix}_${num}.pdb && $_wait < 60)
    sleep 1
    @ _wait++
  end
  if(! -e ${prefix}_${num}.pdb) break

  already_done:

  # Propagate: next iteration starts from this iteration's output
  if($propagate) set startpdb = ${prefix}_${num}.pdb

  if("$scorer" == "wE_v2") then
    # same log name, so the energy is read the same way
    phenix.python ${scriptdir}/wE_v2.py ${prefix}_${num}.pdb cdl=${cdl} cdl_interp=${cdl_interp} \
      clashsplit=${clashsplit} $overridearg outprefix=${prefix}_${num} | tee molprobify_${num}.log
    ${scriptdir}/fudgelists_runme.com ${prefix}_${num}
  else
    # writefudge=1 even with fudgeify: redo_harmonics and reweight_opts read
    # its refmac_opts_*.txt proposals
    set moltempfile = /dev/shm/${USER}/gf_${num}_
    ${scriptdir}/molprobify_runme.com ${prefix}_${num}.pdb keepgeo=1 writefudge=1 debug=1 \
      tempfile=${moltempfile} cdl=${cdl} cdl_interp=${cdl_interp} \
      $overridearg | tee molprobify_${num}.log
  endif

  set energy = `grep -a "weighted energy" molprobify_${num}.log | tail -n 1 | awk '{print $NF}'`
  set isnum = `echo "$energy" | awk 'NF==1 && $1+0==$1{print 1;exit} {print 0}'`
  if(! $isnum) then
    echo "ERROR: no weighted energy in molprobify_${num}.log — stopping"
    break
  endif

  # Log the energy; revert a snap that made things worse
  if($is_snap) then
    set snap_bad = `echo $energy $prev_energy | awk '{print ($2<9999 && $1 > $2)}'`
    if($snap_bad && $propagate) then
      echo "=== SNAP reverted (snap wE=$energy > pre-snap wE=$prev_energy) — reverting to $pre_snap_startpdb ==="
      set startpdb = $pre_snap_startpdb
      echo "$num $energy snap_reverted" >> itr_vs_energy.txt
    else
      echo "$num $energy snap" >> itr_vs_energy.txt
    endif
  else
    echo "$num $energy" >> itr_vs_energy.txt
    set prev_energy = $energy
    set pre_snap_startpdb = $startpdb
  endif
  echo "Iteration $num : energy = $energy"

  mkdir -p this
  cp refmac_opts_de*.txt refmac_opts_fix*.txt this/

  ${scriptdir}/redo_harmonics_runme.com startpdb=$startpdb prefix=$prefix
  cp refmac_opts_new.txt refmac_opts.txt

  # its refmac restraints and phenix_fudge.eff are replaced by fudgeify's
  if("$scorer" != "wE_v2") then
    ${scriptdir}/reweight_opts_runme.com maxadd=$maxadd
    cp refmac_opts_new.txt refmac_opts.txt
  endif

  # Back-off: an iteration that beats the best so far takes back one halving,
  # any other adds one; with propagate the next starts from the best model
  set fudgeargs = "maxadd=$maxadd crowbars=$crowbars bonds=$bonds angles=$angles torsions=$torsions planes=$planes omegas=$omegas rotas=$rotas ramas=$ramas"
  if($backoff) then
    set better = `echo $energy $best_energy | awk '{print ($1+0 < $2+0)}'`
    if($better) then
      set best_energy = $energy
      set best_pdb    = ${prefix}_${num}.pdb
      set level = `echo $level | awk '{print ($1>0 ? $1-1 : 0)}'`
    else
      set level = `echo $level $backoff_max | awk '{print ($1<$2 ? $1+1 : $2)}'`
    endif
    if($propagate) set startpdb = $best_pdb
    set fudgeargs = `echo $level $maxadd $crowbars $bonds $angles $torsions $planes $omegas $rotas $ramas | awk '{f=2^$1; split("maxadd crowbars bonds angles torsions planes omegas rotas ramas",k," "); for(i=2;i<=NF;i++){n=$i; if(n>0){n=int(n/f+0.5); if(n<1)n=1}; printf "%s=%d ", k[i-1], n}; printf "tighten=%g\n", 1+0.5/f}'`
    echo "$num $energy $best_energy $level $fudgeargs" >> backoff.txt
    echo "back-off: level $level, next iteration from $startpdb, $fudgeargs"
  endif

  if($fudgeify && "$engine" == "phenix") then
    # rotamer and Rama targets: nothing else in the factory restrains either
    set rrarg = ""
    if("$rotarama" == "1") then
      phenix.python ${scriptdir}/rotarama_targets.py ${prefix}_${num}.pdb $overridearg \
        cut=$rr_cut fav=$rr_fav out=${prefix}_${num}_rotarama.txt
      if($status) then
        echo "ERROR: rotarama_targets.py failed at iteration $num — stopping"
        break
      endif
      set rrarg = "rotarama=${prefix}_${num}_rotarama.txt"
      # graduation: a residue the data refuse becomes an override (grad_step.py);
      # phenix_fudge.eff is still the one this iteration refined with
      if("$graduate" == "1") then
        set gradeffs = "noocc.eff phenix_fudge.eff"
        set gradcifs = ""
        if("$ssargs" != "") then
          set gradeffs = "noocc.eff ss_link.eff phenix_fudge.eff"
          set gradcifs = "ss_link.cif"
        endif
        phenix.python ${scriptdir}/grad_step.py itr=$num model=${prefix}_${num}.pdb start=$itrstart \
          data=$mtzfile rotarama=${prefix}_${num}_rotarama.txt fullgeo=${prefix}_${num}_fullgeo.txt \
          effs="$gradeffs" cifs="$gradcifs" phenix="$GRADPHENIX" \
          args="$targetarg $omegaarg $weightargs cdl=${refine_cdl}" \
          picks=$grad_picks max=$grad_max retry=$grad_retry force=$grad_force k=$grad_k abs=$grad_abs \
          >&! grad_${num}.log
        grep -a '^graduate:' grad_${num}.log
        set gradfail = `grep -a -c Traceback grad_${num}.log`
        if($gradfail > 0) then
          echo "WARNING: grad_step.py failed at iteration $num, see grad_${num}.log; continuing"
        endif
        set nrefused = `awk '/^graduate: [0-9]+ refused/{n=$2} END{print n+0}' grad_${num}.log`
        if($nrefused > 0) then
          # the graduated residues leave the handler's list
          set overridearg = "overridefile=overrides.txt"
          phenix.python ${scriptdir}/rotarama_targets.py ${prefix}_${num}.pdb $overridearg \
            cut=$rr_cut fav=$rr_fav out=${prefix}_${num}_rotarama.txt
        endif
        echo "overrides: `grep -c OVERRIDE overrides.txt` lines after iteration $num"
      endif
    endif
    python3 ${scriptdir}/fudgeify.py ${prefix}_${num}_fullgeo.txt \
      $fudgeargs $omegafudge outfile=phenix_fudge.eff $overridearg \
      cbetadev=${prefix}_${num}_cbetadev.log $rrarg
    if($status) then
      echo "ERROR: fudgeify.py failed at iteration $num — stopping"
      break
    endif
  endif

  # Slow sigma escalation: tighten all external restraints by 1% per cycle,
  # drop distance restraints that went slack (sigma >= 5)
  awk '{sc=0} /^extern inter/{sc=26} /^extern dist/{sc=24} /^extern plane/{sc=NF} sc{$sc*=1.01} /^extern dist/ && $sc>=5{next} /^extern inter/ && $sc>=5{next} {print}' refmac_opts.txt >! refmac_opts_new.txt
  mv refmac_opts_new.txt refmac_opts.txt

end

# -----------------------------------------------------------------------
# Step 5: Final B-factor convergence with REFMAC
# -----------------------------------------------------------------------
# from the lowest-wE iteration (as back-off's best), else the last one
set finalpdb = `ls -1rt ${prefix}_???.pdb | tail -n 1`
set _best = ( `awk '$2+0==$2 && $3!="snap_reverted"{if(b=="" || $2+0<e){b=$1; e=$2+0}} END{if(b!="") print b, e}' itr_vs_energy.txt` )
if($#_best == 2) then
  if(-e ${prefix}_$_best[1].pdb) set finalpdb = ${prefix}_$_best[1].pdb
endif
echo "=== Final REFMAC B-factor convergence from $finalpdb ==="

cat << EOF >! refmac_opts_final.txt
damp 0 0.5 0
bfactor 5
solvent vdwprobe 1.1 ionprobe 1.1 rashrink 0.9
make hout Y
make hydr Y
EOF

# Fix H1 naming on N-terminal residue (VAL/ALA etc.) if present
cat $finalpdb |\
  awk '/H1 .VAL .   1 /{gsub("  H1 ","  H  ")} {print}' |\
  egrep -v LINK >! refmacme.pdb

cp refmac_opts.txt refmac_opts_beforefinal.txt
cp refmac_opts_final.txt refmac_opts.txt
converge_refmac.com $mtzfile refmacme.pdb >&! converge_B.log
cp refmac_opts_beforefinal.txt refmac_opts.txt
cp refmacout.pdb fmodelme.pdb

echo "=== Final validation ==="
if("$scorer" == "wE_v2") then
  phenix.python ${scriptdir}/wE_v2.py fmodelme.pdb cdl=${cdl} cdl_interp=${cdl_interp} clashsplit=${clashsplit} \
    $overridearg outprefix=fmodelme | tee molprobify_fmodelme.log
else
  ${scriptdir}/molprobify_runme.com fmodelme.pdb keepgeo=1 cdl=${cdl} cdl_interp=${cdl_interp} $overridearg | tee molprobify_fmodelme.log
endif

# -----------------------------------------------------------------------
# Step 6: Ideal structure factors
# -----------------------------------------------------------------------
set hires = `phenix.mtz.dump $mtzfile | awk '/^Resolution range:/{print $NF;exit}'`
if("$hires" == "") then
  echo "WARNING: could not read resolution of $mtzfile, using 1.5 A"
  set hires = 1.5
endif

echo "=== phenix.fmodel at ${hires} A ==="
rm -f fmodel.mtz
phenix.fmodel fmodelme.pdb k_sol=0.42 b_sol=45 high_res=${hires} \
  solvent_radius=1.1 shrink_truncation_radius=0.9 \
  grid_resolution_factor=1/5 file_name=fmodel.mtz | tee fmodel.log

chltofom -mtzin fmodel.mtz -mtzout hlified.mtz \
  -colin-phifom '/*/*/[PHIFMODEL,]'

rm -f freeme.mtz nonoise.mtz simplenoise.mtz
sftools << EOF
read hlified.mtz
set labels
F
PHI
HLA
HLB
HLC
HLD
calc Q col SIGF = 0.1
calc W col FOM = 0.99
write freeme.mtz col F SIGF PHI FOM HLA HLB HLC HLD
quit
EOF
FreeRer.com freeme.mtz > /dev/null
mv FreeRed.mtz nonoise.mtz

# Add ~3% noise: sigma_noise = F/30, added in quadrature with SIGF
sftools << EOF
read nonoise.mtz
calc col frac  = col F 30 /
calc col frac  = col frac 2 **
calc col SIGF  = col SIGF 2 **
calc col SIGF  = col SIGF col frac +
calc col SIGF  = col SIGF 0.5 **
calc col noise = col SIGF ran_g *
calc F col Fnew = col F col noise +
select col Fnew < 0.05
calc col noise = 0 col noise -
calc F col Fnew = col F col noise +
select all
calc F col F = col Fnew
delete col Fnew noise frac
write simplenoise.mtz
quit
EOF

echo ""
echo "=== Done ==="
echo "  Final model:         fmodelme.pdb"
echo "  Clean data:          nonoise.mtz"
echo "  Noisy data:          simplenoise.mtz"
echo "  Energy vs iteration: itr_vs_energy.txt"
rm -f ground_factory.lock
