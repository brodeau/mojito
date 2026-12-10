#!/usr/bin/env python3
# -*- Mode: Python; coding: utf-8; indent-tabs-mode: nil; tab-width: 4 -*-
#
##################################################################
#
#  Computes the sea-ice deformation rates (divergence, shear, total) at a given spatial scale
#  from the RGPS Lagrangian data, in one go.
#
#  It replaces the chain of scripts of `TEST_rgps/` (`do0ScanBatches.sh` ... `do4gatherDef.sh`):
#   1/ find the "batches": time bins with enough buoys having a valid next position   (rgps.ScanBatchesRGPS)
#   2/ build the 2-record cloud of points of each batch                                (rgps.BatchCloud2Rec)
#   3/ for each batch and each sub-sampling radius `rd_ss`, in parallel:
#        coarsify the cloud => build the quads => compute the deformations          (util.CoarsifyCloud,
#                                                                                       geomesh.QuadMesh2Rec,
#                                                                                       geomesh.DeformationFromQuads)
#   4/ for each batch, put together the different `rd_ss` (if several)               (geomesh.SelectNonOverlapQuads)
#   5/ save the `def_SHR_*`, `def_DIV_*`, `def_TOT_*` files for the PDF/scaling scripts (ncio.SaveDefFiles)
#
#  The RGPS file is looked for in `${DATA_DIR}/RGPS_Kwok_98/` (unless a full path is given).
#
#  Example:
#    export DATA_DIR=/home/laurent/data
#    ./rgps_deformation.py --file RGPS_1996-11-07_1997-06-01_traj.nc4 --date1 19961215 --date2 19970420 \
#                          --dtbin 72 --reskm 40 --rdss 31,33,35,37,39,41 --njobs 8
#
#
#    L. Brodeau, 2026
#
##################################################################

import argparse
from os import path, environ, makedirs
import numpy as np

import mojito as mjt
from mojito import config as cfg


def _runTask_( kS, rdss, pCLD, reskm, mode, lGroupTime, lChckTimeRec2, time_dev_max, cdlog, dtbin_h, lRdssGiven, iplot ):
    '''
       One task = one batch with one sub-sampling radius: coarsify => quads => deformations.
       With `iplot>0` (`--debug`), it also makes the figures of `coarsify_point_cloud.py` and `deformation.py`.
       All the printed messages go into a log file of the task (as the old chain did with `logs/`).
       Returns `(kS, rdss, dDef, cerr)`: `dDef` is the deformation dictionary, or `None` if the task gave no
       result, then `cerr` says why. A stop of the old code (`exit()`) or an error only ends this task,
       as in the old chain where each task was a separate job.
    '''
    import sys, traceback
    from contextlib import redirect_stdout, redirect_stderr
    #
    cflog = cdlog+'/'+pCLD.cbatch+'_rdss'+str(rdss)+'_'+str(reskm)+'km.log'
    dDef, cerr = None, ''
    with open(cflog, 'w') as flog, redirect_stdout(flog), redirect_stderr(flog):
        try:
            CLDc = mjt.CoarsifyCloud( pCLD, rdss, reskm=reskm, iplot=iplot )
            zQ = mjt.QuadMesh2Rec( CLDc, reskm, lGroupTime=lGroupTime )
            if zQ is None:
                cerr = 'no quads'
            else:
                dDef = mjt.DeformationFromQuads( zQ[0], zQ[1], time_dev_max, mode, lChckTimeRec2=lChckTimeRec2 )
                if dDef['Npoints'] < 1:
                    dDef, cerr = None, 'no deformation left after filtering'
                elif iplot>0:
                    # Maps of `deformation.py`: the file names have `<rd_ss>-` before the scale only if the
                    # radii were given (`LIST_RD_SS` in the old chain), and end with '_tbuoy' when the exact time
                    # of each buoy is used (`cfg.lc_accurate_time`), '_tglob' otherwise:
                    from mojito import config as cfg
                    crr = str(int(rdss))+'-' if lRdssGiven else ''
                    cfnm = 'RGPS_'+pCLD.cbatch+'_dt'+str(dtbin_h)+'_'+crr+str(reskm)+'km'
                    kk = mjt.MapsDefDebug( dDef, cfnm, figSfx=( '_tbuoy.png' if cfg.lc_accurate_time else '_tglob.png' ) )
        except SystemExit:
            # The old code stopped here (`exit()`): in the old chain only this job ended, same here:
            traceback.print_exc()
            cerr = 'stopped by the code (see log)'
        except Exception:
            traceback.print_exc()
            cerr = 'error (see log)'
    return kS, rdss, dDef, cerr



def _mergeTask_( kS, pDefsB, reskm, dtbin_h, iplot, cdlog ):
    '''
       One merge task = one batch: puts together the deformations of the different `rd_ss` (`SelectNonOverlapQuads()`),
       and with `iplot>0` (`--debug`) makes the maps of `gatherSlctBatch.py`.
       All the printed messages go into a log file of the task. Returns `(kS, dDef, cerr)`: `dDef` is `None` if the
       merge stopped (`exit()` of the code) or failed, then `cerr` says why: only this batch is lost.
    '''
    import traceback
    from contextlib import redirect_stdout, redirect_stderr
    #
    cflog = cdlog+'/S'+'%3.3i'%(kS)+'_merge_'+str(reskm)+'km.log'
    dDef, cerr = None, ''
    with open(cflog, 'w') as flog, redirect_stdout(flog), redirect_stderr(flog):
        try:
            dDef = mjt.SelectNonOverlapQuads( pDefsB, reskm )
            if iplot>0:
                kk = mjt.MapsDefDebug( dDef, 'RGPS_S'+'%3.3i'%(kS)+'_dt'+str(dtbin_h)+'_SLCT'+str(reskm)+'km', figSfx='.png' )
        except SystemExit:
            traceback.print_exc()
            cerr = 'stopped by the code (see '+cflog+')'
        except Exception:
            traceback.print_exc()
            cerr = 'error (see '+cflog+')'
    if cerr != '' and dDef is not None and iplot>0:
        # (the merge itself worked, only its maps failed: the deformations are kept)
        cerr = 'merge OK, but maps failed (see '+cflog+')'
    return kS, dDef, cerr


def _mapTask_( pDef, cvar, cfig ):
    '''
       One map task: map of one variable for one batch (`MapDefBatch()`). Returns an error message, or '' if OK:
       a failed map does not stop the other maps.
    '''
    import traceback
    try:
        kk = mjt.MapDefBatch( pDef, cvar, cfig )
        return ''
    except (SystemExit, Exception):
        traceback.print_exc()
        return cfig+': failed'


def _runPool_( func, lArgs, njobs ):
    '''
       Runs `func(*args)` for each `args` of the list `lArgs`, on `njobs` processes, and returns the list of the
       results in the same order as `lArgs`. A process pool is used: a new task starts as soon as any task ends.
       'fork': the processes get a copy of the configuration (`cfg.*` values) already set by the main process.
    '''
    if njobs > 1 and len(lArgs) > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool( min(njobs, len(lArgs)) ) as pool:
            return pool.starmap( func, lArgs )
    else:
        return [ func(*za) for za in lArgs ]


if __name__ == '__main__':

    ###################################################################################################
    # Command line:
    parser = argparse.ArgumentParser( description='Sea-ice deformation from RGPS data at a given scale, in one go.' )
    parser.add_argument('--file',   required=True, help='RGPS file (name in ${DATA_DIR}/RGPS_Kwok_98/, or full path)')
    parser.add_argument('--date1',  required=True, help='start date: YYYYMMDD or YYYYMMDD_hh:mm')
    parser.add_argument('--date2',  required=True, help='end date:   YYYYMMDD or YYYYMMDD_hh:mm')
    parser.add_argument('--dtbin',  required=True, type=int, help='width of the time bins used to find the batches [hours]')
    parser.add_argument('--reskm',  required=True, type=int, help='nominal spatial scale of the deformation [km]')
    parser.add_argument('--rdss',   default=None, help='comma-separated sub-sampling radii [km] (default: the one of `config.py` for this scale)')
    # The list of modes in the help comes from `config.known_modes`, so it stays up to date:
    parser.add_argument('--mode',   default='rgps', help='quality mode, one of: '+', '.join(cfg.known_modes)+' (default: rgps)')
    parser.add_argument('--njobs',  default=1, type=int, help='number of tasks run in parallel (default: 1)')
    parser.add_argument('--outdir', default='./npz', help='folder for the output files (default: ./npz)')
    parser.add_argument('--dt-window', default=None, help='accepted `dt` between the 2 positions of a buoy: "min,max" [hours] (default: `rc_dt_pair_min,rc_dt_pair_max` of `config.py`, 66,78 in mode rgps); with a wide window like 60,100 also use --no-time-chck-rec2')
    parser.add_argument('--no-time-chck-rec2', action='store_true', help='time check only at the 1st record of a batch (sets `lc_time_chck_rec2=False` of `config.py`): needed with a wide `--dt-window` like 60,100')
    parser.add_argument('--no-time-groups', action='store_true', help='one Delaunay per batch (old behavior) instead of one per group of consistent times')
    parser.add_argument('--save-batches', action='store_true', help='also save the deformations of each batch into `DEFORMATIONS_*.npz` files (needed for maps with `diags/plot_map_def.py`)')
    parser.add_argument('--pdfs', action='store_true', help='PDFs of the deformation rates at the end of the run (`PDF_*.npz` in --outdir, figures in ./figs/)')
    parser.add_argument('--debug', action='store_true', help='all the figures of the old chain of scripts (folders ./figs/SELECTION, ./figs/coarsify, ./figs/deformation, PDFs: implies --pdfs)')
    parser.add_argument('--maps', default=None, help='comma-separated variables to map for each batch: divergence,shear,total (figures in ./figs/maps/)')
    args = parser.parse_args()

    mode  = args.mode
    reskm = args.reskm
    dtbin_h = args.dtbin
    ik = cfg.controlModeName( path.basename(__file__), mode )

    # Location of the RGPS file: `${DATA_DIR}/RGPS_Kwok_98/` unless a path is given:
    cf_in = args.file
    if not '/' in cf_in:
        cdata_dir = environ.get('DATA_DIR')
        if not cdata_dir:
            mjt.printEE('set the `DATA_DIR` environment variable (folder that holds `RGPS_Kwok_98/` and `dist2coast/`)!')
        cf_in = cdata_dir+'/RGPS_Kwok_98/'+cf_in
    mjt.chck4f(cf_in)

    ###################################################################################################
    # Configuration (all the `cfg.*` values used by the functions below):
    kk = cfg.initialize( mode=mode )

    # Window of accepted `dt` between the 2 positions of a buoy, and Delaunay per time group or not:
    lGroupTime = not args.no_time_groups

    # `--debug`: all the figures of the old chain of scripts (`iplot=1` in each of them), PDFs included:
    iplot = 1 if args.debug else 0
    if args.debug: args.pdfs = True
    if args.dt_window:
        zw = [ float(c) for c in args.dt_window.split(',') ]
        cfg.rc_dt_pair_min, cfg.rc_dt_pair_max = int(zw[0]*3600), int(zw[1]*3600)
    # Time check at the 2nd record of a batch: from `cfg.lc_time_chck_rec2` (see `config.py`), the same setting
    # as in `BatchCloud2Rec()` and in the bash chain, unless `--no-time-chck-rec2` (to use with a wide `--dt-window`:
    # the 2nd-record times are then spread on purpose, ~72h and ~94h successors). The value is set in `cfg` so that
    # `BatchCloud2Rec()` sees it too:
    if args.no_time_chck_rec2:
        cfg.lc_time_chck_rec2 = False
    lChckRec2 = cfg.lc_time_chck_rec2

    kk = cfg.updateConfig4Scale( reskm, mode=mode )

    # Sub-sampling radii: given, or the default one for this scale:
    # (`lRdssGiven`: the radii were given, as `LIST_RD_SS` in the old chain => `<rd_ss>-` in the names of figures)
    lRdssGiven = bool(args.rdss)
    if args.rdss:
        vrdss = [ float(c) for c in args.rdss.split(',') ]
    else:
        vrdss = [ cfg.rc_d_ss ]
    # Same rounding as in the old file names (`int(rd_ss)`): 2 radii with the same integer part would be confused:
    if len(set([ int(r) for r in vrdss ])) != len(vrdss):
        mjt.printEE('2 sub-sampling radii have the same integer part:', vrdss)

    # Check that each sub-sampling radius can give quads at this scale. After the coarsify step, the points are at
    # least `rd_ss` apart, so the sides of the quads are about `rd_ss` or longer. Quads are only kept if their area is
    # in `[rc_Qarea_min, rc_Qarea_max]` (set by `updateConfig4Scale()` above):
    #  * `rd_ss` > sqrt(rc_Qarea_max) (largest side allowed) => all the quads are too large, none can be kept
    #    => stop now, before reading any data (for example the radii of 40 km used at 10 km);
    #  * `rd_ss` < 0.5*sqrt(rc_Qarea_min) (half the smallest side) => the coarsify step does almost nothing and most
    #    quads will be too small => only a warning, as RGPS points are already ~10 km apart (it can still work at
    #    small scales).
    zLmax = np.sqrt(cfg.rc_Qarea_max)
    zLmin = np.sqrt(cfg.rc_Qarea_min)
    lTooLarge = [ r for r in vrdss if r > zLmax ]
    if len(lTooLarge)>0:
        mjt.printEE('sub-sampling radii too large for '+str(reskm)+' km: '+str(lTooLarge)+' km! They must be <= '
                    +str(round(zLmax,2))+' km (largest quad side allowed at this scale), otherwise no quad can be kept.'
                    +' Default `rd_ss` for this scale: '+str(cfg.rc_d_ss)+' km.')
    lTooSmall = [ r for r in vrdss if r < 0.5*zLmin ]
    if len(lTooSmall)>0:
        print('\n *** WARNING: sub-sampling radii very small for '+str(reskm)+' km: '+str(lTooSmall)+' km (< '
              +str(round(0.5*zLmin,2))+' km, half the smallest quad side allowed): most quads will probably be too small!'
              +' Default `rd_ss` for this scale: '+str(cfg.rc_d_ss)+' km.')

    # Time limits that were hidden in the bash scripts:
    max_t_dev_batch = cfg.TimeDevMaxBatch( dtbin_h, reskm )
    time_dev_max    = cfg.TimeDevMaxDef(   dtbin_h, reskm )

    print('\n *** RGPS file: '+cf_in)
    print(' *** Scale: '+str(reskm)+' km, sub-sampling radii: '+str(vrdss)+' km')
    print(' *** Accepted dt between the 2 positions of a buoy: '+str(cfg.rc_dt_pair_min/3600)+'h < dt < '+str(cfg.rc_dt_pair_max/3600)+'h')
    print(' *** Time check also at the 2nd record of a batch (`lc_time_chck_rec2`): '+str(lChckRec2))
    print(' *** One Delaunay per group of consistent times: '+str(lGroupTime))
    print(' *** Time limits: batch records = '+str(max_t_dev_batch/3600)+'h, quad meshes = '+str(time_dev_max/3600)+'h')

    makedirs( args.outdir, exist_ok=True )
    cdlog = './logs'
    makedirs( cdlog, exist_ok=True )

    ###################################################################################################
    # Period of interest and RGPS data (read only once):
    cdt1, cdt2, cdtS1, cdtS2 = mjt.DateString( args.date1, args.date2, returnShort=True )
    idt1, idt2 = mjt.clock2epoch(cdt1), mjt.clock2epoch(cdt2)
    print('\n *** Period: '+cdt1+' to '+cdt2)

    Np, Nb, vIDsU0, vtime0, vIDs0, vlat0, vlon0, vykm0, vxkm0 = mjt.LoadData4TimeRange( idt1, idt2, cf_in, l_doYX=True )

    ###################################################################################################
    # 1/ Batches: found once and saved (cache), as the scan is the slow part.
    # The file name includes the `dt` window, as the batches depend on it:
    cwin = str(int(cfg.rc_dt_pair_min/3600))+'-'+str(int(cfg.rc_dt_pair_max/3600))+'h'
    cf_btch = args.outdir+'/RGPS_batch_selection_dt'+str(dtbin_h)+'h_'+cdtS1+'_'+cdtS2+'_mode-'+mode+'_win'+cwin+'.npz'

    # "Fingerprint" of the input data the batches are made from. The cache file stores indices of points in the
    # input data: if the input file changes (for example a new conversion of the `.mat` files with other times),
    # these indices point to points that are no longer the right ones. So the cache is used only if its
    # fingerprint is the same as the one of the current input: file name, file size, number of points read
    # for the period, first and last time of these points:
    lInPeriod = ~np.ma.getmaskarray(vIDs0)
    zfprint = np.array( [ float(path.getsize(cf_in)), float(Np), np.min(vtime0[lInPeriod]), np.max(vtime0[lInPeriod]) ] )
    cfprint = path.basename(cf_in)

    # Is there a cache file that we can use?
    lUseCache = False
    if path.exists(cf_btch):
        with np.load(cf_btch) as data:
            if 'input_file' in data.files and 'input_fprint' in data.files:
                lUseCache = ( str(data['input_file']) == cfprint ) and np.array_equal( data['input_fprint'], zfprint )
        if not lUseCache:
            print('\n *** WARNING: the batches in '+cf_btch+' were not made from the current input data! => ignoring this file, scanning again...')

    if lUseCache:
        print('\n *** Reading the batches already found in '+cf_btch)
        with np.load(cf_btch) as data:
            vTbin, Nbatches = data['vTbin'], int(data['Nbatches'])
            ZNB_ini, ZjtBinN, ZIDs, ZNRc, ZIX0 = data['NB_ini'], data['jtBinN'], data['IDs'], data['NRc'], data['ZIX0']
    else:
        # Scan, then save the batches with the fingerprint of the input data (an old cache file is overwritten):
        vTbin, Nbatches, ZNB_ini, ZjtBinN, ZIDs, ZNRc, ZIX0 = mjt.ScanBatchesRGPS( idt1, idt2, float(dtbin_h*3600), Nb, vIDsU0,
                                                                                   vtime0, vIDs0, vlat0, vlon0 )
        np.savez_compressed( cf_btch, dt_bin_sec=float(dtbin_h*3600), vTbin=vTbin, Nbatches=Nbatches, NB_ini=ZNB_ini,
                             jtBinN=ZjtBinN, IDs=ZIDs, NRc=ZNRc, ZIX0=ZIX0, input_file=cfprint, input_fprint=zfprint )
        print('\n *** Batches saved into '+cf_btch)
    del lInPeriod

    ###################################################################################################
    # 2/ 2-record cloud of points of each batch (a batch can be forgotten, then `None`):
    # A check of the old code that fails for one batch calls `exit()`: this stop (`SystemExit`) is caught here
    # so that only this batch is skipped, and not the whole run (the old `01_selection_xy.py` stopped
    # completely and lost all the following batches). The message of the failed check is printed just above:
    lClouds = []
    lBskip  = []
    for jS in range(Nbatches):
        try:
            zCLD = mjt.BatchCloud2Rec( jS, vTbin, ZNB_ini, ZjtBinN, ZIDs, ZNRc, ZIX0, vtime0, vlat0, vlon0, vykm0, vxkm0,
                                       max_t_dev_batch, iplot=iplot )
        except SystemExit:
            print('\n *** WARNING: batch S'+'%3.3i'%(jS)+' stopped by a check of the code (see the message above) => skipping this batch!')
            lBskip.append(jS)
            continue
        if zCLD is not None:
            lClouds.append( (jS, zCLD) )
    del vtime0, vIDs0, vlat0, vlon0, vykm0, vxkm0
    print('\n *** '+str(len(lClouds))+' batches kept out of '+str(Nbatches))
    if len(lBskip)>0:
        print(' *** WARNING: '+str(len(lBskip))+' batches were stopped by a check of the code: '+', '.join([ 'S'+'%3.3i'%(j) for j in lBskip ]))

    ###################################################################################################
    # 3/ For each batch and each `rd_ss`: coarsify => quads => deformations, in parallel:
    lTasks = [ (jS, rdss, zCLD, reskm, mode, lGroupTime, lChckRec2, time_dev_max, cdlog, dtbin_h, lRdssGiven, iplot)
               for (jS,zCLD) in lClouds for rdss in vrdss ]
    print('\n *** Launching '+str(len(lTasks))+' tasks on '+str(args.njobs)+' processes (logs in '+cdlog+'/)...')
    lRes = _runPool_( _runTask_, lTasks, args.njobs )

    # Tasks that gave no result (same as the jobs of the old chain that wrote no file):
    lFail = [ (kS, rdss, cerr) for (kS, rdss, dDef, cerr) in lRes if dDef is None ]
    if len(lFail)>0:
        print('\n *** '+str(len(lFail))+' tasks out of '+str(len(lRes))+' gave no deformation:')
        for (kS, rdss, cerr) in lFail:
            print('      * batch S'+'%3.3i'%(kS)+', rd_ss='+str(rdss)+'km: '+cerr)

    ###################################################################################################
    # 4/ For each batch, put together the deformations of the different `rd_ss` (in batch order).
    # The results of the tasks of each batch that gave deformations:
    lBtch = []
    for (jS,_) in lClouds:
        zDefsB = [ (rdss, dDef) for (kS, rdss, dDef, _) in lRes if kS==jS and dDef is not None ]
        if len(zDefsB)>0:
            lBtch.append( (jS, zDefsB) )
    del lRes
    # With 1 `rd_ss` there is nothing to merge; with several, 1 merge task per batch, in parallel (with `--debug`
    # each task also makes the maps of `gatherSlctBatch.py`). The results stay in batch order:
    if len(vrdss)==1:
        lMerged = [ (jS, zDefsB[0][1], '') for (jS, zDefsB) in lBtch ]
    else:
        print('\n *** Merging the `rd_ss` of '+str(len(lBtch))+' batches on '+str(args.njobs)+' processes (logs in '+cdlog+'/)...')
        lMerged = _runPool_( _mergeTask_, [ (jS, zDefsB, reskm, dtbin_h, iplot, cdlog) for (jS, zDefsB) in lBtch ], args.njobs )
    del lBtch
    lDefs = []
    lBdef = [] ; # batch number of each element of `lDefs` (for the names of the maps)
    for (jS, dDef, cerr) in lMerged:
        if cerr != '':
            print(' *** WARNING: merge of batch S'+'%3.3i'%(jS)+': '+cerr)
        if dDef is None:
            continue ; # only this batch is lost
        lBdef.append(jS)
        lDefs.append(dDef)
        # Deformations of this batch saved into its own file, if asked (same name as the files of the old chain:
        # 'SLCT' in the name when several `rd_ss` were put together):
        if args.save_batches:
            kk = mjt.SaveDefBatch( args.outdir, lDefs[-1], 'S'+'%3.3i'%(jS), dtbin_h, reskm,
                                   crdss=( 'SLCT' if len(vrdss)>1 else '' ) )

    ###################################################################################################
    # 5/ Save the deformations of all the batches for the PDF and scaling scripts:
    print('\n *** '+str(len(lDefs))+' batches with deformations, '+str(sum([ int(d['Npoints']) for d in lDefs ]))+' quads in total.')
    lfout = mjt.SaveDefFiles( args.outdir, lDefs, dtbin_h, reskm, corigin='RGPS' )
    print('\n *** Done! Files saved:')
    for cf in lfout: print('      * '+cf)

    ###################################################################################################
    # 6/ PDFs of the deformation rates of all the batches, if asked (same as `diags/mkpdfs.py` on the `def_*` files).
    # Rates in day^-1, all batches put together, as in the `def_*` files:
    if args.pdfs:
        zDiv = np.concatenate( [ cfg.rc_day2sec*d['divergence'] for d in lDefs ] )
        zShr = np.concatenate( [ cfg.rc_day2sec*d['shear']      for d in lDefs ] )
        zTot = np.concatenate( [ cfg.rc_day2sec*d['total']      for d in lDefs ] )
        kk = mjt.PDFsDef( zDiv, zShr, zTot, reskm, dtbin_h, args.outdir, corigin='RGPS' )
        del zDiv, zShr, zTot

    ###################################################################################################
    # 7/ Maps of the deformations of each batch, if asked (same figure as `diags/plot_map_def.py`).
    # Done at the very end: the color scales are those of the mode 'rgps_map' (as in `plot_map_def.py`), and
    # changing the configuration to this mode here has no effect on the computation, which is finished:
    if args.maps:
        lvmap = args.maps.split(',')
        for cv in lvmap:
            if not cv in ['divergence','shear','total']:
                mjt.printEE('`--maps`: unknown variable "'+cv+'" (divergence, shear or total)')
        kk = cfg.updateConfig4Scale( reskm, mode='rgps_map' )
        cdmap = './figs/maps'
        makedirs( cdmap, exist_ok=True )
        # 1 map task per batch and per variable, in parallel (`lDefs` and `lBdef`, batch number of each element
        # of `lDefs`, are in the same order):
        lMapT = [ ( dDef, cv, cdmap+'/map_'+cv+'_RGPS_S'+'%3.3i'%(jS)+'_dt'+str(dtbin_h)+'_'+str(reskm)+'km.png' )
                  for (jS, dDef) in zip(lBdef, lDefs) for cv in lvmap ]
        print('\n *** Making '+str(len(lMapT))+' maps on '+str(args.njobs)+' processes...')
        lErr = [ ce for ce in _runPool_( _mapTask_, lMapT, args.njobs ) if ce != '' ]
        if len(lErr)>0:
            print(' *** WARNING: '+str(len(lErr))+' maps failed:')
            for ce in lErr: print('      * '+ce)
