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
#  To reproduce exactly the old chain of scripts (for checks), add `--old-chain`.
#
#    L. Brodeau, 2026
#
##################################################################

import argparse
from os import path, environ, makedirs
import numpy as np

import mojito as mjt
from mojito import config as cfg


def _runTask_( kS, rdss, pCLD, reskm, mode, lGroupTime, lChckTimeRec2, time_dev_max, cdlog ):
    '''
       One task = one batch with one sub-sampling radius: coarsify => quads => deformations.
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
            CLDc = mjt.CoarsifyCloud( pCLD, rdss )
            zQ = mjt.QuadMesh2Rec( CLDc, reskm, lGroupTime=lGroupTime )
            if zQ is None:
                cerr = 'no quads'
            else:
                dDef = mjt.DeformationFromQuads( zQ[0], zQ[1], time_dev_max, mode, lChckTimeRec2=lChckTimeRec2 )
                if dDef['Npoints'] < 1:
                    dDef, cerr = None, 'no deformation left after filtering'
        except SystemExit:
            # The old code stopped here (`exit()`): in the old chain only this job ended, same here:
            traceback.print_exc()
            cerr = 'stopped by the code (see log)'
        except Exception:
            traceback.print_exc()
            cerr = 'error (see log)'
    return kS, rdss, dDef, cerr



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
    parser.add_argument('--mode',   default='rgps', help='quality mode (default: rgps)')
    parser.add_argument('--njobs',  default=1, type=int, help='number of tasks run in parallel (default: 1)')
    parser.add_argument('--outdir', default='./npz', help='folder for the output files (default: ./npz)')
    parser.add_argument('--dt-window', default=None, help='accepted `dt` between the 2 positions of a buoy: "min,max" [hours] (default: from `config.py`)')
    parser.add_argument('--no-time-groups', action='store_true', help='one Delaunay per batch (old behavior) instead of one per group of consistent times')
    parser.add_argument('--old-chain', action='store_true', help='reproduce exactly the old chain of scripts: `--dt-window 66,78 --no-time-groups`')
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
    if args.old_chain:
        cfg.rc_dt_pair_min, cfg.rc_dt_pair_max = 66*3600, 78*3600
        lGroupTime = False
    if args.dt_window:
        zw = [ float(c) for c in args.dt_window.split(',') ]
        cfg.rc_dt_pair_min, cfg.rc_dt_pair_max = int(zw[0]*3600), int(zw[1]*3600)
    # With the old window (72h +- rc_dev_dt_Nmnl) the time checks are done at both records, as in the old chain;
    # with a wider window only at the 1st record (2nd-record times are spread on purpose):
    lOldWin = ( cfg.rc_dt_pair_min == mjt.dt0_RGPS-cfg.rc_dev_dt_Nmnl and cfg.rc_dt_pair_max == mjt.dt0_RGPS+cfg.rc_dev_dt_Nmnl )

    kk = cfg.updateConfig4Scale( reskm, mode=mode )

    # Sub-sampling radii: given, or the default one for this scale:
    if args.rdss:
        vrdss = [ float(c) for c in args.rdss.split(',') ]
    else:
        vrdss = [ cfg.rc_d_ss ]
    # Same rounding as in the old file names (`int(rd_ss)`): 2 radii with the same integer part would be confused:
    if len(set([ int(r) for r in vrdss ])) != len(vrdss):
        mjt.printEE('2 sub-sampling radii have the same integer part:', vrdss)

    # Time limits that were hidden in the bash scripts:
    max_t_dev_batch = cfg.TimeDevMaxBatch( dtbin_h, reskm )
    time_dev_max    = cfg.TimeDevMaxDef(   dtbin_h, reskm )

    print('\n *** RGPS file: '+cf_in)
    print(' *** Scale: '+str(reskm)+' km, sub-sampling radii: '+str(vrdss)+' km')
    print(' *** Accepted dt between the 2 positions of a buoy: '+str(cfg.rc_dt_pair_min/3600)+'h < dt < '+str(cfg.rc_dt_pair_max/3600)+'h')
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
    if path.exists(cf_btch):
        print('\n *** Reading the batches already found in '+cf_btch)
        with np.load(cf_btch) as data:
            vTbin, Nbatches = data['vTbin'], int(data['Nbatches'])
            ZNB_ini, ZjtBinN, ZIDs, ZNRc, ZIX0 = data['NB_ini'], data['jtBinN'], data['IDs'], data['NRc'], data['ZIX0']
    else:
        vTbin, Nbatches, ZNB_ini, ZjtBinN, ZIDs, ZNRc, ZIX0 = mjt.ScanBatchesRGPS( idt1, idt2, float(dtbin_h*3600), Nb, vIDsU0,
                                                                                   vtime0, vIDs0, vlat0, vlon0 )
        np.savez_compressed( cf_btch, dt_bin_sec=float(dtbin_h*3600), vTbin=vTbin, Nbatches=Nbatches, NB_ini=ZNB_ini,
                             jtBinN=ZjtBinN, IDs=ZIDs, NRc=ZNRc, ZIX0=ZIX0 )
        print('\n *** Batches saved into '+cf_btch)

    ###################################################################################################
    # 2/ 2-record cloud of points of each batch (a batch can be forgotten, then `None`):
    lClouds = []
    for jS in range(Nbatches):
        zCLD = mjt.BatchCloud2Rec( jS, vTbin, ZNB_ini, ZjtBinN, ZIDs, ZNRc, ZIX0, vtime0, vlat0, vlon0, vykm0, vxkm0,
                                   max_t_dev_batch )
        if zCLD is not None:
            lClouds.append( (jS, zCLD) )
    del vtime0, vIDs0, vlat0, vlon0, vykm0, vxkm0
    print('\n *** '+str(len(lClouds))+' batches kept out of '+str(Nbatches))

    ###################################################################################################
    # 3/ For each batch and each `rd_ss`: coarsify => quads => deformations, in parallel:
    lTasks = [ (jS, rdss, zCLD, reskm, mode, lGroupTime, lOldWin, time_dev_max, cdlog) for (jS,zCLD) in lClouds for rdss in vrdss ]
    print('\n *** Launching '+str(len(lTasks))+' tasks on '+str(args.njobs)+' processes (logs in '+cdlog+'/)...')
    if args.njobs > 1:
        import multiprocessing as mp
        # 'fork': the processes get a copy of the configuration (`cfg.*` values) already set above:
        with mp.get_context('fork').Pool( args.njobs ) as pool:
            lRes = pool.starmap( _runTask_, lTasks )
    else:
        lRes = [ _runTask_( *zt ) for zt in lTasks ]

    # Tasks that gave no result (same as the jobs of the old chain that wrote no file):
    lFail = [ (kS, rdss, cerr) for (kS, rdss, dDef, cerr) in lRes if dDef is None ]
    if len(lFail)>0:
        print('\n *** '+str(len(lFail))+' tasks out of '+str(len(lRes))+' gave no deformation:')
        for (kS, rdss, cerr) in lFail:
            print('      * batch S'+'%3.3i'%(kS)+', rd_ss='+str(rdss)+'km: '+cerr)

    ###################################################################################################
    # 4/ For each batch, put together the deformations of the different `rd_ss` (in batch order):
    lDefs = []
    for (jS,_) in lClouds:
        zDefsB = [ (rdss, dDef) for (kS, rdss, dDef, _) in lRes if kS==jS and dDef is not None ]
        if len(zDefsB)==0:
            continue
        if len(vrdss)==1:
            lDefs.append( zDefsB[0][1] )
        else:
            lDefs.append( mjt.SelectNonOverlapQuads( zDefsB, reskm ) )

    ###################################################################################################
    # 5/ Save the deformations of all the batches for the PDF and scaling scripts:
    print('\n *** '+str(len(lDefs))+' batches with deformations, '+str(sum([ int(d['Npoints']) for d in lDefs ]))+' quads in total.')
    lfout = mjt.SaveDefFiles( args.outdir, lDefs, dtbin_h, reskm, corigin='RGPS' )
    print('\n *** Done! Files saved:')
    for cf in lfout: print('      * '+cf)
