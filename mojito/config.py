#!/usr/bin/env python3
# -*- Mode: Python; coding: utf-8; indent-tabs-mode: nil; tab-width: 4 -*-

# `exit` is used in several error paths below, so we import it explicitly rather than relying on the
# built-in one (before, one call was `sys.exit(0)` without `sys` imported => `NameError`):
from sys import exit

fn_file_dist2coast = 'dist2coast/dist2coast_4deg_North.nc'


known_modes = ['thorough','model','rgps','xlose','rgps_map','rgps_track', 'rgps_PX', 'idealized' ]


def controlModeName( caller, mode ):
    if not mode in known_modes:
        print('ERROR [config.controlModeName::'+caller+']: unknow mode: '+mode+'!')
        exit(0)
    return 0


def initialize( mode='model' ):
    '''
    '''
    import numpy as np
    from os import environ
    #
    global rc_day2sec, nc_min_buoys_in_batch, nc_forced_batch_length, nc_min_cnsctv, nc_min_buoys_in_batch
    global rc_dt_pair_min, rc_dt_pair_max, lc_time_chck_rec2
    global data_dir
    global lc_drop_overlap, rc_Dtol_km
    global rc_Tang_min, rc_Tang_max
    global lc_accurate_time
    global lc_cancelShore, fdist2coast_nc, nc_MinDistFromLand
    global rcV_sckm, rcV_d_ss

    lk = controlModeName( 'initialize', mode )

    rc_day2sec = 24*3600

    nc_min_buoys_in_batch = 10 ; # minimum number of buoys for considering a batch a batch!

    lc_cancelShore      = True
    nc_MinDistFromLand  = 100. ; # how far from the nearest coast should our buoys be? [km]


    nc_forced_batch_length = 2 ; # enforce the length of a batch (each batch will have a maximum of `nc_forced_batch_length` records)
    nc_min_cnsctv = 2          ; # minimum number of consecutive buoy positions to store (>=2, because we need to do a d/dt)

    if mode in ['rgps_map']:
        nc_MinDistFromLand  = 50. ; # how far from the nearest coast should our buoys be? [km]

    # Window of accepted time intervals `dt` between the 2 positions of a buoy (pair of records) [s]:
    # the next position is accepted if `rc_dt_pair_min < dt < rc_dt_pair_max` (and, if several, the one
    # closest to the nominal 3 days `dt0_RGPS` is used). Used everywhere: by the driver `rgps_deformation.py`
    # and by the bash chain of scripts (`rgps/00_scan_batches.py`). (It replaces the older setting
    # `rc_dev_dt_Nmnl`, a tolerance around 72h: 6h, or 24h in modes 'xlose' and 'rgps_map'.)
    # In RGPS data (1996-1997) the time between 2 consecutive positions of a buoy has 2 sharp peaks:
    # 72h (~52% of the pairs) and ~94h (~19%). The old window, 72h +- 6h, rejected all the ~94h pairs
    # (about 28% of the usable pairs). A wider window, like 60h-100h, would keep both peaks.
    # Default: 66h-78h, i.e. 3 days +-6h (same as the old chain of scripts).
    rc_dt_pair_min =  66*3600
    rc_dt_pair_max =  78*3600
    # => to significantly increase the selection, use `rc_dt_pair_min,rc_dt_pair_max = 60h,100h`
    #    (and then set `lc_time_chck_rec2 = False` below, or use `--no-time-chck-rec2` with the driver).
    if mode in ['xlose','rgps_map']:
        # These modes used a wider tolerance (+-24h) around 72h, kept as it was:
        rc_dt_pair_min =  48*3600
        rc_dt_pair_max =  96*3600

    # Time check at the 2nd record of a batch ("too far from the mean time of all the points of the record"),
    # in `BatchCloud2Rec()` / `01_selection_xy.py` (`BatchTimeSanityCheck()`) and in `DeformationFromQuads()` /
    # `deformation.py` (`CheckTimeConsistencyQuads()`). The check at the 1st record is always done.
    #  * True  => done at both records (old behavior): fine with a narrow window around 72h (like 66h-78h, or 48h-96h
    #             in modes 'xlose' and 'rgps_map', with which it was always done);
    #  * False => only at the 1st record: !!! SET IT TO False WHEN YOU WIDEN THE WINDOW ABOVE (like 60h-100h) !!!
    #             because the 2nd-record times are then spread on purpose (~72h and ~94h successors), and the
    #             check would remove the ~94h buoys again, or stop the batch.
    lc_time_chck_rec2 = True

    lc_drop_overlap = False ; # Because this is done in Quad generation...
    rc_Dtol_km = 5. # (if lc_drop_overlap) tolerance distance in km below which we cancel 1 of the 2 buoys! => for both `l_drop_tooclose` & `lc_drop_overlap`
    #               # Should be same as `rc_d_ss` for 10km as in "updateConfig4Scale()"

    lc_accurate_time=True ; # use the exact time at each vertices of the quadrangles when computing deformations

    # Selection of appropriate quadrangles:
    rc_Tang_min =   5. ; # minimum angle tolerable in a triangle [degree]
    rc_Tang_max = 160. ; # maximum angle tolerable in a triangle [degree]


    data_dir = environ.get('DATA_DIR')
    if data_dir==None:
        print('\n ERROR: Set the `DATA_DIR` environement variable!\n'); exit(0)

    # `DATA_DIR` is the folder that directly holds `dist2coast/`, `RGPS_Kwok_98/` (and the model data like `NANUK4/`).
    # (Before, an extra `/data` was added here, while the model chains used `DATA_DIR` without it.)
    fdist2coast_nc = data_dir+'/'+fn_file_dist2coast


    #                     10   20   40     80    160   320    640
    rcV_sckm = np.array( [10,   20,   40,     80,    160,   320,    640 ], dtype=int)
    rcV_d_ss = np.array( [5.5,  15., 34.5,  74.75,   156., 315.6,  636. ]) ; # that could be `rcV_sckm - 4`a ...

    return 0



def updateConfig4Scale( res_km,  mode='model', ltalk=True ):
    '''
        * res_km: nominal scale for quadrangles we are dealing with [km]
    '''
    import numpy as np
    #
    global ivc_KnownScales, rc_d_ss, rcFracOverlapOK
    global rc_Qang_min, rc_Qang_max, rc_dRatio_max
    global rc_Qarea_min, rc_Qarea_max, rc_maxDevMeanAreaQuads, rc_t_dev_cancel
    global rc_MinDef, rc_MaxDef
    global rc_div_max_fig, rc_shr_max_fig, rc_tot_max_fig, rc_df_fig
    global lc_StrictPDF, rc_def_min_pdf, rc_def_max_pdf

    irk = int(res_km)

    lk = controlModeName( 'updateConfig4Scale', mode )

    rc_maxDevMeanAreaQuads = 3. * res_km/20. ; # +- tolerance in [km] on the MEAN scale of quadrangles in a batch
    #                               #    to accept a given scale. Ex: average scale of quadrangle = 15.9 km is accepted for 15 km !!

    rc_d_ss = 6. ; # default radius for subsampling the cloud of points [km]


    rcFracOverlapOK = 0.05 ; # when multi-realisation of coarsening (`rd_ss`) tells how much the two quadrangles from 2 different realisations can overlap (area),
    #                        # as a fraction of the nominal areas (=`reskm*reskm`)

    # Extremas for deformations, in [day^-1]:
    rc_MaxDef = 2.
    if mode in ['rgps']:
        rc_MinDef = 8.e-5   ; # Because noisy at tiny deformation!!! Based on scatter plot of scaling at 10km
    else:
        rc_MinDef = 1.e-15  ; # ~ 0 !

    # Extremas for deformations for PDFs only:
    lc_StrictPDF = False
    if lc_StrictPDF:
        rc_def_max_pdf =  0.5
        rc_def_min_pdf =  rc_MinDef
    else:
        rc_def_max_pdf =  0.5   ; # `2.0`for Anton in Olason al. 2022 !
        rc_def_min_pdf =  0.001 ; # Like Anton for Olason al. 2022 !

    # Extremas for deformations for figures only:
    rc_div_max_fig, rc_shr_max_fig, rc_tot_max_fig, rc_df_fig =  1., 1., 1.,0.1

    if mode in ['thorough','model']:
        rc_Qang_min =  40.  ; # minimum angle tolerable in a quadrangle [degree]
        rc_Qang_max = 140.
        rc_dRatio_max = 0.5 ; # value that `max(h1/h2,h2/h1)-1` should not exceed! h1 being the "height" and "width" of the quadrangle
        #
    elif mode in ['rgps','rgps_track']:
        rc_Qang_min =  40.  ; # minimum angle tolerable in a quadrangle [degree]
        rc_Qang_max = 140.
        rc_dRatio_max = 0.5 ; # value that `max(h1/h2,h2/h1)-1` should not exceed! h1 being the "height" and "width" of the quadrangle
        #
        if irk in [640]:
            rc_Qang_min =  20. ; # minimum angle tolerable in a quadrangle [degree]
        #
    elif mode in ['rgps_PX']:
        rc_Qang_min =  30.  ; # minimum angle tolerable in a quadrangle [degree]
        rc_Qang_max = 150.
        rc_dRatio_max = 0.7 ; # value that `max(h1/h2,h2/h1)-1` should not exceed! h1 being the "height" and "width" of the quadrangle
        #
    elif mode in ['rgps_map']:
        rc_Qang_min =  20.  ; # minimum angle tolerable in a quadrangle [degree]
        rc_Qang_max = 160.
        rc_dRatio_max = 1. ; # value that `max(h1/h2,h2/h1)-1` should not exceed! h1 being the "height" and "width" of the quadrangle
        #
    elif mode in ['xlose']:
        rc_Qang_min =  20.  ; # minimum angle tolerable in a quadrangle [degree]
        rc_Qang_max = 160.  ; # maximum angle tolerable in a quadrangle [degree]
        rc_dRatio_max = 1. ; # value that `max(h1/h2,h2/h1)-1` should not exceed! h1 being the "height" and "width" of the quadrangle









    if mode=='rgps_map' and irk>10:
        print('ERROR [updateConfig4Scale]: "mode=rgps_map" is only meant to be used at 10km !!!')
        exit(0)


    if mode=='idealized':

        print(' #### IDEALIZED ####')

        rc_div_max_fig, rc_shr_max_fig, rc_tot_max_fig, rc_df_fig =  0.12, 0.12, 1.2, 0.01
        rc_def_max_pdf =  2.



    else:


        if irk==10:
            rc_d_ss = 5.5
            rcFracOverlapOK = 1.e-9
            rc_maxDevMeanAreaQuads = 2
            rc_div_max_fig, rc_shr_max_fig, rc_tot_max_fig, rc_df_fig =  0.12, 0.12, 0.12, 0.01
            if mode in ['thorough','model']:
                rc_Qarea_min, rc_Qarea_max = 9.75*9.75, 10.25*10.25
            elif mode=='rgps_map':
                #rc_maxDevMeanAreaQuads = 5
                rc_maxDevMeanAreaQuads = 10 # lolo 2024
                #rc_Qarea_min, rc_Qarea_max = 6.*6.,14.*14.
                rc_Qarea_min, rc_Qarea_max = 5*5, 15*15 ; # lolo 2024
            elif mode=='rgps_PX':
                rc_maxDevMeanAreaQuads = 3
                rc_Qarea_min, rc_Qarea_max = 7.*7.,13.*13.
            elif mode=='xlose':
                rc_maxDevMeanAreaQuads = 10
                rc_Qarea_min, rc_Qarea_max = 5*5, 15*15
            else:
                rc_Qarea_min, rc_Qarea_max = 8.*8., 12.*12.
            #
        elif irk==20:
            rc_d_ss = 15.
            rcFracOverlapOK = 1.e-9
            rc_maxDevMeanAreaQuads = 4
            rc_div_max_fig, rc_shr_max_fig, rc_tot_max_fig, rc_df_fig = 1.e-1, 1.e-1, 1.e-1, 0.02
            if mode=='model':
                rc_Qarea_min, rc_Qarea_max = 19.5*19.5, 20.5*20.5
            else:
                rc_Qarea_min, rc_Qarea_max = 18.*18., 22.*22.
            #
        elif irk==40:
            rc_d_ss = 34.5
            rcFracOverlapOK = 0.05
            rc_maxDevMeanAreaQuads = 8
            rc_div_max_fig, rc_shr_max_fig, rc_tot_max_fig, rc_df_fig = 0.5e-1, 0.5e-1, 0.5e-1, 0.01
            if mode=='model':
                #rc_Qarea_min, rc_Qarea_max = 39.5*39.5, 40.5*40.5
                rc_Qarea_min, rc_Qarea_max = 39.*39., 41.*41.
            else:
                rc_Qarea_min, rc_Qarea_max = 35*35, 45*45
            #
        elif irk==80:
            rc_d_ss = 74.75
            rcFracOverlapOK = 0.05 ; #old
            rc_maxDevMeanAreaQuads = 16
            rc_div_max_fig, rc_shr_max_fig, rc_tot_max_fig, rc_df_fig = 1.e-1, 1.e-1, 1.e-1, 0.025
            if mode=='model':
                rc_Qarea_min, rc_Qarea_max = 78.*78., 82.*82.
            else:
                rc_Qarea_min, rc_Qarea_max = 70*70, 90*90
            #
        elif irk==160:
            rc_d_ss = 156.
            #rcFracOverlapOK = 0.1 ;# old
            rcFracOverlapOK = 0.15 ;# 2024?
            #rcFracOverlapOK = 0.2 ;# 2024?
            rc_maxDevMeanAreaQuads = 32
            rc_div_max_fig, rc_shr_max_fig, rc_tot_max_fig, rc_df_fig = 7.5e-2, 7.5e-2, 7.5e-2, 0.02
            if mode=='model':
                rc_Qarea_min, rc_Qarea_max = 156*156, 164*164
            else:
                rc_Qarea_min, rc_Qarea_max = 140*140, 180*180
            #
        elif irk==320:
            rc_d_ss = 315.6
            rcFracOverlapOK = 0.2; #best 2024 RGPS
            rc_maxDevMeanAreaQuads = 64
            rc_div_max_fig, rc_shr_max_fig, rc_tot_max_fig, rc_df_fig = 5.e-2, 5.e-2, 5.e-2, 0.01
            if mode=='model':
                rc_Qarea_min, rc_Qarea_max =  312*312, 328*328
            else:
                rc_Qarea_min, rc_Qarea_max =  280*280, 360*360
            #
        elif irk==640:
            rc_d_ss = 636.
            rcFracOverlapOK = 0.3 ; #??? 2024
            #rcFracOverlapOK = 0.5 ; #??? best?
            rc_maxDevMeanAreaQuads = 128
            rc_div_max_fig, rc_shr_max_fig, rc_tot_max_fig, rc_df_fig = 2.5e-2, 2.5e-2, 2.5e-2, 0.01
            if mode=='model':
                rc_Qarea_min, rc_Qarea_max =  624*624, 656*656
            else:
                rc_Qarea_min, rc_Qarea_max =  480*480, 800*800
            #bricolage:
            if mode in ['rgps_track']:
                rc_MaxDef = 0.026
            #
        else:
            print('ERROR [updateConfig4Scale()]: scale "'+str(irk)+' km" is unknown!'); exit(0)




    if mode in ['rgps','rgps_track']:
        from math import log2
        # scales = np.array([2**i * 10 for i in range(7)])
        # i      = np.array([ log2(rr/10) for rr in scales ])
        zdA_exp = 2.2
        zxp = int(log2(irk/10))
        zdA_tol = round( zdA_exp**zxp, 1 )
        rc_maxDevMeanAreaQuads = zdA_tol ; # this is lose
        print(' *** [updateConfig4Scale](): `rc_maxDevMeanAreaQuads` =', rc_maxDevMeanAreaQuads, 'km^2')
        zrk = float(irk)
        if irk==10:
            zrk = 10.25
        ilw, iuw = zrk-zdA_tol , zrk+zdA_tol
        rc_Qarea_min, rc_Qarea_max = ilw*ilw, iuw*iuw


    if ltalk: print(' *** [updateConfig4Scale](): upper and lower bound for scale "'+str(res_km)+' km":', np.sqrt([rc_Qarea_min, rc_Qarea_max]))
    if ltalk:
        print('              => rc_Qarea_min, Qarea_Nom, rc_Qarea_max =',rc_Qarea_min, res_km*res_km, rc_Qarea_max,'km^2')
        if mode in ['rgps','rgps_track']: print('                                   (+-',zdA_tol,'km)')

    #############################

    # Only for RGPS data:
    # *******************
    # When not at the nominal scale, we can adapt `rc_t_dev_cancel` to the scale we are dealing with:
    #    a quadrangle can involve points that are too distant from one another in terms of time
    #    => we disregard any quadrangles which standard deviation of the time of the 4 positions
    #       excess `t_dev_cancel` seconds !

    rc_t_dev_cancel = 60

    if mode in ['rgps','rgps_track','rgps_map']:
        if   res_km>=15. and res_km<35.:
            rc_t_dev_cancel =  300
        elif   res_km>=35. and res_km<45.:
            rc_t_dev_cancel =  600
        elif   res_km>=70. and res_km<150.:
            rc_t_dev_cancel =  1800
        elif res_km>=150. and res_km<300.:
            rc_t_dev_cancel =  3*3600
        elif res_km>=300. and res_km<600.:
            #rc_t_dev_cancel =  6*3600
            rc_t_dev_cancel =  18*3600 ; #ok!
        elif res_km>=600.:
            rc_t_dev_cancel = 12*3600 ; #???
            #rc_t_dev_cancel = 24*3600 ; #ok...

    if rc_t_dev_cancel > 60:
        if ltalk: print('\n *** `rc_t_dev_cancel` updated to ',rc_t_dev_cancel/3600,'hours!')

    return 0



def TimeDevMaxBatch( dtbin_h, reskm ):
    '''
       Max time deviation [s] of a point from the mean time of all the points of a batch record,
       used when the 2-record cloud of each batch is built (`rgps.BatchCloud2Rec()`).
       This rule was hidden in `TEST_rgps/do0ScanBatches.sh` (argument passed to `01_selection_xy.py`):
        * large scales (>=50 km) with wide time bins (>=72h): 2/3 of the bin width (bash integer division, in hours)
        * otherwise: about half the bin width, `floor(dtbin/2.01)` (default of `01_selection_xy.py`)
       * dtbin_h: width of the time bins [hours]
       * reskm:   nominal scale [km]
    '''
    from math import floor
    if reskm>=50 and dtbin_h>=72:
        return ( (dtbin_h*2)//3 )*3600
    else:
        return floor( (dtbin_h*3600)/2.01 )


def TimeDevMaxDef( dtbin_h, reskm ):
    '''
       Max time deviation [s] of a point from the mean time of all the points of a quad mesh,
       used when the deformations are computed (`geomesh.DeformationFromQuads()`).
       This rule was hidden in `TEST_rgps/do3ComputeDef_mp.sh` (3rd argument passed to `deformation.py`):
        * large scales (>=50 km) with wide time bins (>=72h): the bin width
        * otherwise: 2/3 of the bin width (computed as `dtbin*3600/2*20/15` with bash integer divisions)
       * dtbin_h: width of the time bins [hours]
       * reskm:   nominal scale [km]
    '''
    if reskm>=50 and dtbin_h>=72:
        return dtbin_h*3600
    else:
        return ( ( (dtbin_h*3600)//2 )*20 )//15
