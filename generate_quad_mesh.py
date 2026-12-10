#!/usr/bin/env python3
# -*- Mode: Python; coding: utf-8; indent-tabs-mode: nil; tab-width: 4 -*-
#
##################################################################
#  INPUT DATA: a `nc` file created with `ncSaveCloudBuoys()` of `mojito/ncio.py` !
#
#    L. Brodeau, 2023
#
#
#
# TO DO:
#
##################################################################

from sys import argv, exit
from os import path, environ, mkdir, makedirs
import numpy as np
from re import split

import mojito   as mjt
from mojito import config as cfg
from mojito.util import epoch2clock as e2c

idebug = 0

iplot = 0 ; # Create figures to see what we are doing...

rzoom_fig = 5

lExportCloudPoints = False ; # in case we want to save the location of valid/selected quads in a netCDF file with `ncSaveCloudBuoys`
#                           # => in order to seed from it!

mode_ctl_vrtc = 'maxdiff'


def _formDate_( idate ):
    cdate = str.replace( e2c(idate, precision='D'), '-', '')
    cdate = str.replace( cdate, '_', '-')
    cdate = str.replace( cdate, ':', 'h')
    return cdate


def _init4rec_( kr, pRec, pdate, cdt0, cfs, crkm, css ):
    krec = pRec[kr]
    print('\n\n *** QUAD-MESH GENERATION => record #'+str(krec)+': rec_itt = '+str(kr))
    #
    cdts = e2c(pdate[kr])
    cdte = _formDate_( pdate[kr] )
    cfbs = cfs+'_'+cdt0+'t0_'+cdte+'_'+crkm+'km'
    if css:
        cfbs = cfs+'_'+cdt0+'t0_'+cdte+'_'+css+'-'+crkm+'km'        
    print('    * which is original record '+str(krec)+' => date =',cdts,'=>',cfbs)
    cf_Q = './msh/Q-mesh_'+cfbs+'.npz'
    #
    return kr, krec, cdts, cdte, cfbs, cf_Q

#kr, krec, cdts, cdte, cfbs, cf_Q = _init4rec_( kr, pRec, pdate, cdt0, cfs, crkm, css )





if __name__ == '__main__':    
    
    crd_ss = None
    
    if not len(argv) in [5,6]:
        print('Usage: '+argv[0]+' <file_mojito.nc> <records to use (C), comma-separated> <basic_res_km> <mode (rgps,model,xlose)> (<rd_ss_km>)')
        exit(0)

    cf_nc_in = argv[1]
    lstrec = argv[2]
    creskm = argv[3]
    reskm = int(creskm)
    quality_mode = argv[4]
    ik = cfg.controlModeName( path.basename(__file__), quality_mode )

    if len(argv)==6:
        crd_ss = argv[5]

    
    vcrec = split(',',lstrec)
    Nrec  = len(vcrec)
    if Nrec!=2:
        mjt.printEE('we expect only 2 records!!! Nrec =',Nrec)
    
    vRec = np.array( [ int(vcrec[i]) for i in range(Nrec) ], dtype=int )
    del vcrec

    mjt.chck4f(cf_nc_in)
    
    if not path.exists('./msh'): mkdir('./msh')
    if iplot>0:
        fdir = './figs/quadgener/'+str(reskm)+'km'
        makedirs( fdir, exist_ok=True )
    
    # Loading the data for the 2 selected records:
    Nt, NbP, corigin, lTimePos = mjt.GetDimNCdataMJT( cf_nc_in )

    if NbP<4:
        mjt.printEE('only '+str(NbP)+' points in the cloud! => exiting!!!')
    
    if lTimePos: print(' *** "time_pos" data present in input netCDF file! => will use it!')

    kl = cfg.initialize( mode=quality_mode )
    kk = cfg.updateConfig4Scale( reskm, mode=quality_mode )

    zA_ideal = reskm*reskm ; # ideal Area of quadrangles to build!
    
    #print('\n *** Allowed deviation from '+creskm+' km for the MEAN scale of constructed quads (i.e. `sqrt(mean(Quad_areas))`) = ',cfg.rc_maxDevMeanAreaQuads,'km')
    print('\n *** Max time deviation accepted across vertices of a Quad: `rc_t_dev_cancel` =',cfg.rc_t_dev_cancel,'s')
    print('\n *** Will only retain quadrangles with an area comprised between '
          +str(round(cfg.rc_Qarea_min,1))+' km^2 and '+str(round(cfg.rc_Qarea_max,1))+' km^2, Nominal='+str(zA_ideal)+'km^2')
    print('       + min and max angles, and ratio dev:', cfg.rc_Qang_min, cfg.rc_Qang_max, cfg.rc_dRatio_max)
    
    # We need a string to name the output files:
    kdt = -4
    if corigin == 'RGPS':
        cfstr = 'RGPS_'+split('_', path.basename(cf_nc_in))[2] ; # Basically the name of the batch
        cdtbin = '_'+split('_', path.basename(cf_nc_in))[kdt] ; print('         > cdtbin =',cdtbin)
        #
    elif split('_',corigin)[0] == 'NEMO-SI3':
        sl = split('_', path.basename(cf_nc_in))[0:5] ; # Basically the name of the batch
        cfstr = sl[0]+'_'+sl[1]+'_'+sl[2]+'_'+sl[4]
        cdtbin = '_'+split('_', path.basename(cf_nc_in))[kdt] ; print('         > cdtbin =',cdtbin)
    if not cdtbin[1:3] in ['dt']:
        print('WARNING: we could not figure out `cdtbin`!')
        cdtbin = '_NoBin'
    cfstr += cdtbin
    

    if np.any(vRec>=Nt):
        mjt.printEE('some of the specified records # are >= '+str(Nt)+'  !')
    #
    vdate = np.zeros( Nrec,  dtype=int )
    vIDs  = np.zeros( NbP, dtype=int )
    zGC   = np.zeros( (NbP,2,Nrec) )
    zXY   = np.zeros( (NbP,2,Nrec) )
    zmsk  = np.zeros( (NbP,Nrec), dtype='i1' )
    ztim  = np.zeros( (NbP,Nrec), dtype=int )

    
    jr = 0
    for jrec in vRec[:]:
        if lTimePos:
            vdate[jr], zIDs, zGC[:,:,jr], zXY[:,:,jr], zmsk[:,jr], ztim[:,jr] = mjt.LoadNCdataMJT( cf_nc_in, krec=jrec, lmask=True,
                                                                                                          lGetTimePos=True, convention='F' )
        else:
            vdate[jr], zIDs, zGC[:,:,jr], zXY[:,:,jr], zmsk[:,jr]             = mjt.LoadNCdataMJT( cf_nc_in, krec=jrec, lmask=True,
                                                                                                          lGetTimePos=False, convention='F' )
        #
        print( ' * jrec = ',jrec, ', mean date =',e2c(vdate[jr]))    
        if jr==0:
            vIDs[:] = zIDs[:]
        else:
            if np.sum(zIDs[:]-vIDs[:])!=0:
                mjt.printEE('ID fuck up in input file!') 
        jr=jr+1

        
    # If the input file has no exact time for each point ("time_pos"), all the points get the date of the record:
    if not lTimePos:
        for jp in range(NbP):
            ztim[jp,:] = vdate[:]

    # Names of the 2 output files (quad meshes at the 1st and 2nd record), same as before:
    cdate0 = _formDate_( vdate[0] )
    _, _, _, _, cfbase1, cf_npzQ1 = _init4rec_( 0, vRec, vdate, cdate0, cfstr, creskm, crd_ss )
    _, _, _, _, cfbase2, cf_npzQ2 = _init4rec_( 1, vRec, vdate, cdate0, cfstr, creskm, crd_ss )

    # Method for the Delaunay triangulation, from the environment variable `TIME_GROUPS` (set in `conf.bash`):
    #  * `TIME_GROUPS=1`     => one Delaunay per group of points with consistent times at both records
    #                          (one group per SAR image for RGPS), as the default of the driver `rgps_deformation.py`;
    #  * missing or not "1"  => one Delaunay on all the points of the batch (old behavior).
    lGroupTime = ( environ.get('TIME_GROUPS','0') == '1' )
    print('\n *** One Delaunay per group of consistent times (`TIME_GROUPS`): '+str(lGroupTime))

    # The 2-record cloud of points, as the `Cloud2R` object that `QuadMesh2Rec()` expects:
    CLD = mjt.Cloud2R( vdate=vdate, vIDs=vIDs, xGC=zGC, xXY=zXY, xmsk=zmsk, xtim=ztim, origin=corigin, cbatch=cfstr )

    # Quad meshes at the 2 records. The code that was here (removal of the points masked at one of the records,
    # time controls, Delaunay, triangles => quads, recycling of the quads at the 2nd record and the fixes there)
    # is now in `mojito.geomesh.QuadMesh2Rec()`, also used by the driver `rgps_deformation.py`.
    # (The triangle mesh file `T-mesh_*.npz` is not written any longer: it was not used by the chain.)
    zQ = mjt.QuadMesh2Rec( CLD, reskm, lGroupTime=lGroupTime, mode_ctl_vrtc=mode_ctl_vrtc, idebug=idebug )
    if zQ is None:
        # No quad could be built: stop without writing any file, as before:
        print('\n *** No quads could be built! => exiting!')
        exit(0)
    QUADS1, QUADS2 = zQ

    # Save the quadrangular mesh info (same files as before, read by `deformation.py`):
    mjt.SaveClassPolygon( cf_npzQ1, QUADS1, ctype='Q', origin=corigin, reskm_nmnl=reskm )
    mjt.SaveClassPolygon( cf_npzQ2, QUADS2, ctype='Q', origin=corigin, reskm_nmnl=reskm )

    # Figures of the quads at the 2 records (only if `iplot>0`, 0 by default). The plot of the triangles
    # (`iplot>1`) is not possible any longer, as the triangles stay inside `QuadMesh2Rec()`:
    if iplot>0:
        vrngX = mjt.roundAxisRange( QUADS1.PointXY[:,0], rndKM=50. )
        vrngY = mjt.roundAxisRange( QUADS1.PointXY[:,1], rndKM=50. )

        if iplot>2:
            # Show only points composing the quadrangles:
            kk = mjt.ShowTQMesh( QUADS1.PointXY[:,0], QUADS1.PointXY[:,1], cfig=fdir+'/fig03a_QUADS1_'+cfbase1+'.png',
                                 ppntIDs=QUADS1.PointIDs, lGeoCoor=False, zoom=rzoom_fig )

        # Show only the quads with only the points that define them:
        print('\n *** Launching Quad-only plot for Quads at 1st record!')
        kk = mjt.ShowTQMesh( QUADS1.PointXY[:,0], QUADS1.PointXY[:,1], cfig=fdir+'/fig03_QUADS1_'+cfbase1+'.png',
                             ppntIDs=QUADS1.PointIDs, QuadMesh=QUADS1.MeshVrtcPntIdx, qIDs=QUADS1.QuadIDs,
                             lGeoCoor=False, zoom=rzoom_fig, rangeX=vrngX, rangeY=vrngY )

        # 2nd record:
        print('\n *** Launching Quad-only plot for Quads at 2nd record!')
        kk = mjt.ShowTQMesh( QUADS2.PointXY[:,0], QUADS2.PointXY[:,1], cfig=fdir+'/fig03_QUADS2_'+cfbase2+'.png',
                             ppntIDs=QUADS2.PointIDs, QuadMesh=QUADS2.MeshVrtcPntIdx, qIDs=QUADS2.QuadIDs,
                             lGeoCoor=False, zoom=rzoom_fig, rangeX=vrngX, rangeY=vrngY )

    del QUADS1, QUADS2

    print('\n --- Over!\n')
