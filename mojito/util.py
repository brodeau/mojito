#!/usr/bin/env python3
# -*- Mode: Python; coding: utf-8; indent-tabs-mode: nil; tab-width: 4 -*-
#
##################################################################

from sys import exit, stderr
#from os import path ; #, mkdir
import numpy as np


# Both functions accept any number of arguments, like `print()`, because they are often called
# as `printEE('message', value1, value2)`. Before, they took only 1 argument, so such a call
# crashed with a `TypeError` and the real error message was lost:
def printEE( *cmsg ):
    print('\n * ERROR!!! =>', *cmsg, file=stderr)
    exit(0)

def printW( *cmsg ):
    print('\n * WARNING =>', *cmsg, file=stderr)

    
def chck4f( cf ):
    from os.path import exists
    if not exists(cf):
        printEE('[chck4f()]: file '+cf+' does not exist!')


def epoch2clock( it, precision='s', frmt='default' ):
    from datetime import datetime as dt
    from datetime import timezone
    #
    frmtdflt = '%Y-%m-%d'
    if frmt=='nodash':
        frmtdflt = '%Y%m%d'
    #
    it = int(it)
    if   precision=='s':
        ct = dt.fromtimestamp(it, timezone.utc).strftime(frmtdflt+"_%H:%M:%S")
    elif precision=='m':
        ct = dt.fromtimestamp(it, timezone.utc).strftime(frmtdflt+"_%H:%M")
    elif precision=='h':
        ct = dt.fromtimestamp(it, timezone.utc).strftime(frmtdflt+"_%H")
    elif precision=='D':
        ct = dt.fromtimestamp(it, timezone.utc).strftime(frmtdflt+"")
    else:
        printEE('[epoch2clock]: unknown precision "'+precision+'" !')
    return str(ct)


def clock2epoch( cdate, precision='s', cfrmt='advanced' ):
    from datetime import datetime as dt
    from datetime import timezone
    from re import split
    #
    if precision=='D':
        cdate = cdate+'_00:00:00'
    elif precision=='h':
        cdate = cdate+':00:00'
    elif precision=='m':
        cdate = cdate+':00'
    #    
    zfrmt = cfrmt
    if cfrmt=='guess':
        cdz = split('_',cdate)[0]
        ns = len(cdz)
        if  ns==10 and len(split('-',cdz))==3:
            zfrmt = 'advanced'
        elif ns==8:
            zfrmt = 'basic'
        else:
            printEE('[clock2epoch()]: could not guess format for date string: '+cdate)
    #
    if   zfrmt=='advanced':
        it = dt.strptime(cdate, "%Y-%m-%d_%H:%M:%S").replace(tzinfo=timezone.utc)
    elif zfrmt=='basic':
        it = dt.strptime(cdate, "%Y%m%d_%H:%M:%S").replace(tzinfo=timezone.utc)
    else:
        printEE('[clock2epoch()]: format "'+zfrmt+'" is unknown!')
    #   
    return int(it.timestamp())

        
def degE_to_degWE( X ):
    '''
    # From longitude in 0 -- 360 frame to -180 -- +180 frame...
    '''
    if np.shape( X ) == ():
        # X is a scalar
        from math import copysign
        return     copysign(1., 180.-X)*        min(X,     abs(X-360.))
    else:
        # X is an array
        return np.copysign(1., 180.-X)*np.minimum(X, np.abs(X-360.))


def DateString( date1, date2, dformat='YYYY-MM-DD_hh:mm:00', returnShort=False ):
    '''
        * date1, date2 : 2 dates in either of these 2 formats `YYYYMMDD` or `YYYYMMDD_hh:mm` !
    '''
    ldp1, lhp1 = len(date1)==8, len(date1)==14
    ldp2, lhp2 = len(date2)==8, len(date2)==14

    cY1,  cY2  = date1[0:4], date2[0:4]
    cmm1, cmm2 = date1[4:6], date2[4:6]
    cdd1, cdd2 = date1[6:8], date2[6:8]

    chhmm1, chhmm2 = '00:00', '00:00'
    if lhp1: chhmm1 = date1[9:11]+':'+date1[12:14]
    if lhp2: chhmm2 = date2[9:11]+':'+date2[12:14]

    cdt1 = str.replace(dformat,'YYYY-MM-DD',cY1+'-'+cmm1+'-'+cdd1)
    cdt2 = str.replace(dformat,'YYYY-MM-DD',cY2+'-'+cmm2+'-'+cdd2)
    cdtL1 = str.replace(cdt1,'hh:mm',chhmm1) ; # ex: 2001-04-22_02:30
    cdtL2 = str.replace(cdt2,'hh:mm',chhmm2)

    cdtS1 = cY1+cmm1+cdd1 ; # ex: 20010422
    cdtS2 = cY2+cmm2+cdd2

    if returnShort:
        return cdtL1, cdtL2,  cdtS1, cdtS2
    else:
        return cdtL1, cdtL2
    
    
def Haversine( plat, plon, xlat, xlon ):
    '''
    # ! VECTOR VERSION !
    # Returns the distance in km at the surface of the earth
    # between two GPS points (degreesN, degreesE)
    # (plat,plon)  : a point
    # xlat, xlon : 2D arrays
    #
    # Here we do not need accuracy on Earth radius, since the call
    # to this function is suposely made to find nearest point
    '''
    to_rad = 3.141592653589793/180.
    R = 6360. ; # radius of Earth in km (sufficient to take it as a constant here...)
    #
    a1 = np.sin( 0.5 * ((xlat - plat)*to_rad) )
    a2 = np.sin( 0.5 * ((xlon - plon)*to_rad) )
    a3 = np.cos( xlat*to_rad ) * np.cos(plat*to_rad)
    #
    return 2.*R*np.arcsin( np.sqrt( a1*a1 + a3 * a2*a2 ) )



def Dist2Coast( rlon, rlat, plon, plat, pdist2coat ):
    '''
       Returns the distance to the nearest coast of a given point (lon,lat)
        INPUT:
          * rlon, rlat: coordinates (scalars) [degrees East], [degrees West]
          * plon:       1D array of longitudes assosiated to `pdist2coat`
          * plat:       1D array of latitudes  assosiated to `pdist2coat`
          * pdist2coat: 2D array containing rasterized distance to coast (originally read in NC file) [km]
    '''
    rx = np.mod( rlon, 360. ) ; # [0:360] frame
    vx = np.mod( plon, 360. ) ; # [0:360] frame
    # Are we dangerously close to the [0--360] cut?
    #  => then will work in the [-180:180] frame:
    if rx > 355.:
        rx = degE_to_degWE( rx )
        vx = degE_to_degWE( vx )
        #print(' rlon, rlat =', rx, rlat)
    ip = np.argmin( np.abs(  vx[:] - rx  ) )
    jp = np.argmin( np.abs(plat[:] - rlat) )
    #print(' ip, jp =', ip, jp)
    #print(' Nearest lon, lat =', plon[ip], plat[jp])
    del vx, rx
    return max( pdist2coat[jp,ip] , 0. )


def TimeBins4Scanning( pdt1, pdt2, pdt,  iverbose=0 ):
    '''
       Need a time axis with bins to look for buoys within...

       Input:
                * pdt1, pdt2 : start & end time ([s] UNIX epoch time)
                * pdt        : width of bin ([s] UNIX epoch time)
       Returns:
                * nB :  number of bins
                * vTB : array(nB,3) axe==0 => time at center of bin      ([s] UNIX epoch time)
                *                        axe==1 => time at lower bound of bin ([s] UNIX epoch time)
                *                        axe==2 => time at upper bound of bin ([s] UNIX epoch time)
    '''
    #
    zhdt = pdt/2.
    #
    nB = int(round((pdt2 - pdt1) / pdt))
    print('\n *** New fixed time axis to use to scan data:\n    ===> nB = '+str(nB)+' time bins!')
    #
    vTB = np.zeros((nB,3), dtype=int  ) ; # `*,0` => precise time | `*,1` => bound below | `*,2` => bound above
    #
    vTB[0,0] =  pdt1 + zhdt    ; # time at center of time bin
    for jt in range(1,nB):
        tt = vTB[jt-1,0] + pdt
        vTB[jt,0] = tt                ; # time at center of time bin
    # Time bins bounds:
    vTB[:,1] = vTB[:,0] - zhdt
    vTB[:,2] = vTB[:,0] + zhdt
    #
    if iverbose>0:
        for jt in range(nB):
            print(" --- jt="+'%3.3i'%(jt)+": * center of bin => ",vTB[jt,0]," => ",epoch2clock(vTB[jt,0]))
            print("             * bin bounds    => "+epoch2clock(vTB[jt,1])+" - "+epoch2clock(vTB[jt,2])+"\n")
    #
    return nB, vTB



def OrderCW(xcoor):
    '''
    ## Sort points defined by their [x,y] coordinates clockwise
    ##
    ## https://gist.github.com/flashlib/e8261539915426866ae910d55a3f9959
    ##
    ## INPUT:
    ##        xcoor: 2D array of coordinates of shape (N,2) => N `[x,y]` coordinates
    ##
    '''

    # sort the points based on their x-coordinates
    isortX  = np.argsort(xcoor[:,0])
    xSorted = xcoor[isortX,:]

    # grab the left-most and right-most points from the sorted
    # x-roodinate points
    leftMost = xSorted[:2,:]
    isortML  =  isortX[:2]
    rghtMost = xSorted[2:,:]
    isortMR  =  isortX[2:]

    # now, sort the left-most coordinates according to their
    # y-coordinates so we can grab the top-left and bottom-left
    # points, respectively
    isortL     = np.argsort(leftMost[:,1])
    leftMost   = leftMost[isortL,:]
    (tl, bl)   = leftMost
    [i1l, i2l] = isortML[isortL]

    # if use Euclidean distance, it will run in error when the object
    # is trapezoid. So we should use the same simple y-coordinates order method.

    # now, sort the right-most coordinates according to their
    # y-coordinates so we can grab the top-right and bottom-right
    # points, respectively
    isortR     = np.argsort(rghtMost[:,1])
    rghtMost   = rghtMost[isortR,:]
    (tr, br)   = rghtMost
    [i1r, i2r] = isortMR[isortR]

    #idx = np.concatenate([idxL,idxR])
    #isort = np.array([isortX[i] for i in np.concatenate([isortL,isortR])])

    del isortX, isortL, isortR, leftMost, rghtMost, isortML, isortMR

    # return the coordinates in top-left, top-right,
    # bottom-right, and bottom-left order
    return np.array([tl, tr, br, bl], dtype="float32") , np.array([i1l, i1r, i2r, i2l])


def OrderCCW(xcoor):
    '''
    ## Sort points defined by their [x,y] coordinates counter clockwise
    ##
    ## https://gist.github.com/flashlib/e8261539915426866ae910d55a3f9959
    ##
    ## INPUT:
    ##        xcoor: 2D array of coordinates of shape (N,2) => N `[x,y]` coordinates
    ##
    '''
    zz = xcoor.copy()
    iz = np.array([0,1,2,3])
    zt, it = OrderCW(xcoor)
    #
    zz[1:4,:] = zt[:0:-1,:]
    iz[1:4]   = it[:0:-1]
    del zt, it
    return zz, iz



def SortIndicesCCW(xcoor):
    '''
    ## Sort points defined by their [x,y] coordinates counter-clockwise
    ##
    ## https://gist.github.com/flashlib/e8261539915426866ae910d55a3f9959
    ##
    ## INPUT:
    ##        xcoor: 2D array of coordinates of shape (N,2) => N `[x,y]` coordinates
    ##
    '''
    # sort the points based on their x-coordinates
    isortX  = np.argsort(xcoor[:,0])
    xSorted = xcoor[isortX,:]

    # grab the left-most and right-most points from the sorted
    # x-roodinate points
    leftMost = xSorted[:2,:]
    isortML  =  isortX[:2]
    rghtMost = xSorted[2:,:]
    isortMR  =  isortX[2:]

    # now, sort the left-most coordinates according to their
    # y-coordinates so we can grab the top-left and bottom-left
    # points, respectively
    isortL     = np.argsort(leftMost[:,1])
    [i1l, i2l] = isortML[isortL]

    # if use Euclidean distance, it will run in error when the object
    # is trapezoid. So we should use the same simple y-coordinates order method.

    # now, sort the right-most coordinates according to their
    # y-coordinates so we can grab the top-right and bottom-right
    # points, respectively
    isortR     = np.argsort(rghtMost[:,1])
    [i1r, i2r] = isortMR[isortR]

    #idx = np.concatenate([idxL,idxR])
    #isort = np.array([isortX[i] for i in np.concatenate([isortL,isortR])])

    del xSorted, isortX, isortL, isortR, leftMost, rghtMost, isortML, isortMR

    return np.array([i1l, i1r, i2r, i2l])



def IndXYClones( pXY, rmask_val=-999. ):
    '''
         Input: `pXY` is a 2D array of float containing x,y coordinates for Np points => shape=(Np,2)

             ==> will return the 1D integer vector containing row (points) indices (along Np)
                 corresponding to the location of points that already exist once, so the can be
                 suppresses or masked later on... (only a single occurence of a point coord. is
                 kept). While ignoring masked values flagged with `rmask_val`
    '''
    (_,nc) = np.shape(pXY)
    if (nc !=2 ):
        printEE('[IndXYClones]: second dimmension of pXY must be 2! (coordinates)')

    # A row (point) is masked when BOTH its coordinates are `rmask_val`. We test the whole row at
    # once with `np.all(...,axis=1)`. Before, `np.where(...)` + `[::2]` was used, which picks the
    # wrong rows as soon as a row has only one coordinate equal to `rmask_val`:
    lmaskd = np.all( pXY == rmask_val, axis=1 )

    # Row indices that exclude masked points:
    (IXvalid,) = np.where( ~lmaskd )

    # Row indices that select masked points:
    (IXmaskd,) = np.where(  lmaskd )

    _,Iunq = np.unique( pXY, axis=0, return_index=True )

    # keep the values of `Iunq` that are not in `IXmaskd`:
    IXokunq = np.setdiff1d( Iunq, IXmaskd ) ;

    # keep the values of `IXvalid` that are not in `IXokunq`:
    # => that's the indices of points that could be removed to shrink `pXY` !
    return np.setdiff1d( IXvalid, IXokunq )


def GetRidOfXYClones( pXY, rmask_val=-999. ):
    '''
         Input: `pXY` is a 2D array of float containing x,y coordinates for Np points => shape=(Np,2)

             ==> will return updated version of coordinates array `pXY`, rid of points already existing (clones)
    '''
    (_,nc) = np.shape(pXY)
    if (nc !=2 ):
        printEE('[GetRidOfXYClones]: second dimmension of pXY must be 2! (coordinates)')

    # Remove the rows given by `IndXYClones()`: the valid points that already exist once (only their
    # first copy is kept). Masked points are kept. Before, this function ended with `return pXY()`,
    # which always crashed (an array cannot be called like a function):
    return np.delete( pXY, IndXYClones(pXY, rmask_val=rmask_val), axis=0 )



def SubSampCloud( rd_km, pCoor,  convArray='F' ):
    '''
       * pCoor: [X,Y] if convArray='F' or [Y,X] if convArray='C' !!!
    '''
    from gudhi import subsampling as sbspl
    #
    cerr = '[util.SubSampCloud()]: '
    # Sanity check of input:
    if rd_km <= 0. or rd_km > 2000:
        printEE(cerr+'silly value for `rd_km`:',rd_km)
    (Nb0,n2) = np.shape(pCoor)
    if (n2 != 2 ):
        printEE(cerr+'second dimmension of `pCoor` must be 2 !')


    if   convArray=='F':
        zXY = pCoor.copy()
    elif convArray=='C':
        zXY = np.array( [ pCoor[:,1], pCoor[:,0] ] ).T
    else:
        printEE(cerr+'`convArray` can only be "F" or "C"!')
        
    zCoor = np.array( sbspl.sparsify_point_set( zXY, min_squared_dist=rd_km*rd_km ) )
    (Nb,_) = np.shape(zCoor)

    # Retrieve corresponding indices for selected points:
    idxleft = np.zeros(Nb, dtype=int)
    # We need the row where BOTH coordinates match the kept point, hence `np.all(...,axis=1)`.
    # Before, `np.where(zXY==zCoor[i,:])` matched any row with the same x OR the same y, so
    # `idx[0]` could be another point (regular grid, points on the central meridian, etc.):
    for i in range(Nb):
        (idx,) = np.where( np.all( zXY[:,:]==zCoor[i,:], axis=1 ) )
        if len(idx)==0:
            printEE(cerr+'could not find back point #'+str(i)+' of the sub-sampled cloud in the input cloud!')
        idxleft[i] = idx[0]
    del zXY
        
    if convArray=='C':
        # Need to put it back in correct indexing:
        zCoor = np.array( [ zCoor[:,1], zCoor[:,0] ] ).T
        
    return Nb, zCoor, idxleft




def StdDev( pmean, pX ):
    zz = pX[:] - pmean
    return np.sqrt( np.mean( zz*zz ) )





def Geo2CartNPSkm1D( pcoorG, lat0=70., lon0=-45. ):
    '''
         => from Geo coor. (lon,lat)[degrees] to cartesian (x,y)[km] with RGPS' `NorthPolarStereo` proj!
    '''
    from cartopy.crs import PlateCarree, NorthPolarStereo
    #
    (_,n2) = np.shape(pcoorG)
    if n2!=2:
        printEE('[Geo2CartNPSkm1D()]: input array `pcoorG` has a wrong a shape!')
    
    crs_src = PlateCarree() ;                                                   # this geographic coordinates (lat,lon)
    crs_trg = NorthPolarStereo(central_longitude=lon0, true_scale_latitude=lat0) ; # that's (lon,lat) to (x,y) RGPS ! (info from Anton)
    #
    zx,zy,_ = crs_trg.transform_points(crs_src, pcoorG[:,1], pcoorG[:,0]).T
    #
    return np.array([ zy/1000., zx/1000. ]).T


def CartNPSkm2Geo1D( pcoorC, lat0=70., lon0=-45.,  convArray='C' ):
    '''
         => from cartesian (Y,X) coordinates [km] with RGPS' `NorthPolarStereo` proj
         => to Geo coor. (lat,lon) [degrees] !
    '''
    from cartopy.crs import PlateCarree, NorthPolarStereo
    #
    (_,n2) = np.shape(pcoorC)
    if n2!=2:
        printEE('[CartNPSkm2Geo1D()]: input array `pcoorC` has a wrong a shape!')    
    #
    crs_src = NorthPolarStereo(central_longitude=lon0, true_scale_latitude=lat0) ; # that's (lon,lat) to (x,y) RGPS ! (info from Anton)
    crs_trg = PlateCarree() ;                                                   # this geographic coordinates (lat,lon)
    #
    if convArray=='C':
        zlon,zlat,_ = crs_trg.transform_points(crs_src, 1000.*pcoorC[:,1], 1000.*pcoorC[:,0]).T
        zGC = np.array( [zlat, zlon] ).T
    elif convArray=='F':
        zGC = np.array( crs_trg.transform_points(crs_src, 1000.*pcoorC[:,0], 1000.*pcoorC[:,1]) )
        zGC = zGC[:,:2] ; # cause 2nd dim is of size 3...
    else:
        printEE('[CartNPSkm2Geo1D()]: `convArray` can only be "C" or "F"!')
    #
    return zGC




def ConvertGeo2CartesianNPSkm( plat, plon, lat0=70., lon0=-45. ):
    '''
         => from Geo coor. (lon,lat)[degrees] to cartesian (x,y)[km] with RGPS' `NorthPolarStereo` proj!
    '''
    #
    from cartopy.crs import PlateCarree, NorthPolarStereo
    #
    crs_src = PlateCarree() ;                                                   # this geographic coordinates (lat,lon)
    crs_trg = NorthPolarStereo(central_longitude=lon0, true_scale_latitude=lat0) ; # that's (lon,lat) to (x,y) RGPS ! (info from Anton)
    #
    ndim = len(np.shape(plon))
    #
    zx,zy,_ = crs_trg.transform_points(crs_src, plon, plat).T
    #
    if ndim==2:
        zx,zy = zx.T, zy.T
        #
    return zy/1000., zx/1000.



def ConvertCartesianNPSkm2Geo( pY, pX, lat0=70., lon0=-45. ):
    '''
         => from cartesian (x,y)[km] with RGPS' `NorthPolarStereo` proj to Geo coor. (lon,lat)[degrees] !
    '''
    #
    from cartopy.crs import PlateCarree, NorthPolarStereo
    #
    crs_src = NorthPolarStereo(central_longitude=lon0, true_scale_latitude=lat0) ; # that's (lon,lat) to (x,y) RGPS ! (info from Anton)
    crs_trg = PlateCarree() ;                                                   # this geographic coordinates (lat,lon)
    #
    ndim = len(np.shape(pX))
    #
    zlon,zlat,_ = crs_trg.transform_points(crs_src, 1000.*pX, 1000.*pY).T
    #
    if ndim==2:
        zlon,zlat = zlon.T, zlat.T
        #
    return zlat, zlon



def CheckTimeConsistencyQuads( kF, QD, time_dev_from_mean_allowed, iverbose=0 ):
    '''
        We look at the position DATE of all the points composing a group of quads
        (Quad class `QD`) and return a message error if some points are too far 
        in time from the mean of all the points...

        * kF: file number
        * QD: Quad class loaded from file `kF`
        * time_dev_from_mean_allowed: maximum time deviation from the mean allowed
    '''
    if iverbose>0:
        print('\n *** In file #'+str(kF)+':')
    #
    if len(np.shape(QD.PointTime))>1:
        printEE('[CheckTimeConsistencyQuads()]: wrong shape for time array of Quad! (should be 1D!) => ',np.shape(QD.PointTime))
    #
    if iverbose>0: print('     (time_dev_from_mean_allowed =', time_dev_from_mean_allowed/60.,' minutes)' )
    #for zt in QD.PointTime:  print(epoch2clock(zt)); #lolo
    rTmean = np.mean(QD.PointTime)
    if iverbose>0: cTmean = epoch2clock(rTmean)
    rStdDv = StdDev(rTmean, QD.PointTime)
    if iverbose>0: print('     => Actual Mean time =',cTmean,', Standard Deviation =',rStdDv/60.,' minutes!')
    zadiff = np.abs(QD.PointTime-rTmean)
    zdt = np.max(zadiff)/60.
    if iverbose>0: print('     ==> furthest point is '+str(round(zdt,2))+' minutes away from mean!')
    #
    if np.any(zadiff>time_dev_from_mean_allowed):
        print('[CheckTimeConsistencyQuads()]: some points read in file #'+str(kF)+' are too far (in time) from mean time!')
        print('                                     => max allowed deviation =',time_dev_from_mean_allowed/3600,'hours')
        (idxFU,) = np.where(zadiff>time_dev_from_mean_allowed)
        dmaxFU = np.max(zadiff[idxFU])
        print('                                     => max found here =',dmaxFU/3600,'hours')
        exit(0)
    else:
        if iverbose>0: print('     => ok! No points further than '+str(time_dev_from_mean_allowed/60.)+' minutes from mean...')
    #
    return rTmean, rStdDv







def CancelTooClose( krec, rdkm, plat, plon, pmsk, NbPass=2, iverbose=0 ):
    '''
       Eliminates points too close to each other (one of the 2, keep the one with longest series!)
       * krec: record to focus on
       * rdkm: distance criterion for elimination [km]
       * plat, plon: 2D arrays of lat,lon [Nrec,Nbuoy]
       * pmsk      : 2D arrays of mask [Nrec,Nbuoy]
    '''
    #
    nB  = np.sum(pmsk[krec,:]) ; # Number of valid buoys at specified records
    (_,nBall) = np.shape(pmsk) ; # Total number of buoys (valid or not)
    zlat,zlon = plat[krec,:],plon[krec,:]
    #
    # The mask is copied ONCE, before the passes, so that each pass starts from what the previous
    # passes have removed (before, it was reset at each pass, and pass 2 just did the same work again).
    # `zmsk[krec,:]` tells if a buoy is still valid at `krec` (not masked and not removed):
    zmsk = pmsk.copy()
    #
    for jp in range(NbPass):
        print('\n *** Applying initial overlap cleaning at the scale of '+str(rdkm)+' km')
        #
        # Loop over ALL the buoys (before, it was over the first `nB` ones only, while `nB` is the
        # number of VALID buoys, so with masked buoys some valid ones were never tested):
        for jb in range(nBall):
            if jb%1000==0: print('       pass #'+str(jp+1)+'.... '+str(jb)+' / '+str(nBall)+'...')
            # All the following work should be done only if present buoy is valid and not cancelled yet:
            if zmsk[krec,jb] == 1:
                vdist = Haversine( zlat[jb], zlon[jb], zlat, zlon ) ; # estimates of distances (km) with all other buoy at this same time record:
                #
                if vdist[jb] != 0.:
                    printEE('[CancelTooClose()]: distance with yourself should be 0!')
                vdist[jb] = 9999.     ; # need to mask itself (distance = 0!)
                # Masked buoys and buoys already removed must not count as neighbors, so we give them
                # the same large distance:
                vdist[zmsk[krec,:]==0] = 9999.
                rdmin = np.min(vdist)
                if iverbose>2: print('    ==> closest neighbor buoy is at '+str(round(rdmin,2))+' km !')
                #
                if rdmin < rdkm:
                    # There is at least 1 buoy too close!
                    # We only deal wit 2 buoys at the time the one we are dealing with and the closest one (otherwize could remove to many)
                    (idx_2c,) = np.where( vdist == rdmin )
                    j2c = idx_2c[0]
                    # Now we have to look at the one of the two that has the longest record:
                    nr1, nr2 = np.sum(zmsk[:,jb]), np.sum(zmsk[:,j2c])
                    if iverbose>2: print(' Nb. of valid records for this buoy and the one too close:',nr1,nr2)
                    if nr1<nr2: j2c=jb ; # we should cancel this one not the found one!
                    # Remove the buoy from `krec` onward (this also marks it as removed for the next tests):
                    zmsk[krec:,j2c] = 0
    ### for jp in range(NbPass)

    nBn = np.sum(zmsk[krec,:])
    print('      => we remove '+str(nB-nBn)+' buoys at all records!')
    (idx_keep,) = np.where(zmsk[krec,:]==1)
    #
    return nBn, idx_keep





# Object that carries a cloud of points (buoys) known at 2 records, in memory.
# It replaces the `SELECTION_*.nc` files (written by `ncSaveCloudBuoys()` and read back by
# `LoadNCdataMJT(..., lmask=True, lGetTimePos=True, convention='F')`) of the old chain of scripts:
# its arrays have the same shapes, the same 'F' convention and the same content as what
# `LoadNCdataMJT()` returns, so the functions that follow can use it in place of the file.
from dataclasses import dataclass

@dataclass
class Cloud2R:
    vdate:  np.ndarray ; # (2,)       int:   "mean" date of each record [s, UNIX epoch time]
    vIDs:   np.ndarray ; # (nP,)      int:   ID of each point (buoy)
    xGC:    np.ndarray ; # (nP,2,2)   float: geographic coordinates [:,0,:]=lon [:,1,:]=lat, last axis = record
    xXY:    np.ndarray ; # (nP,2,2)   float: cartesian coordinates  [:,0,:]=x   [:,1,:]=y [km], last axis = record
    xmsk:   np.ndarray ; # (nP,2)     int8:  1 => point valid at this record, 0 => not valid
    xtim:   np.ndarray ; # (nP,2)     int:   exact time of each point at each record [s, UNIX epoch time]
    origin: str        ; # origin of the data, like 'RGPS'
    cbatch: str        ; # name of the batch, like 'S000'
    cfname: str = ''   ; # name of the batch as in the old `nc/SELECTION_<cfname>.nc` files, like
    #                  #  'RGPS_S000_dt6_19970101h12_19970101h18' (used in the names of the debug figures)

    @property
    def nP(self):
        # Number of points in the cloud:
        return len(self.vIDs)



def CoarsifyCloud( pCLD, rd_ss, reskm=None, iplot=0 ):
    '''
       Sub-samples ("coarsifies") a 2-record cloud of points so that the points kept are at least
       `rd_ss` km apart at the 1st record; the same points (buoys) are kept at the 2nd record.
       This is the code of the `__main__` of `coarsify_point_cloud.py`, moved here without any change in
       the logic of the path that was used (its options `l_varying_dist2coast` and
       `l_intermediate_randomization_big_scales` were set to `False`, so they are not moved).

       Purpose: RGPS points are ~10 km apart; to build quadrangles of size ~L km (scale of the deformation),
       the cloud is first sub-sampled with a radius `rd_ss` a bit smaller than L.

       Input:
        * pCLD:  a `Cloud2R` object (for example from `rgps.BatchCloud2Rec()`)
        * rd_ss: radius of the sub-sampling [km]
        * reskm: nominal scale [km], only used in the names of the figures
        * iplot: >0 => same figures as `coarsify_point_cloud.py` (map of the points kept, at each record) in
                 `./figs/coarsify/<reskm>km/00_PROJ_<cfname>_rec<NNN>_rdss<rd_ss>_SS<reskm>km.png`
       Returns:
        * a new `Cloud2R` object with only the points kept

       Note: the old script wrote the result into a netCDF file (float32 positions, integer times) that the
       next script read back. The input positions already come from such a file (or are rounded to float32
       in the same way by `BatchCloud2Rec()`), so writing/reading them again would not change any value:
       no extra rounding is needed here to get the same results as the old chain.
    '''
    # Number of valid points at each record, for information (same print as the old script):
    print('    *  start and End dates => '+epoch2clock(pCLD.vdate[0])+' -- '+epoch2clock(pCLD.vdate[-1]),
          ' | number of buoys =>',np.sum(pCLD.xmsk[:,0]), np.sum(pCLD.xmsk[:,1]))

    # The sub-sampling is only done at the 1st record: the following record just uses the same buoys:
    jr = 0
    print('\n *** Applying spatial sub-sampling with radius: '+str(round(rd_ss,2))+'km for record jr=',jr)
    NbPss, _, idxKeep = SubSampCloud( rd_ss, pCLD.xXY[:,:,jr] )
    print('     => '+str(NbPss)+' points kept out of '+str(pCLD.nP))

    # Figures of `coarsify_point_cloud.py` (with its default settings `iplot=1, idebug=0`): for each record,
    # map of the points kept. Same file names and same calls as in the old script; it passed the IDs of ALL the
    # points of the batch (`pvIDs=vIDs[:]`), kept as it was:
    if iplot>0:
        from os import makedirs
        from .plot import ShowBuoysMap
        creskm = str(reskm)
        fdir = './figs/coarsify/'+creskm+'km'
        makedirs( fdir, exist_ok=True )
        for jr in range(len(pCLD.vdate)):
            cfb = pCLD.cfname+'_rec%3.3i'%(jr)+'_rdss'+str(int(rd_ss))
            cfc = '_SS'+creskm+'km'
            kk = ShowBuoysMap( pCLD.vdate[jr], pCLD.xGC[idxKeep,0,jr], pCLD.xGC[idxKeep,1,jr], pvIDs=pCLD.vIDs[:],
                               cfig=fdir+'/00_PROJ_'+cfb+cfc+'.png', cnmfig=None, ms=5, ralpha=0.5,
                               lShowDate=True, zoom=1, title=None )

    # New cloud made of the points kept only (copies, so that the input cloud is not changed):
    return Cloud2R( vdate=pCLD.vdate.copy(), vIDs=pCLD.vIDs[idxKeep].copy(),
                    xGC=pCLD.xGC[idxKeep,:,:].copy(), xXY=pCLD.xXY[idxKeep,:,:].copy(),
                    xmsk=pCLD.xmsk[idxKeep,:].copy(), xtim=pCLD.xtim[idxKeep,:].copy(),
                    origin=pCLD.origin, cbatch=pCLD.cbatch, cfname=pCLD.cfname )
