#!/usr/bin/env python3
# -*- Mode: Python; coding: utf-8; indent-tabs-mode: nil; tab-width: 4 -*-
#
##################################################################
##################################################################

from sys import exit
from os import path, mkdir, environ
import numpy as np
from re import split

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as colors
#


from .util import epoch2clock as e2c


#idebug = 0

col_obs =   'k'
col_red = '#873520'
col_blu = '#3475a3'
col_ylw = '#ffed00'



rndaxiskm = 500 ;

# Figure stuff:
l_show_IDs_fig = False  ; # annotate ID beside marker in plot...
color_top = 'w'

color_slope = '#27522D'


fig_type='png'
rDPI = 150
rzoom = 1.
vfig_size = [ 7.54, 7.2 ]
vsporg = [0., 0., 1., 1.]
col_bg = '#041a4d'


msPoints = 2  ; # size  of markers for points aka vertices...
clPoints = 'w' ; # color   "                  "
clPNames = 'w' ; # color for city/point annotations

vorig  = [ 'RGPS',   'SI3-BBM',  'SI3-default',  'unknown1', 'unknown2' ]
vcolor = [ col_obs, col_blu, col_red, col_ylw, 'g' ]
vlstyl = [   '-'  ,   '-'  ,   '-'  ,  '--',   '-' ]
vlwdth = [ 11  ,   7    ,    7   ,    5   ,  5  ]
vlwdth = np.array(vlwdth)/2
#
vmrk   = ['o','s','*','s','d']
vmrksz = [  13  ,  12  ,  17  ,  12  ,  12  ]
vmrkfs = ['none','none','none','none','none']


def OriginNames():
    global vorig
    #
    corigin_nms = environ.get('ORIGIN_NMS')
    if corigin_nms:
        vn   = corigin_nms.split(',')
        vorig = vn[:]
        print('\n Updated origin strings after `OriginNames()` =>', vorig)
#
def GetOriginNames():
    #
    OriginNames()
    return vorig

        
def GetFigDotSuffix():
    ctmp = environ.get('FIG_SFX')
    if ctmp:
        figsfx = ctmp
        print('\n +++ Image type for figures will be: "'+figsfx+'" !\n')
    else:
        print('\n +++ Environment variable "FIG_SFX" not defines => falling back on "png" !\n')
        figsfx = 'png'    
    return '.'+figsfx

        

def FigInitStyle( fntzoom=1., color_top='k', l_getOriginNames=True ):
    #cfont_ttl
    global cfont_clbunit, cfont_clock, cfont_axis, cfont_ttl, cfont_mrkr, cfont_slope, cfont_mail, cfont_abc, cfont_uya, cfont_xlabel
    #
    if l_getOriginNames: OriginNames()
    #fntzoom_inv = 1.*fntzoom**0.5
    fntzoom_inv = fntzoom
    #
    params = { 'font.family':'Open Sans',
               'font.weight':    'normal',
               'font.size':       int(6.*fntzoom_inv),
               'legend.fontsize': int(6.*fntzoom_inv),
               'xtick.labelsize': int(6.5*fntzoom_inv),
               'ytick.labelsize': int(6.5*fntzoom_inv),
               'axes.labelsize':  int(6.5*fntzoom),
               'legend.framealpha': 1 }
    #
    mpl.rcParams.update(params)
    #
    cfont_clbunit   = { 'fontname':'Ubuntu Mono', 'fontweight':'normal', 'fontsize':int(7.5*fntzoom), 'color':color_top }
    cfont_clock = { 'fontname':'Ubuntu Mono', 'fontweight':'normal', 'fontsize':int(6.*fntzoom_inv), 'color':color_top }
    cfont_axis  = { 'fontname':'Open Sans', 'fontweight':'medium', 'fontsize':int(7.*fntzoom), 'color':color_top }
    cfont_ttl   = { 'fontname':'Open Sans', 'fontweight':'medium', 'fontsize':int(9.*fntzoom), 'color':color_top }
    cfont_mrkr  = { 'fontname':'Open Sans', 'fontweight':'light', 'fontsize':int(6.*fntzoom), 'color':color_top }
    cfont_slope = { 'fontname':'Open Sans', 'fontweight':'medium', 'fontsize':int(5.*fntzoom), 'color':color_slope }
    cfont_mail  = { 'fontname':'Times New Roman', 'fontweight':'normal', 'fontstyle':'italic', 'fontsize':int(14.*fntzoom), 'color':'0.8'}
    cfont_abc   = { 'fontname':'Open Sans', 'fontweight':'semibold', 'fontsize':int(10*fntzoom), 'color':color_top }
    cfont_uya   = { 'fontname':'Open Sans', 'fontweight':'semibold', 'fontsize':int(7.*fntzoom), 'color':color_top }
    cfont_xlabel = { 'fontname':'Open Sans', 'fontweight':'medium', 'fontsize':int(5.*fntzoom), 'color':color_top }
    #
    return 0




def _SelectArcticProjExtent_( nameProj ):
    #
    if not nameProj in ['CentralArctic','SmallArctic','BigArctic','HudsonB']:
        print('ERROR [_SelectArcticProjExtent_()] unknown projection: '+nameProj+' !!!'); exit(0)
    #
    vfig_WH = [ 7.54, 7.2 ]
    #
    # Stereographice projections:
    if   nameProj=='BigArctic':
        NProj =  [ -60., 40., 122., 57.,    75.,  -12., 10., 'h', 'stere' ]  # Big Arctic + Northern Atlantic
        LocTtl = (0.6, 0.95)
        #
    elif nameProj=='CentralArctic':
        NProj =  [ -80., 68., 138.5, 62.,    90.,  -12., 10., 'h', 'stere' ]  # North Pole CentralArctic (zoom)
        LocTtl = (0.6, 0.95)
        #
    elif nameProj=='SmallArctic':
        NProj =  [ -90.7, 70.9, 149.3, 68.,    90.,  -12., 10., 'h', 'stere' ]  # North Pole CentralArctic (zoom)
        LocTtl = (0.025, 0.925)
        #
    elif nameProj=='HudsonB':
        NProj =  [ -93.5, 52., -74, 64.,   60.,  -85., 10., 'h', 'tmerc' ]  # North Pole CentralArctic (zoom)
        LocTtl = (0.3, 0.1)
        vfig_WH = [ 6., 7.2 ]
        #
    return LocTtl, NProj, np.array(vfig_WH)

def _AdjustMapArctic_( nameProj, projH ):
    '''
         * nameProj:  name of polar projection
         * projH: handle of the basemap projection
    '''
    if not nameProj in ['CentralArctic','SmallArctic','BigArctic','HudsonB']:
        print('ERROR [_AdjustMapArctic_()] unknown projection: '+nameProj+' !!!'); exit(0)
    #
    if nameProj == 'CentralArctic':
        projH.drawcoastlines(linewidth=0.5)
        projH.fillcontinents(color='grey') #, alpha=0)
        projH.drawmeridians(np.arange(-180,180,20), labels=[1,0,0,0], linewidth=0.3)
        projH.drawparallels(np.arange( 20, 90,5),  labels=[0,0,0,1], linewidth=0.3)
        #
    elif  nameProj == 'SmallArctic':
        projH.drawcoastlines(linewidth=0.5)
        projH.fillcontinents(color='grey') #, alpha=0)
        projH.drawmeridians(np.arange(-180,180,20), labels=[1,0,0,0], linewidth=0.3)
        projH.drawparallels(np.arange( 20, 90,5),  labels=[0,0,0,1], linewidth=0.3)
        #
    elif  nameProj == 'BigArctic':
        projH.drawcoastlines(linewidth=0.5)
        projH.fillcontinents(color='grey') #, alpha=0)
        projH.drawmeridians(np.arange(-180,180,20), labels=[1,0,0,0], linewidth=0.3)
        projH.drawparallels(np.arange( 20, 90,5),  labels=[0,0,0,1], linewidth=0.3)
        #
    elif  nameProj == 'HudsonB':
        projH.drawcoastlines(linewidth=0.5)
        projH.fillcontinents(color='grey') #, alpha=0)
        projH.drawmeridians(np.arange(-180,180,20), labels=[1,0,0,0], linewidth=0.3)
        projH.drawparallels(np.arange( 20, 90,5),  labels=[0,0,0,1], linewidth=0.3)
    





def roundAxisRange( pR, rndKM=None ):
    from math import floor,ceil
    if rndKM:
        zrnd = rndKM
    else:
        zrnd = rndaxiskm
    return [ floor(np.min(pR)/zrnd)*zrnd , ceil(np.max(pR)/zrnd)*zrnd ]

def _set_fig_axis_( pX, pY, rdr=0.05, zoom=1., rangeX=None, rangeY=None ):
    #  => we want to preserve aspect ratio!
    # Rounding axis boundaries at 100 km:
    lFrxy = False
    if rangeX and rangeY: lFrxy = ( len(rangeX)==2 and len(rangeY)==2 )
    if lFrxy:
        xA, xB = rangeX[0], rangeX[1]
        yA, yB = rangeY[0], rangeY[1]
    else:
        [xA, xB] = roundAxisRange(pX)
        [yA, yB] = roundAxisRange(pY)
    #
    Lx, Ly = xB-xA, yB-yA
    #dx, dy = rdr*(Lx)*1.5/zoom, rdr*(Ly)*1.5/zoom
    dx, dy = rdr*Lx, rdr*Ly
    vfig   = (10*zoom,10*Ly/Lx*zoom)
    if not lFrxy:
        xA, xB = xA-dx, xB+dx
        yA, yB = yA-dy, yB+dy
    #
    return (xA,xB), (yA,yB), (Lx,Ly), (dx,dy), vfig




def _figMap_( pt, pvlon, pvlat, BMProj, figWH=[7,7], cdate='', pvIDs=[], cfig='buoys_RGPS.png',
              ms=5, ralpha=0.5, caller='unknown', rzoom=1., title=None, title_loc=(10,10) ):
    '''
        IN:
            * pt     => the date as epoch/unix time (integer)
            * pvlon  => 1D array (Nb) of longitudes (float)
            * pvlat  => 1D array (Nb) of  latitudes (float)
            * BMProj => the BaseMap projection object
            * cdate  => string of current human-understandable date!
            * pvIDs  => (OPTIONAL) vector of length Nb of buoys IDs (integer)
    '''
    (Nb,) = np.shape(pvlon)
    #
    lIDs = ( np.shape(pvIDs)==(Nb,) )
    #
    # Number of remaining valid points:
    NbValid = 0
    if np.ma.isMaskedArray(pvlat):
        NbValid = pvlon.count()
    else:
        #NbValid = ( (pvlon>=-360.)and(pvlon<=360.) and (pvlat>=-90.)and(pvlat<=-90.) ).sum()
        zmsk = np.zeros(np.shape(pvlon),dtype='i1')
        zmsk[np.where( (pvlon>=-360.) & (pvlon<=360.) & (pvlat>=-90.) & (pvlat<=90.) )] = 1
        NbValid = zmsk.sum()
        del zmsk
    #
    #vfig_size = [ 7.54*rzoom, 7.2*rzoom ]
    # Figure size scaled by the zoom. `figWH` is converted to a float numpy array first: with the
    # default `figWH=[7,7]` (a list), `figWH*rzoom` repeated the list (integer zoom) or failed (float zoom):
    vfig_size = np.array(figWH, dtype=float)*rzoom
    
    fig = plt.figure(num=1, figsize=(vfig_size), dpi=None, facecolor=col_bg, edgecolor=col_bg)
    ax  = plt.axes(vsporg, facecolor=col_bg)

    x0,y0 = BMProj(pvlon[:],pvlat[:])
    #csct = plt.scatter(x0, y0, c=xFFs[:,jtt], cmap=pal_fld, norm=norm_fld, marker='.', s=ms*rzoom )
    csct = plt.scatter(x0, y0, marker='o', facecolors='w', edgecolors='none', alpha=ralpha, s=ms*rzoom ) ; # facecolors='none', edgecolors='r'

    # Add IDs figure right next to buoys (if pvIDs provided and not too many buoys!):
    if lIDs and Nb<=500:
        ctype = str(pvIDs.dtype) ; # type of pvIDs:
        lstr = ( ctype[0:2] == '<U' ) ; # does pvIDs contain strings ???
        #
        for ii in range(Nb):
            x0,y0 = BMProj(pvlon[ii],pvlat[ii])
            if lstr:
                ax.annotate(    pvIDs[ii] , xy=(x0,y0), xycoords='data', **cfont_mrkr)
            else:
                ax.annotate(str(pvIDs[ii]), xy=(x0,y0), xycoords='data', **cfont_mrkr)



    BMProj.drawcoastlines(linewidth=0.5)
    BMProj.fillcontinents(color='grey') #, alpha=0)
    #BMProj.drawlsmask(land_color='coral',ocean_color='aqua',lakes=True)
    #BMProj.drawmapboundary()
    BMProj.drawmeridians(np.arange(-180,180,20), labels=[0,0,0,1], linewidth=0.3)
    BMProj.drawparallels(np.arange( -90, 90,10), labels=[1,0,0,0], linewidth=0.3)

    if cdate != '':
        ax.annotate('Date: '+cdate, xy=(0.6, 0.925), xycoords='figure fraction', **cfont_clock)

    if NbValid:
        ax.annotate(' Nb. buoys = '+str(NbValid), xy=(0.02, 0.8), xycoords='figure fraction', **cfont_clock)

    if title:
        ax.annotate(title, xy=title_loc, xycoords='figure fraction', ha='center', **cfont_ttl)

    print('     ===> saving figure: '+cfig)
    plt.savefig(cfig, dpi=rDPI, orientation='portrait', transparent=False)
    plt.close(1)

    return 0


def ShowBuoysMap( pt, pvlon, pvlat, pvIDs=[], cfig='buoys_RGPS.png', nmproj='CentralArctic', cnmfig=None,
                  ms=5, ralpha=0.5, lShowDate=True, zoom=1., title=None ):
    '''
        IN:
            * pt    => the date as epoch/unix time (integer)
            * pvlon => 1D array (Nb) of longitudes (float)
            * pvlat => 1D array (Nb) of  latitudes (float)
            * pvIDs => (OPTIONAL) vector of length Nb of buoys IDs (integer)
    '''
    from mpl_toolkits.basemap import Basemap
    #
    (Nb,) = np.shape(pvlon)
    if np.shape(pvlat) != (Nb,):
        print('\n *** ERROR [ShowBuoysMap]: lon and lat vectors disagree in shape!'); exit(0)

    if not path.exists('./figs'): mkdir('./figs')

    ki = FigInitStyle( fntzoom=zoom , color_top='w' )

    LocTitle, NP, vfigWH = _SelectArcticProjExtent_( nmproj )
    PROJ = Basemap(llcrnrlon=NP[0], llcrnrlat=NP[1], urcrnrlon=NP[2], urcrnrlat=NP[3], \
                   resolution=NP[7], area_thresh=1000., projection=NP[8], \
                   lat_0=NP[4], lon_0=NP[5], epsg=None)

    if lShowDate:
        ct = e2c(pt)
    else:
        ct = ''

    if lShowDate:  print('\n *** [ShowBuoysMap] plotting for time = '+ct)
    if cnmfig:
        cfig = './figs/'+cnmfig+'_'+split('_',ct)[0]+'.png' ; #cfig = 'buoys_'+'%3.3i'%(jt+1)+'.'+fig_type #

    return _figMap_( pt, pvlon, pvlat, PROJ, figWH=vfigWH, cdate=ct, pvIDs=pvIDs, cfig=cfig, ms=ms,
                     ralpha=ralpha, caller='ShowBuoysMap', rzoom=zoom, title=title, title_loc=LocTitle )



def ShowBuoysMap_Trec( pvt, pvlon, pvlat, pvIDs=[], cnmfig='buoys_RGPS', nmproj='CentralArctic',
                       ms=5, ralpha=0.5, clock_res='s', NminPnts=100 ):
    '''
        IN:
            * pvt   => vector of length Nt containing the dates as epoch/unix time (integer)
            * pvlon => 2D array (Nt,Nb) of longitudes (float)
            * pvlat => 2D array (Nt,Nb) of  latitudes (float)
            * pvIDs => (OPTIONAL) vector of length Nb of buoys IDs (integer)
            *
            * NminPnts => if a record contains less points than this number we stop plotting!
    '''
    from mpl_toolkits.basemap import Basemap
    #
    (Nt,Nb) = np.shape(pvlon)
    if Nt != len(pvt):
        print('\n *** ERROR [ShowBuoysMap_Trec]: record length different for `pvt` and `coordinates`!',len(pvt),Nt)
        exit(0)

    if not path.exists('./figs'): mkdir('./figs')

    ki = FigInitStyle()

    LocTitle, NP, vfigWH = _SelectArcticProjExtent_( nmproj )
    PROJ = Basemap(llcrnrlon=NP[0], llcrnrlat=NP[1], urcrnrlon=NP[2], urcrnrlat=NP[3], \
                   resolution=NP[7], area_thresh=1000., projection=NP[8], \
                   lat_0=NP[4], lon_0=NP[5], epsg=None)

    Nt = len(pvt)

    kk = 0

    for jt in range(Nt):

        #  How many buoys alive at this record ?
        (idx,) = np.where( pvlat[jt,:] >= -90. ) ; # ( since `pvlat` should be masked with `-9999` values...)
        nPtsAlive = len(idx)

        if nPtsAlive >= NminPnts:

            ct = e2c(pvt[jt])

            cfig = './figs/'+cnmfig+'_'+split('_',ct)[0]+'.png' ; #cfig = 'buoys_'+'%3.3i'%(jt+1)+'.'+fig_type #

            if clock_res=='d':
                # Daily precision for clock on figure:
                ct = split('_',ct)[0]

            print('\n *** [ShowBuoysMap_Trec] plotting for time = '+ct)

            kk = kk + _figMap_( pvt[jt], pvlon[jt,:], pvlat[jt,:], PROJ, figWH=vfigWH, cdate=ct, pvIDs=pvIDs,
                                cfig=cfig, ms=ms, ralpha=ralpha, title_loc=LocTitle )
    #
    return kk



def plot_interp_series( iID, cname, vTs, vTt, vFs, vFt ):
    #
    # For debugging:
    # Overlay of original source F(t) series vFs(vTs)
    # and interpolated version vFt on vTt axis
    #
    import matplotlib.dates as mdates
    from datetime import datetime as dtm
    #
    cfig = 'debug_interp_'+cname+'_ID'+'%6.6i'%(iID)+'.'+fig_type
    fig = plt.figure(num=1, figsize=(12,5), dpi=None, facecolor='w', edgecolor='k')
    ax  = plt.axes([0.05, 0.13, 0.9, 0.8])
    #
    func = np.vectorize(dtm.utcfromtimestamp)
    ax.set_xlim( dtm.utcfromtimestamp(vTt[0,1]), dtm.utcfromtimestamp(vTt[-1,2]) )
    pl1 = plt.plot( mdates.date2num(func(vTs)), vFs, 'o-', color='#041a4d', linewidth=4., ms=10.)
    pl2 = plt.plot( mdates.date2num(func(vTt[:,0])), vFt, '*-', color='r'      , linewidth=1., ms=3)
    date_fmt = '%Y/%m/%d'
    date_formatter = mdates.DateFormatter(date_fmt)
    ax.xaxis.set_major_formatter(date_formatter)
    fig.autofmt_xdate()
    #
    print('     ===> saving figure: '+cfig)
    plt.savefig(cfig, dpi=rDPI, orientation='portrait', transparent=False)
    plt.close(1)






def ShowQuads( pQuads, cfig='mesh_quad_map.png', rangeX=None, rangeY=None ):
    '''
    '''
    
    (nbQ,n4,n2) = np.shape(pQuads)

    if [n4,n2] != [4,2]:
        print('\n *** ERROR ['+caller+'.ShowQuads()]: wrong shape for "pQuads"!'); exit(0)

    zoom = 1
    zrat = 1./zoom
    kk = FigInitStyle(fntzoom=zoom)
    rsz_annot  = 5*zoom**0.4

    #(nbP,) = np.shape(pX) ; # Number of points that defines all the triangles...

    #if lGeoCoor:
    #    # Geograhic coordinates (lon,lat)
    #    import cartopy.crs     as ccrs
    #    import cartopy.feature as cftr
    #    #
    #    ProjPC = ccrs.PlateCarree()
    #    #
    #    vfig = (10*zoom,10*zoom)
    #    if cProj=='NPS':
    #        Proj = ccrs.NorthPolarStereo()
    #    elif cProj=='PC':
    #        Proj = ProjPC
    #        vfig = (12*zoom,9*zoom)
    #    else:
    #        print('\n *** ERROR ['+caller+'.ShowQuads()]: Unknown projection "'+cProj+'"!'); exit(0)
    #    #
    #else:
    # Cartesian coordinates (x,y) in km...
    #(xA,xB), (yA,yB), (Lx,Ly), (dx,dy), vfig = _set_fig_axis_( pX, pY, zoom=zoom, rangeX=rangeX, rangeY=rangeY )


    vfig = (12*zoom,9*zoom)
    fig = plt.figure(num=1, figsize=vfig, facecolor='w')

    #if lGeoCoor:
    #    ax   = plt.axes([0.02, 0.02, 0.96, 0.96], projection=Proj, facecolor=col_bg)
    #    ax.set_extent([-180, 180, 65, 90], ProjPC) ; # Alwasy PlateCaree here !!!
    #    ax.add_feature(cftr.LAND, color='0.5', zorder=70)
    #    # Showing points:
    #    plt.plot( pX, pY, '.', ms=msPoints, color=clPoints, zorder=200, transform=ProjPC) ; #, alpha=0.5)  ; # Alwasy PlateCaree here !!!
    #else:
    #    ddx = dx*Ly/Lx
    #    ax  = plt.axes([1.25*ddx/Lx, 1.25*dy/Ly, (Lx-2*ddx)/Lx, (Ly-2*dy)/Ly], facecolor='0.75')
    #    plt.axis([ xA,xB , yA,yB ])
    #    # Showing points:
    #    plt.plot( pX, pY, '.', ms=msPoints, color=clPoints, zorder=200 )

    for jQ in range(nbQ):

        plt.fill( pQuads[jQ,:,0], pQuads[jQ,:,1], facecolor='0.5', edgecolor='k', linewidth=1. )

    print('     ===> saving figure: '+cfig)
    plt.savefig(cfig)
    plt.close(1)






    


def ShowTQMesh( pX, pY, cfig='mesh_quad_map.png', pnames=[], ppntIDs=[], qIDs=[], qnames=[], TriMesh=[],
                pX_Q=[], pY_Q=[], QuadMesh=[], lGeoCoor=True, zoom=1, cProj='NPS',
                rangeX=None, rangeY=None, lShowIDs=True ):
    '''
    ### Show points, triangle, and quad meshes on the map!
    ###
    ###  * lGeoCoor: True   => we expect degrees for `pX,pY` => geographic (lon,lat) coordinates !
    ###           False  => we expect km or m for `pX,pY` => cartesian coordinates !
    ###
    ###     Specify pX_Q & pY_Q when plotting QuadMesh when IDs are not those of the
    ###     traingle world!
    ###
    ###  * pnames:  (len=nP) name (string) for each point
    ###  * ppntIDs: (len=nP) ID (integer)  for each point
    '''
    zrat = 1./zoom
    kk = FigInitStyle(fntzoom=zoom)

    rsz_annot  = 5*zoom**0.4

    (nbP,) = np.shape(pX) ; # Number of points that defines all the triangles...

    if lGeoCoor:
        # Geograhic coordinates (lon,lat)
        import cartopy.crs     as ccrs
        import cartopy.feature as cftr
        #
        ProjPC = ccrs.PlateCarree()
        #
        vfig = (10*zoom,10*zoom)
        if cProj=='NPS':
            Proj = ccrs.NorthPolarStereo()
        elif cProj=='PC':
            Proj = ProjPC
            vfig = (12*zoom,9*zoom)
        else:
            print('\n *** ERROR ['+caller+'.ShowTQMesh()]: Unknown projection "'+cProj+'"!'); exit(0)
        #
    else:
        # Cartesian coordinates (x,y) in km...
        (xA,xB), (yA,yB), (Lx,Ly), (dx,dy), vfig = _set_fig_axis_( pX, pY, zoom=zoom, rangeX=rangeX, rangeY=rangeY )

    fig = plt.figure(num=1, figsize=vfig, facecolor='w')

    if lGeoCoor:
        ax   = plt.axes([0.02, 0.02, 0.96, 0.96], projection=Proj, facecolor=col_bg)
        ax.set_extent([-180, 180, 65, 90], ProjPC) ; # Alwasy PlateCaree here !!!
        ax.add_feature(cftr.LAND, color='0.5', zorder=70)
        # Showing points:
        plt.plot( pX, pY, '.', ms=int(msPoints*zoom), color=clPoints, zorder=200, transform=ProjPC) ; #, alpha=0.5)  ; # Alwasy PlateCaree here !!!
    else:
        ddx = dx*Ly/Lx
        ax  = plt.axes([1.25*ddx/Lx, 1.25*dy/Ly, (Lx-2*ddx)/Lx, (Ly-2*dy)/Ly], facecolor='0.75')
        plt.axis([ xA,xB , yA,yB ])
        # Showing points:
        plt.plot( pX, pY, '.', ms=int(msPoints*zoom), color=clPoints, zorder=200 )

    # Adding triangles:
    if len(TriMesh)>0:
        (nbT,_) = np.shape(TriMesh); # Number of triangles
        if lGeoCoor:
            plt.triplot(pX, pY, TriMesh, color=col_red, linestyle='-', lw=0.5*zoom, zorder=50, transform=ProjPC)
        else:
            plt.triplot(pX, pY, TriMesh, color=col_red, linestyle='-', lw=0.5*zoom, zorder=50)

        # Indicate triangle # in its center:
        if lShowIDs:
            for jT in range(nbT):
                vids  = TriMesh[jT,:] ; # the IDs of the 3 points that constitute our triangle
                rmLon, rmLat = np.mean( pX[vids] ), np.mean( pY[vids] ) ; # Lon,Lat at center of triangle
                ax.annotate(str(jT), (rmLon, rmLat), color=col_red, fontweight='normal', size=rsz_annot, zorder=60)

    # Adding quadrangles:
    if len(QuadMesh)>0:
        (nbQ,_) = np.shape(QuadMesh)

        for jQ in range(nbQ):
            vids = QuadMesh[jQ,:] ; # the 4 IDs of the 4 points defining this Quad
            if len(pX_Q)>0 and len(pY_Q)>0:
                vx, vy = pX_Q[vids], pY_Q[vids]
            else:
                vx, vy = pX[vids], pY[vids]
            vX, vY = np.concatenate([vx[:], vx[0:1]]), np.concatenate([vy[:],vy[0:1]])  ; # need to make an overlap to close the line
            plt.plot(vX,vY, col_blu, lw=0.7*zoom, zorder=100)
            # Fill the inside of the quad polygon. (Before, `plt.fill_between(vX, vY)` was used here: it fills
            # the area between the edges and the line y=0, so each quad made a long shaded strip, not a cell.)
            plt.fill(vx, vy, fc=col_blu, zorder=150, alpha=0.4)
            if lShowIDs and len(qIDs)>0:
                # Indicate quadrangle # in its center:
                rmLon, rmLat = np.mean( vx ), np.mean( vy ) ; # Lon,Lat at center of triangle
                ax.annotate(qIDs[jQ], (rmLon, rmLat), color='w', fontweight='bold', size=rsz_annot, zorder=160)
            if lShowIDs and len(qnames)>0:
                rmLon, rmLat = np.mean( vx ), np.mean( vy ) ; # Lon,Lat at center of triangle
                ax.annotate(qnames[jQ], (rmLon, rmLat), color='b', size=0.6*rsz_annot, zorder=165)

    if lShowIDs and len(pnames)>0:
        for jP in range(nbP):
            ax.annotate(pnames[jP], (pX[jP], pY[jP]), color=clPNames, fontweight='bold', size=rsz_annot, zorder=500)
    if lShowIDs and len(ppntIDs)>0:
        for jP in range(nbP):
            ax.annotate(str(ppntIDs[jP]), (pX[jP], pY[jP]), color='k', fontweight='bold', size=0.75*rsz_annot, zorder=520)

    print('     ===> saving figure: '+cfig)
    plt.savefig(cfig)
    plt.close(1)






def ShowDeformation( pX, pY, pF, cfig='deformation_map.png', cwhat='div', zoom=1,
                     pFmin=-1., pFmax=1., rangeX=None, rangeY=None, unit=None,
                     marker_size=None, title=None ):
    '''
    ### Show points, triangle, and quad meshes on the map!
    ###
    ###  * lGeoCoor: True   => we expect degrees for `pX,pY` => geographic (lon,lat) coordinates !
    ###           False  => we expect km or m for `pX,pY` => cartesian coordinates !
    ###
    ###     Specify pX_Q & pY_Q when plotting QuadMesh when IDs are not those of the
    ###     traingle world!
    '''
    zrat = 1./zoom
    kk = FigInitStyle(fntzoom=zoom)

    # Colormap:
    if   cwhat=='shr':
        cm = plt.cm.get_cmap('plasma_r')
    elif   cwhat=='tot':
        cm = plt.cm.get_cmap('viridis')
    elif   cwhat=='UMc':
        cm = plt.cm.get_cmap('plasma')
    else:
        cm = plt.cm.get_cmap('RdBu')
    cn = colors.Normalize(vmin=pFmin, vmax=pFmax, clip = False)

    # Cartesian coordinates (x,y)
    (xA,xB), (yA,yB), (Lx,Ly), (dx,dy), vfig = _set_fig_axis_( pX, pY, zoom=zoom, rangeX=rangeX, rangeY=rangeY )

    fig = plt.figure(num=1, figsize=vfig, facecolor='white')

    zix = 1.5*dx/Lx
    ziy = 1.5*dy/Ly
    if unit: ziy = 4.2*dy/Ly
    ax = plt.axes( [ zix, ziy, 1.-(dx/Lx+zix), 1.-(dy/Ly+ziy) ], facecolor='0.75')

    plt.axis([ xA,xB , yA,yB ])

    # Pixel size:
    if not marker_size:
        marker_size = 500.
        if rangeX and rangeY:
            rrm = int( max( abs(rangeX[1]-rangeX[0]) , abs(rangeY[1]-rangeY[0]) ) )
            marker_size = 1710000./rrm
    marker_size = marker_size*500./Ly

    # Showing points:
    plt.scatter( pX, pY, c=pF, s=marker_size, marker='s', cmap=cm, norm=cn )

    if title:
        ax.annotate(title, xy=(0.1, ziy+0.05), xycoords='figure fraction', **cfont_ttl) ; #ha='center'
    if unit:
        # => triggers the colorbar
        ax2 = plt.axes([0.1, ziy/2., 0.8, 0.02])
        clb = mpl.colorbar.ColorbarBase(ax=ax2, cmap=cm, norm=cn, orientation='horizontal', extend='both')
        clb.set_label(unit, **cfont_clbunit)

    plt.savefig(cfig)
    plt.close(1)
    return 0




def Plot1Mesh( pcoor_trg, Ys, Xs, isrc_msh, vnames=['P1','P2','P3','P4'], pcoor_cntr=(),
               fig_name='mesh.png', pcoor_extra=(-999.,-999.), label_extra=None ):
    '''
    isrc_msh: 2D integer array of shape (4,2)
    pcoor_cntr : (lat,lon) of T (or F) point at center of F-defined (or T-defined) cell
    wghts:    1D real array of shape (4,)
    pcoor_extra: just an extra point to show on the figure....
    '''
    (yT,xT)                             = pcoor_trg
    [ [j1,i1],[j2,i2],[j3,i3],[j4,i4] ] = isrc_msh[:,:]
    #
    fig = plt.figure(num = 1, figsize=[14,10], facecolor='w', edgecolor='k')
    ax = plt.axes([0.09, 0.07, 0.6, 0.9])

    plt.plot( [     xT    ], [     yT    ], marker='o', ms=15, color='k', label='target point' ) ; # target point !

    for i in range(4):
        [ja,ia] = isrc_msh[i,:]
        [jb,ib] = isrc_msh[(i+1)%4,:]
        # Lines to see the mesh:
        plt.plot( [ Xs[ja,ia],Xs[jb,ib] ], [ Ys[ja,ia],Ys[jb,ib] ], linestyle='-', color='k', marker=None, ms=10, label=None)
        # The point:
        plt.plot( [ Xs[ja,ia] ], [ Ys[ja,ia] ], marker='o', ms=10, label=vnames[i] )

    if len(pcoor_cntr)==2:
        (yC,xC) = pcoor_cntr
        plt.plot( [     xC    ], [     yC    ], marker='o', ms=10, color='k', label='center' ) ; # target point !

    if pcoor_extra!=(-999.,-999.):
        (yE,xE) = pcoor_extra
        plt.plot( [     xE    ], [     yE    ], marker='+', ms=20, color='0.5', label=label_extra ) ; # target point !

    ax.legend(loc='center left', bbox_to_anchor=(1.07, 0.5), fancybox=True)
    plt.savefig(fig_name, dpi=100, transparent=False)
    plt.close(1)








def PlotPDFdef( pbinb, pbinc, ppdf, Np=None, name='Divergence', cfig='PDF.png',
                xrng=None, title=None, period=None, dx=0.01 ):
    '''
      * pbinb: vector of the bounds of the bins (x-axis), size = nB+1
      * pbinc: vector of the center of the bins (x-axis), size = nB
      * ppdf:  the PDF, same size as `pbinc`, size = nB
    '''
    from math import ceil

    (nB,) = np.shape(ppdf)
    if len(pbinc) != nB:
        print('\n *** ERROR ['+caller+'/PlotPDFdef]: wrong size for `pbinc`!'); exit(0)
    if len(pbinb) != nB+1:
        print('\n *** ERROR ['+caller+'/PlotPDFdef]: wrong size for `pbinb`!'); exit(0)

    xmax = 0.1

    ki = FigInitStyle()

    fig = plt.figure( num = 1, figsize=(10,9), dpi=None )
    #
    ax = plt.axes([0.1, 0.085, 0.85, 0.85])
    #
    #ax.grid(color='k', linestyle='-', linewidth=0.2, zorder=0.1)
    #
    # Y-axis:
    #rinc = 1. ; # => dy of 0.01
    #ymax = ceil(rinc*np.max(ppdf))/rinc
    #plt.yticks( np.arange(0.,ymax+1./rinc,1./rinc) )
    #
    ymax = 180. ; rinc= 20.
    plt.yticks( np.arange(0.,ymax+rinc,rinc) )
    #
    ax.set_ylim(0.,ymax)
    #ax.set_ylim(0.,np.max(ppdf))
    ax.set_ylabel(r'PDF', **cfont_uya)
    #
    # X-axis:
    plt.xticks( np.arange(0., xmax+dx, dx) )
    ax.set_xlim( pbinb[0], xmax)
    #ax.set_xlim( 0., xmax)
    plt.xlabel(r''+name+' [day$^{-1}$]', color='k')
    #
    #if nx_subsamp>1:
    #    ax_lab = []
    #    locs, labels = plt.xticks()
    #    cpt = 0 # with ipct = 1: tick priting will start at y1+dt on x axis rather than y1
    #    for rr in locs:
    #        if cpt % nx_subsamp == 0:
    #            if rr%1.0 == 0.:
    #                cr = str(int(rr))  # it's something like 22.0, we want 22 !!!
    #            else:
    #                cr = str(round(rr,6))
    #            ax_lab.append(cr)
    #        else:
    #            ax_lab.append(' ')
    #        cpt = cpt + 1
    #    plt.xticks(locs,ax_lab)
    #    del ax_lab

    #plt.bar ( pbinc[:],  ppdf[:], width=pbinb[1:]-pbinb[:-1], color='0.6', edgecolor=None, linewidth=2, zorder=10 )
    #plt.step( pbinb[1:], ppdf[:],  color='k', linewidth=0.7, zorder=10) ; # the enveloppe
    plt.bar ( pbinc[:],  ppdf[:], width=pbinb[1:]-pbinb[:-1], color='0.6', edgecolor='k', linewidth=0.5, zorder=10 )

    if Np:
        ax.annotate('N = '+str(Np), xy=(0.72, 0.85), xycoords='figure fraction', **cfont_clock)
    #if wbin:
    #    ax.annotate('Bin width = '+str(wbin)+r' day$^{-1}$', xy=(0.62, 0.82), xycoords='figure fraction', **cfont_clock)
    if period:
        ax.annotate('Period = '+period, xy=(0.62, 0.79), xycoords='figure fraction', **cfont_clock)
    if title:
        ax.annotate(title, xy=(0.5, 0.95), xycoords='figure fraction', ha='center', **cfont_ttl)

    plt.savefig(cfig, dpi=100, orientation='portrait', transparent=False)
    plt.close(1)
    print(' * [PlotPDFdef()]: created figure '+cfig)
    return 0






def ShowDefQuad( pX4, pY4, pF, cfig='deformation_map.png', cwhat='div', zoom=1,
                 pFmin=-1., pFmax=1., rangeX=None, rangeY=None, unit=None, title=None ):
    '''
    ### Show points, triangle, and quad meshes on the map!
    ### => each quadrangle is filled with the appropriate color from colormap !!!
    ###
    ###
    ###  * pX4, pY4: for each quad the coordinates of the 4 vertices!
    ###
    ###  * lGeoCoor: True   => we expect degrees for `pX4,pY4` => geographic (lon,lat) coordinates !
    ###           False  => we expect km or m for `pX4,pY4` => cartesian coordinates !
    ###
    ###     Specify pX4_Q & pY4_Q when plotting QuadMesh when IDs are not those of the
    ###     traingle world!
    '''
    (nQ,) = np.shape(pF)
    if np.shape(pX4)!=(nQ,4) or np.shape(pY4)!=(nQ,4):
        print('\n *** ERROR [ShowDefQuad]: wrong shape for `pX4` or/and `pY4`!'); exit(0)

    kk = FigInitStyle(fntzoom=zoom)

    # Colormap:
    if   cwhat=='shr':
        cm = plt.cm.get_cmap('plasma_r')
    elif   cwhat=='tot':
        cm = plt.cm.get_cmap('viridis')
    elif   cwhat=='UMc':
        cm = plt.cm.get_cmap('plasma')
    else:
        cm = plt.cm.get_cmap('RdBu')
    cn = colors.Normalize(vmin=pFmin, vmax=pFmax, clip = False)

    # Cartesian coordinates (x,y)
    (xA,xB), (yA,yB), (Lx,Ly), (dx,dy), vfig = _set_fig_axis_( np.mean( pX4[:,:], axis=1 ), np.mean( pY4[:,:], axis=1 ),
                                                               zoom=zoom, rangeX=rangeX, rangeY=rangeY )

    fig = plt.figure(num=1, figsize=vfig, facecolor='white')

    zix = 1.5*dx/Lx
    ziy = 1.5*dy/Ly
    if unit: ziy = 4.2*dy/Ly
    ax = plt.axes( [ zix, ziy, 1.-(dx/Lx+zix), 1.-(dy/Ly+ziy) ], facecolor='0.75')

    plt.axis([ xA,xB , yA,yB ])

    for jQ in range(nQ):
        if not np.isnan(pF[jQ]):
            znorm = cn(pF[jQ])
            colrgb = cm(znorm)
            plt.fill( pX4[jQ,:], pY4[jQ,:], facecolor=colrgb, edgecolor=None, linewidth=0. )

    if title:
        ax.annotate(title, xy=(0.1, ziy+0.05), xycoords='figure fraction', **cfont_ttl) ; #ha='center'
    if unit:
        # => triggers the colorbar
        ax2 = plt.axes([0.1, ziy/2., 0.8, 0.02])
        clb = mpl.colorbar.ColorbarBase(ax=ax2, cmap=cm, norm=cn, orientation='horizontal', extend='both')
        clb.set_label(unit, **cfont_clbunit)

    print('     ===> saving figure: '+cfig)
    plt.savefig(cfig)
    plt.close(1)
    return 0




############################
def __AddColorBar__( field, pltH, pcm, pcn, fmin=0., fmax=1., df=None, paxes=[0.025, 0.85, 0.29, 0.018], cunit='???' ):
    #
    axCB = pltH.axes( paxes )
    
    if field=='div':
        cxtnd = 'both'
        if not df:
            df = 0.025
        else:
            df = 2.*df
    else:
        cxtnd = 'max'
        if not df: df = 0.01

    vcbt = np.round(np.arange(fmin,fmax+df,df),3)
    cb_labs = np.array( vcbt , dtype='U16')
    cb_labs[(cb_labs=='0.0')]  = '0'
    cb_labs[(cb_labs=='-0.0')] = '0'
    clb = mpl.colorbar.ColorbarBase(ax=axCB, ticks=vcbt, cmap=pcm, norm=pcn, orientation='horizontal', extend=cxtnd )
    clb.ax.set_xticklabels(cb_labs)
    clb.set_label(cunit, **cfont_clbunit)
    return 0


def ShowDefQuadGeoArctic( pX4, pY4, pF, cfig='deformation_map.png', nmproj='CentralArctic', cwhat='div', zoom=1,
                          pFmin=-1., pFmax=1., pdF=None, rangeX=None, rangeY=None, title=None, unit=r'days$^{-1}$',
                          idate=None, edgecolor=None ):
    '''
    ### Show points, triangle, and quad meshes on the map!
    ### => each quadrangle is filled with the appropriate color from colormap !!!
    ###
    ###
    ###  * pX4, pY4: for each quad the coordinates of the 4 vertices!
    ###
    ###  * lGeoCoor: True   => we expect degrees for `pX4,pY4` => geographic (lon,lat) coordinates !
    ###           False  => we expect km or m for `pX4,pY4` => cartesian coordinates !
    ###
    ###     Specify pX4_Q & pY4_Q when plotting QuadMesh when IDs are not those of the
    ###     traingle world!
    '''
    from mpl_toolkits.basemap import Basemap
    from .util import ConvertCartesianNPSkm2Geo
    #
    (nQ,) = np.shape(pF)
    if np.shape(pX4)!=(nQ,4) or np.shape(pY4)!=(nQ,4):
        print('\n *** ERROR [ShowDefQuadGeoArctic]: wrong shape for `pX4` or/and `pY4`!'); exit(0)

    kk = FigInitStyle(fntzoom=zoom)

    zlat, zlon = ConvertCartesianNPSkm2Geo( pY4, pX4 )

    # Colormap:
    if   cwhat=='shr':
        cm = plt.cm.get_cmap('viridis')
    elif   cwhat=='tot':
        #cm = plt.cm.get_cmap('inferno')
        #cm = plt.cm.get_cmap('cividis')
        cm = plt.cm.get_cmap('magma')
    elif   cwhat=='UMc':
        cm = plt.cm.get_cmap('plasma')
    else:
        cm = plt.cm.get_cmap('RdBu_r')
    cn = colors.Normalize(vmin=pFmin, vmax=pFmax, clip = False)

    LocTitle, NP, vfigWH = _SelectArcticProjExtent_( nmproj )

    PROJ = Basemap(llcrnrlon=NP[0], llcrnrlat=NP[1], urcrnrlon=NP[2], urcrnrlat=NP[3], \
                   resolution=NP[7], area_thresh=1000., projection=NP[8], \
                   lat_0=NP[4], lon_0=NP[5], epsg=None)

    fig = plt.figure(num=1, figsize=(vfigWH[0]*1.3,vfigWH[1]*1.3), dpi=None, facecolor=col_bg, edgecolor=col_bg)
    ax  = plt.axes(vsporg, facecolor='w')

    x0,y0 = PROJ(zlon,zlat)

    lw=0
    if edgecolor:
        lw=1
    
    for jQ in range(nQ):
        if not np.isnan(pF[jQ]):
            znorm = cn(pF[jQ])
            colrgb = cm(znorm)
            plt.fill( x0[jQ,:], y0[jQ,:], facecolor=colrgb, edgecolor=edgecolor, linewidth=lw )

    _AdjustMapArctic_( nmproj, PROJ )

    if title:
        ax.annotate(title, xy=LocTitle, xycoords='figure fraction', **cfont_ttl) ; #ha='center'
    if idate:
        ax.annotate(e2c(idate, precision='D'), xy=(LocTitle[0]+0.1,LocTitle[1]-0.03), xycoords='figure fraction', **cfont_clock) ; #ha='center'

    if unit:
        # => triggers the colorbar
        kc = __AddColorBar__( cwhat, plt, cm, cn, fmin=pFmin, fmax=pFmax, df=pdF, paxes=[0.025, 0.85, 0.29, 0.018], cunit=unit )

    ax.annotate('N. cells = '+str(nQ), xy=(LocTitle[0],LocTitle[1]-0.2), xycoords='figure fraction', **cfont_mrkr)
        
    print('     ===> saving figure: '+cfig)
    plt.savefig(cfig)
    plt.close(1)
    return 0


def ShowMultiDefQuadGeoArctic( p4X1, p4Y1, pF1, p4X2, p4Y2, pF2, p4X3, p4Y3, pF3, zoom=1,
                               cfig='deformation_map.png', nmproj='CentralArctic', cwhat='div',
                               pFmin=-1., pFmax=1., pdF=None, rangeX=None, rangeY=None, title1=None, unit=r'days$^{-1}$', idate=None,
                               title2=None, title3=None ):
    '''
    ### Show points, triangle, and quad meshes on the map!
    ### => each quadrangle is filled with the appropriate color from colormap !!!
    ###
    ###
    ###  * p4X1, p4Y1: for each quad the coordinates of the 4 vertices!
    ###
    ###  * lGeoCoor: True   => we expect degrees for `p4X1,p4Y1` => geographic (lon,lat) coordinates !
    ###           False  => we expect km or m for `p4X1,p4Y1` => cartesian coordinates !
    ###
    ###     Specify p4X1_Q & p4Y1_Q when plotting QuadMesh when IDs are not those of the
    ###     traingle world!
    '''
    from mpl_toolkits.basemap import Basemap
    from .util import ConvertCartesianNPSkm2Geo

    (nQ1,) = np.shape(pF1)
    if np.shape(p4X1)!=(nQ1,4) or np.shape(p4Y1)!=(nQ1,4):
        print('\n *** ERROR [ShowMultiDefQuadGeoArctic]: wrong shape for `p4X1` or/and `p4Y1`!'); exit(0)
    (nQ2,) = np.shape(pF2)
    if np.shape(p4X2)!=(nQ2,4) or np.shape(p4Y2)!=(nQ2,4):
        print('\n *** ERROR [ShowMultiDefQuadGeoArctic]: wrong shape for `p4X2` or/and `p4Y2`!'); exit(0)
    (nQ3,) = np.shape(pF3)
    if np.shape(p4X3)!=(nQ3,4) or np.shape(p4Y3)!=(nQ3,4):
        print('\n *** ERROR [ShowMultiDefQuadGeoArctic]: wrong shape for `p4X3` or/and `p4Y3`!'); exit(0)

    kk = FigInitStyle( fntzoom=2.5*zoom, l_getOriginNames=False )

    zlat1, zlon1 = ConvertCartesianNPSkm2Geo( p4Y1, p4X1 )
    zlat2, zlon2 = ConvertCartesianNPSkm2Geo( p4Y2, p4X2 )
    zlat3, zlon3 = ConvertCartesianNPSkm2Geo( p4Y3, p4X3 )

    # Colormap:

    cn = colors.Normalize(vmin=pFmin, vmax=pFmax, clip=False)

    cnm = ''
    if   cwhat=='div':
        cm = plt.cm.get_cmap('RdBu_r')
        cnm = 'Divergence'
    elif cwhat=='shr':
        #cm = plt.cm.get_cmap('plasma_r')
        cm = plt.cm.get_cmap('viridis')
        cn = colors.PowerNorm(gamma=0.6, vmin=pFmin, vmax=pFmax, clip=False) ; # gamma<1 => compresses high values
        cnm = 'Maximum shear'
    elif   cwhat=='tot':
        cm = plt.cm.get_cmap('magma')
        cn = colors.PowerNorm(gamma=0.7, vmin=pFmin, vmax=pFmax, clip=False) ; # gamma<1 => compresses high values
        cnm = 'Total deformation'
    elif   cwhat=='UMc':
        cm = plt.cm.get_cmap('plasma')
    else:
        cm = plt.cm.get_cmap('RdBu_r')        
    #    
    _, NP, _ = _SelectArcticProjExtent_( nmproj )

    PROJ = Basemap(llcrnrlon=NP[0], llcrnrlat=NP[1], urcrnrlon=NP[2], urcrnrlat=NP[3], \
                   resolution=NP[7], area_thresh=1000., projection=NP[8], \
                   lat_0=NP[4], lon_0=NP[5], epsg=None)

    LTtl = (0.5,1.02)
    
    fig = plt.figure(num=1, figsize=(zoom*18.5,zoom*7), dpi=None, facecolor='w', edgecolor='k')

    zyf = 0.12

    dxL, xw = 0.04, 0.288
    
    ax1  = plt.axes([dxL,zyf,xw,0.9], facecolor='w')
    x1,y1 = PROJ(zlon1,zlat1)
    for jQ in range(nQ1):
        if not np.isnan(pF1[jQ]):
            znorm = cn(pF1[jQ])
            colrgb = cm(znorm)
            plt.fill( x1[jQ,:], y1[jQ,:], facecolor=colrgb, edgecolor=None, linewidth=0. )
    _AdjustMapArctic_( nmproj, PROJ )
    if title1:
        ax1.annotate(title1, xy=LTtl, xycoords='axes fraction', ha='center', **cfont_ttl) ; #ha='center'
    
    ax2  = plt.axes([1./3.+dxL,zyf,xw,0.9], facecolor='w')
    x2,y2 = PROJ(zlon2,zlat2)
    for jQ in range(nQ2):
        if not np.isnan(pF2[jQ]):
            znorm = cn(pF2[jQ])
            colrgb = cm(znorm)
            plt.fill( x2[jQ,:], y2[jQ,:], facecolor=colrgb, edgecolor=None, linewidth=0. )
    _AdjustMapArctic_( nmproj, PROJ )
    if title2:
        ax2.annotate(title2, xy=LTtl, xycoords='axes fraction', ha='center', **cfont_ttl) ; #ha='center'

    ax3  = plt.axes([2./3.+dxL,zyf,xw,0.9], facecolor='w')
    x3,y3 = PROJ(zlon3,zlat3)
    for jQ in range(nQ3):
        if not np.isnan(pF3[jQ]):
            znorm = cn(pF3[jQ])
            colrgb = cm(znorm)
            plt.fill( x3[jQ,:], y3[jQ,:], facecolor=colrgb, edgecolor=None, linewidth=0. )
    _AdjustMapArctic_( nmproj, PROJ )
    if title3:
        ax3.annotate(title3, xy=LTtl, xycoords='axes fraction', ha='center', **cfont_ttl) ; #ha='center'

    if unit:
        # => triggers the colorbar
        kc = __AddColorBar__( cwhat, plt, cm, cn, fmin=pFmin, fmax=pFmax, df=pdF, paxes=[0.15, 0.095, 0.7, 0.03], cunit=r''+cnm+' ['+unit+']' )

    ax1.annotate('a)', xy=(0.01, 0.925), xycoords='axes fraction', **cfont_abc)
    ax2.annotate('b)', xy=(0.01, 0.925), xycoords='axes fraction', **cfont_abc)
    ax3.annotate('c)', xy=(0.01, 0.925), xycoords='axes fraction', **cfont_abc)
    
    print('     ===> saving figure: '+cfig)
    plt.savefig(cfig, dpi=200)
    plt.close(1)
    return 0

###################################################################



def CleanTailPDF( pbins, pPDF ):
    # Work on a copy, so that the caller's array is not overwritten with -9 below
    # (`.copy()` keeps a masked array as a masked array):
    pPDF = pPDF.copy()
    # Find when the PDF starts to become sloppy:
    (idxTst,) = np.where( (pbins>0.05) & (pPDF>0.) ) ; # only looking at the tail...
    vpdf = pPDF[idxTst]
    vtst = vpdf[1:] - vpdf[:-1] ; # cut will be where this vector is >0 !
    if np.any(vtst > 0.):
        [idxFU,] = np.where(vtst > 0.)
        zPDF_FU = pPDF[idxTst[idxFU[0] + 1]]
        [idxFU,] = np.where(pPDF==zPDF_FU)
        pPDF[idxFU[0]:] = -9.
        pPDF = np.ma.masked_where( pPDF<-1., pPDF )
    #
    return pPDF


def IdxPercentilePDF( pbinb, ppdf, xp=90 ):
    zperc_jk_old = -1.
    jk = 0
    lfound = False
    while not lfound:
        jk+=1
        zperc_jk = 1. - np.sum( ppdf[jk:]*(pbinb[jk+1:]-pbinb[jk:-1]) )
        #print(' jk, zperc_jk = ',jk, zperc_jk)
        lfound = (zperc_jk_old<xp/100. and zperc_jk>=xp/100.)
        zperc_jk_old = zperc_jk
    #print(' *** jk = ',jk)
    return jk


def _linear_fit_loglog_( px, py,  pbins_bnd=[], from_prcntl=None, to_prcntl=None ):
    from scipy.optimize import curve_fit
    #
    Np = len(py)
    # Window of points used for the fit: from index `jp1` to index `jlast`, both INCLUDED,
    # and both counted in the full `px,py` arrays. By default all points are used
    # (before, the last point was always left out because of the `[jp1:jp2]` slice):
    jp1   = 0
    jlast = Np-1
    (nbb,) = np.shape(pbins_bnd)
    if (from_prcntl or to_prcntl) and nbb==Np+1:
        if from_prcntl: jp1 = IdxPercentilePDF( pbins_bnd, py, xp=from_prcntl )
        # Same meaning as before for the upper percentile: the last point used is the one just
        # before the index returned by `IdxPercentilePDF`:
        if to_prcntl:   jlast = IdxPercentilePDF( pbins_bnd, py, xp=to_prcntl ) - 1
        print('&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&')
        print('LOLO: 1st and last:', py[jp1], py[jlast])
        print('&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&')
    #
    # Select the window FIRST (indices of the full arrays), THEN keep only the points with y>0
    # (needed for the log). Before, the y>0 filter was applied first, so `jp1,jp2` (indices of the
    # full arrays) pointed to other points than wanted as soon as a point before them was removed.
    # Masked points (masked arrays) are also removed:
    zxw = np.ma.getdata( px[jp1:jlast+1] )
    zyw = py[jp1:jlast+1]
    lok = np.ma.filled( zyw>0., False )
    zx  = np.asarray( zxw )[lok]
    zy  = np.asarray( np.ma.getdata(zyw) )[lok]
    #
    zx = np.log(zx)
    zy = np.log(zy)
    #
    # Define the linear function:
    def _line_(x, a, b):
        return a*x + b
    # Perform the curve fitting
    zcoeffs, _ = curve_fit(_line_, zx, zy)
    #
    if nbb==Np+1:
        # Return the x values of the first and last points of the fit window (same window as used above):
        return zcoeffs, px[jp1], px[jlast]
    else:
        return zcoeffs



def LogPDFdef( pbinb, pbinc, ppdf1, Np=None, name='Divergence', cfig='PDF.png', reskm=10, pfigsize=(10.,10.), paxes=[], 
               title=None, period=None, origin=None, lShowSlope=False, lAddHovm=False, mode='rgps',
               ltalk=True, letter=None,
               ppdf2=[], Np2=None, origin2=None,
               ppdf3=[], Np3=None, origin3=None,
               ppdf4=[], Np4=None, origin4=None,
               plinew=[], plinec=[], plinem=[], plinems=[] ):
    '''
      * pbinb: vector of the bounds of the bins (x-axis), size = nB+1
      * pbinc: vector of the center of the bins (x-axis), size = nB
      * ppdf1:  the PDF, same size as `pbinc`, size = nB
    '''
    from math import ceil
    from mojito import config as cfg
    
    (nB,) = np.shape(ppdf1)
    if len(pbinc) != nB:
        print('\n *** ERROR ['+caller+'/LogPDFdef]: wrong size for `pbinc`!'); exit(0)
    if len(pbinb) != nB+1:
        print('\n *** ERROR ['+caller+'/LogPDFdef]: wrong size for `pbinb`!'); exit(0)

    rycut_tiny =1.e-8 ; # mask probability values (Y-axis) below this limit for non-RGPS data!!!

    if lShowSlope:
        vA, vB = np.zeros(5), np.zeros(5)
        # (pbinc>0.04) & (pbinc<0.501)
        #zscl1, zscl2 = 0.04, 0.501 ; # scale range to extrac

    # Work on copies of the PDFs: below, small values and the tail are overwritten (-9999, -9) before
    # being masked. Before, this was done in the caller's own arrays, which damaged its data (for example
    # a `PlotPDFdef()` call made after this function lost the tail of the PDF).
    # `subok=True` keeps masked arrays as masked arrays:
    ppdf1 = np.array( ppdf1, copy=True, subok=True )
    ppdf2 = np.array( ppdf2, copy=True, subok=True )
    ppdf3 = np.array( ppdf3, copy=True, subok=True )
    ppdf4 = np.array( ppdf4, copy=True, subok=True )

    l_comp2 = (  np.shape(ppdf2)==(nB,) )
    l_comp3 = ( l_comp2 and np.shape(ppdf3)==(nB,) )
    l_comp4 = ( l_comp2 and l_comp3 and np.shape(ppdf4)==(nB,) )

    print('WARNING [LogPDFdef]: setup for nominal resolution of '+str(reskm)+' km !!!')
    
    k2 = cfg.updateConfig4Scale( reskm, mode=mode, ltalk=ltalk )
            
    # For figure axes:
    xlog_min, xlog_max = cfg.rc_def_min_pdf, cfg.rc_def_max_pdf+0.1
    ylog_min, ylog_max = 0.5e-3, 3.5e2

    if mode=='idealized':
        rxlabs = [ 0.001, 0.01, 0.1, 0.5, 1.0]
        cxlabs = ['0.001', '0.01', '0.1', '0.5', '1' ]
    else:
        rxlabs = [ 0.001, 0.01, 0.1, 0.5]
        cxlabs = ['0.001', '0.01', '0.1', '0.5']
        
    #lmask_tiny, lmask_tiny2, lmask_tiny3, lmask_tiny4 = (origin!='RGPS'), (origin2!='RGPS'), (origin3!='RGPS'), (origin4!='RGPS')
    lmask_tiny, lmask_tiny2, lmask_tiny3, lmask_tiny4 = True, True, True, True

    if reskm>30 and reskm<70:
        ylog_min = 3.e-2
        rxlabs = [0.005, 0.01, 0.025, 0.05, 0.1, 0.2]
        cxlabs = ['0.005', '0.01', '0.025', '0.05', '0.1', '0.2']
        rycut_tiny =3.e-2
    if reskm>=70 and reskm<120:
        ylog_min = 5.e-2
        rxlabs = [0.005, 0.01, 0.025, 0.05, 0.1]
        cxlabs = ['0.005', '0.01', '0.025', '0.05', '0.1']
        rycut_tiny =0.5e-1
    elif reskm>=120 and reskm<240:
        ylog_min = 1.e-1
        rxlabs = [0.005, 0.01, 0.025, 0.05, 0.1]
        cxlabs = ['0.005', '0.01', '0.025', '0.05', '0.1']
        rycut_tiny =1.e-1
    elif reskm>=240 and reskm<480:
        ylog_min = 0.8e-1
        rxlabs = [0.005, 0.01, 0.025, 0.05, 0.1]
        cxlabs = ['0.005', '0.01', '0.025', '0.05', '0.1']
        rycut_tiny =0.7e-1
    elif reskm>=480 and reskm<700:
        ylog_min = 0.8
        rxlabs = [0.005, 0.01, 0.025, 0.05, 0.1]
        cxlabs = ['0.005', '0.01', '0.025', '0.05', '0.1']
        rycut_tiny =0.7

    # (Removed here: `if reskm>30:` followed by an assignment of 3 values to the 4 `lmask_tiny*` flags,
    #  which crashed with a `ValueError` for every scale > 30 km. The 4 flags are already all set to
    #  `True` above, so the line had no other effect.)

    ki = FigInitStyle( fntzoom=4. )


    #zz  = np.array(pfigsize)
    #zfs = (zz[0],zz[1])
    zfs = pfigsize
    zx0, zex = 0.13, 0.85
    zdy, zey, y_ttl = 0, 0.83, 0.95
    if lAddHovm:
        hfig = 12.5
        zfs = (10.,hfig)
        zdy, zey, y_ttl = 0.18, zey*10./hfig, 0.965
        cxlabs_hm = ['', '', '', '']
    
    fig = plt.figure( num = 1, figsize=zfs, dpi=None )

    if len(paxes) == 4:
        y_ttl = 0.92
        ax = plt.axes(paxes)
    else:
        ax = plt.axes([zx0, 0.105+zdy, zex, zey])

    if lmask_tiny:
        ppdf1[np.where(ppdf1<rycut_tiny)] = -9999.
        ppdf1 = np.ma.masked_where( ppdf1<rycut_tiny, ppdf1 )
    ppdf1 = CleanTailPDF( pbinc, ppdf1 )


    
    clbl = origin
    if Np and origin:
        clbl = origin+' (N = '+str(Np)+')'


    No = 1
    
    jo = 0
    clab = vorig[jo]
    
    if lShowSlope:
        zfrom_perc = 98
        zto_perc   = 99.99
        #if name=='Total Deformation':
        #    zto_perc = 99.85
        #elif name=='Convergence':
        #    zto_perc = 99.995
        
        [vA[jo],vB[jo]], xprc1, xprc2 = _linear_fit_loglog_( pbinc, ppdf1,  pbins_bnd=pbinb, from_prcntl=zfrom_perc, to_prcntl=zto_perc )
        #
        print('LOLO: xprc1, xprc2 =', xprc1, xprc2)
        idxK = np.where( (pbinc>=xprc1) & (pbinc<=xprc2) )
        clab += ' (s='+str(round(vA[jo],2))+')' ; #lulu
    #
    
    # Overiding if needed:
    vlinecolor = vcolor
    vlinewidth = vlwdth
    vlinemarkr = vmrk
    vlinemarkrs = vmrksz
    if len(plinew) > 0:
        vlinewidth = np.array(plinew)
    if len(plinec) > 0:
        vlinecolor = np.array(plinec)
    if len(plinem) > 0:
        vlinemarkr = np.array(plinem)
    if len(plinems) > 0:
        vlinemarkrs = np.array(plinems)
    #print('LOLO: vlinewidth =',vlinewidth)
    #print('LOLO: vlinecolor =',vlinecolor)
    #print('LOLO: vlinemarkr =',vlinemarkr)
    #print('LOLO: vlinemarkr =',vlinemarkrs)
    #exit(0)    
    #
    plt.loglog(pbinc[:], ppdf1[:], vlinemarkr[jo], markersize=vlinemarkrs[jo], linestyle=vlstyl[jo],
               linewidth=vlinewidth[jo], fillstyle=vmrkfs[jo], color=vlinecolor[jo], label=clab, zorder=5)


    if l_comp2:
        No = 2
        jo = 1
        #clbl = origin2
        if Np2 and origin2:
            origin2 = str.replace( str.replace( origin2, 'NEMO-','') , '_NANUK4', '')
            clbl = origin2+' (N = '+str(Np2)+')'
        if lmask_tiny2:
            ppdf2[np.where(ppdf2<rycut_tiny)] = -9999.
            ppdf2 = np.ma.masked_where( ppdf2<rycut_tiny, ppdf2 )
        ppdf2 = CleanTailPDF( pbinc, ppdf2 )
        #
        plt.loglog(pbinc[:], ppdf2[:], vlinemarkr[jo], markersize=vlinemarkrs[jo], linestyle=vlstyl[jo],
                   linewidth=vlinewidth[jo], fillstyle=vmrkfs[jo], color=vlinecolor[jo], label=vorig[jo], zorder=10)
        if lShowSlope:
            #[vA[jo],vB[jo]], jperc = _linear_fit_loglog_(pbinc, ppdf2,  pbins_bnd=pbinb, from_prcntl=zfrom_perc)            
            [vA[jo],vB[jo]] = _linear_fit_loglog_(pbinc[idxK], ppdf2[idxK])
            
    if l_comp3:
        No = 3
        jo=2
        clbl = origin3
        if Np3 and origin3:
            origin3 = str.replace( str.replace( origin3, 'NEMO-','') , '_NANUK4', '')
            clbl = origin3+' (N = '+str(Np3)+')'
        if lmask_tiny3:
            ppdf3[np.where(ppdf3<rycut_tiny)] = -9999.
            ppdf3 = np.ma.masked_where( ppdf3<rycut_tiny, ppdf3 )
        ppdf3 = CleanTailPDF( pbinc, ppdf3 )
        #
        plt.loglog(pbinc[:], ppdf3[:], vlinemarkr[jo], markersize=vlinemarkrs[jo], linestyle=vlstyl[jo],
                   linewidth=vlinewidth[jo], fillstyle=vmrkfs[jo], color=vlinecolor[jo], label=vorig[jo], zorder=10)
        if lShowSlope:
            #[vA[jo],vB[jo]], jperc = _linear_fit_loglog_(pbinc, ppdf3,  pbins_bnd=pbinb, from_prcntl=zfrom_perc)
            [vA[jo],vB[jo]] = _linear_fit_loglog_(pbinc[idxK], ppdf3[idxK])

    if l_comp4:
        No = 4
        jo=3
        clbl = origin4
        if Np4 and origin4:
            origin4 = str.replace( str.replace( origin4, 'NEMO-','') , '_NANUK4', '')
            clbl = origin4+' (N = '+str(Np4)+')'
        if lmask_tiny4:
            ppdf4[np.where(ppdf4<rycut_tiny)] = -9999.
            ppdf4 = np.ma.masked_where( ppdf4<rycut_tiny, ppdf4 )
        ppdf4 = CleanTailPDF( pbinc, ppdf4 )
        #
        plt.loglog(pbinc[:], ppdf4[:], vlinemarkr[jo], markersize=vlinemarkrs[jo], linestyle=vlstyl[jo],
                   linewidth=vlinewidth[jo], fillstyle=vmrkfs[jo], color=vlinecolor[jo], label=vorig[jo], zorder=10)
        if lShowSlope:
            #[vA[jo],vB[jo]], jperc = _linear_fit_loglog_(pbinc, ppdf4,  pbins_bnd=pbinb, from_prcntl=zfrom_perc)
            [vA[jo],vB[jo]] = _linear_fit_loglog_(pbinc[idxK], ppdf4[idxK])

        
    if lShowSlope:
        # Fit power-law to points:
        jo = 0
        #plt.loglog( pbinc[idxK], np.exp(vA[jo]*np.log(pbinc[idxK]))*np.exp(vB[jo]) *5., '-', linestyle='-',
        #    0.95        linewidth=2., color='0.5', zorder=5) ;#, label=r'y = x$^{'+str(round(vA[jo],2))+'}$'
        #
        #0.14266264108122328 0.003
        zmin,zmax = 0.1,0.8
        zB_ao = 5.
        if name=='Divergence': zB_ao = 10.
        idxK = np.where( (pbinc>=zmin) & (pbinc<=zmax) )
        vy = np.exp(-3.*np.log(pbinc[idxK]))*np.exp(vB[jo]) *zB_ao
        plt.loglog( pbinc[idxK], vy, '-', linestyle='-',
                    linewidth=2., color=color_slope, zorder=5)
        ax.annotate('s = -3', xy=(np.mean(pbinc[idxK]), np.mean(vy)), xycoords='data', ha='center', **cfont_slope)

    ax.legend(loc='lower left', fancybox=True) ; # , bbox_to_anchor=(1.07, 0.5)


    # X-axis:
    plt.xlabel(r'[day$^{-1}$]', **cfont_xlabel )
    ax.set_xlim(xlog_min, xlog_max)
    ax.set_xticks(rxlabs)
    ax.set_xticklabels(cxlabs)
    ax.tick_params(axis='x',which='major', length=6., width=2.)
    ax.tick_params(axis='x',which='minor', length=4., width=1.5)

    # Y-axis:
    plt.ylabel('PDF', **cfont_uya)
    ax.set_ylim(ylog_min, ylog_max)
    #ax.tick_params(axis='y',which='both', length=3.5, width=1.5)

    ax.grid(color='0.7', linestyle='-', which='minor', linewidth=0.2, zorder=0.1)
    ax.grid(color='0.7', linestyle='-', which='major', linewidth=0.4, zorder=0.1)

    if Np and not (l_comp2 or l_comp3 or l_comp4):
        ax.annotate('N = '+str(Np), xy=(0.72, 0.85), xycoords='figure fraction', **cfont_clock)
    if period:
        ax.annotate('Period = '+period, xy=(0.5, 0.85), xycoords='figure fraction', **cfont_clock)
    if title:
        ax.annotate(title, xy=(0.5, y_ttl), xycoords='figure fraction', ha='center', **cfont_ttl)

    if split(r'\.',cfig)[-1] == 'svg':
        cltr = ''
        if name=='Shear':
            cltr = 'a)'
        elif name=='Divergence':
            cltr = 'b)'
        elif name=='Convergence':
            cltr = 'c)'
        elif name=='Total Deformation':
            cltr = 'd)'
        ax.annotate(cltr, xy=(0.03, y_ttl-0.003), xycoords='figure fraction', **cfont_abc)

        
    if lShowSlope:
        print('\n###############################################################')
        print(' *** Slopes for '+name+':')
        for jo in range(No):
            print('    * '+vorig[jo]+' =', round(vA[jo],2))
        print('###############################################################\n')


    if lAddHovm:
        if not (l_comp3 or l_comp4):
            print('\n *** ERROR ['+caller+'/LogPDFdef]: we need at least 3 PDFs to do the job!'); exit(0)
        if l_comp3 and (not l_comp4): nPP=3
        if l_comp4: nPP=4
        
        (Np,) = np.shape(ppdf1)
        XHVMLR = np.zeros((nPP-1,Np))
        xmask  = np.ones( (nPP-1,Np), dtype='int')
        XHVMLR[0,:] = np.log10(ppdf2[:]) - np.log10(ppdf1[:])
        XHVMLR[1,:] = np.log10(ppdf3[:]) - np.log10(ppdf1[:])
        if l_comp4:
            XHVMLR[2,:] = np.log10(ppdf4[:]) - np.log10(ppdf1[:])
        axh = plt.axes([zx0, 0.12, zex, 0.08], facecolor='0.4')
    
        cm = plt.cm.get_cmap('RdBu')

        #zhmin,zhmax = np.min(XHVMLR[:,:]) , np.max(XHVMLR[1,:])
        #zmax = max(np.abs(zhmin),np.abs(zhmax))
        #print('LOLO: min max XHVMLR:',zhmin,zhmax,zmax)
        zmax = 1.5
        cn = colors.Normalize(vmin=-zmax, vmax=zmax, clip = False)

        idxm = np.where( (ppdf1.data<-9000.) | (ppdf2.data<-9000.) )
        xmask[0,idxm] = 0
        idxm = np.where( (ppdf1.data<-9000.) | (ppdf3.data<-9000.) )
        xmask[1,idxm] = 0
        if l_comp4:
            idxm = np.where( (ppdf1.data<-9000.) | (ppdf4.data<-9000.) )
            xmask[2,idxm] = 0

        
        XHVMLR = np.ma.masked_where( xmask==0, XHVMLR )

        
        vx  = pbinc
    
        # Y-axis
        vy  = np.array([1,2]) - 0.5        
        if l_comp4:
            vy  = np.array([1,2,3]) - 0.5
        axh.set_ylim(0,nPP-1)
            
        plt.yticks( np.arange(nPP-1)+0.5 )
        #
        cabv = str(vorig[1])
        cblw = str(vorig[2])
        cabv = str.replace(cabv,'SI3-','')
        cblw = str.replace(cblw,'SI3-','')
        
        axh.set_yticklabels([cblw,cabv], **cfont_xlabel)
        if l_comp4:
            axh.set_yticklabels([cblw,cabv,str(vorig[1])], **cfont_xlabel)
            
        plt.pcolormesh( vx, vy[:], XHVMLR[::-1], cmap=cm, norm=cn );#, edgecolors='k')
    
        plt.axhline(1, color='0.5')
        
        axh.set_xscale('log')
        
        axh.set_xlim(xlog_min, xlog_max)

        axh.xaxis.tick_top()
        axh.tick_params(axis='x',which='major', length=6., width=2.)
        axh.tick_params(axis='x',which='minor', length=4., width=1.5)

        axh.set_xticks(rxlabs)
        axh.set_xticklabels(cxlabs_hm)

        # Colorbar:
        vtcks = np.arange(-zmax,zmax+0.5,0.5)
        axh2 = plt.axes([0.2, 0.07, 0.72, 0.015])
        clb = mpl.colorbar.ColorbarBase(ticks=vtcks, ax=axh2, cmap=cm, norm=cn, orientation='horizontal', extend='both')
        clb.set_label('Log deviation from RGPS PDF', **cfont_xlabel)
        #clb.set_label('Log deviation from "Material" PDF', **cfont_xlabel) ; #lulu
        vna = []
        for zc in vtcks:
            cc = str(zc)
            if zc%1.==0: cc = str(int(zc))
            vna.append(cc)
        clb.ax.set_xticklabels(vna, **cfont_xlabel)
        

    if letter:
        from climporn import fig_style_mov as fsm
        #kk = fsm( fontR, clr_top=fa.color_top, clr_top_cb=fa.color_top_cb )
        kk = fsm( 2.438 )
        ax.annotate(letter+')', xy=(0.025, 0.93), xycoords='figure fraction', **fsm.cfont_letter )
    #lulu
        
    plt.savefig(cfig, dpi=100, orientation='portrait', transparent=False)
    plt.close(1)
    print(' * [LogPDFdef()]: created figure '+cfig)
        
    return 0


#vlwdth
#vcolor
#vmrk
#vmrksz


def HovmlrPDF( pbinb, pbinc, ppdf1, Np=None, name='Divergence', cfig='PDF.png', reskm=10,
               title=None, period=None, origin=None, lShowSlope=False,
               ppdf2=[], Np2=None, origin2=None,
               ppdf3=[], Np3=None, origin3=None,
               ppdf4=[], Np4=None, origin4=None ):
    '''
      * pbinb: vector of the bounds of the bins (x-axis), size = nB+1
      * pbinc: vector of the center of the bins (x-axis), size = nB
      * ppdf1:  the PDF, same size as `pbinc`, size = nB
    '''
    from math import ceil
    from mojito import config as cfg
    
    (nB,) = np.shape(ppdf1)
    if len(pbinc) != nB:
        print('\n *** ERROR ['+caller+'/HovmlrPDF]: wrong size for `pbinc`!'); exit(0)
    if len(pbinb) != nB+1:
        print('\n *** ERROR ['+caller+'/HovmlrPDF]: wrong size for `pbinb`!'); exit(0)

    rycut_tiny =1.e-8 ; # mask probability values (Y-axis) below this limit for non-RGPS data!!!

    if lShowSlope:
        vA, vB = np.zeros(5), np.zeros(5)
        # (pbinc>0.04) & (pbinc<0.501)
        #zscl1, zscl2 = 0.04, 0.501 ; # scale range to extrac
    
    l_comp2 = (  np.shape(ppdf2)==(nB,) )
    l_comp3 = ( l_comp2 and np.shape(ppdf3)==(nB,) )
    l_comp4 = ( l_comp2 and l_comp3 and np.shape(ppdf4)==(nB,) )

    if not l_comp3 or l_comp4:
        print('\n *** ERROR ['+caller+'/HovmlrPDF]: we need 3 PDFs to do the job!'); exit(0)
    print('WARNING [HovmlrPDF]: setup for nominal resolution of '+str(reskm)+' km !!!')

    No = 3
    if l_comp4: No = 4

    
    k2 = cfg.updateConfig4Scale( reskm, mode='rgps' )
            
    # For figure axes:
    xlog_min, xlog_max = cfg.rc_def_min_pdf, cfg.rc_def_max_pdf+0.1
    ylog_min, ylog_max = 0.5e-3, 3.5e2
        
    rxlabs = [ 0.001, 0.01, 0.1, 0.5]
    cxlabs = ['0.001', '0.01', '0.1', '0.5']
        
    lmask_tiny = True


    if lmask_tiny:
        ppdf1 = np.ma.masked_where( ppdf1<rycut_tiny, ppdf1 )
        ppdf2 = np.ma.masked_where( ppdf2<rycut_tiny, ppdf2 )
        ppdf3 = np.ma.masked_where( ppdf3<rycut_tiny, ppdf3 )
        
    ppdf1 = CleanTailPDF( pbinc, ppdf1 )
    ppdf2 = CleanTailPDF( pbinc, ppdf2 )
    ppdf3 = CleanTailPDF( pbinc, ppdf3 )

    (Np,) = np.shape(ppdf1)
    print('LOLO shape:', np.shape(ppdf1), np.shape(ppdf3), np.shape(ppdf3))
    print('LOLO ppdf1:', ppdf1[:])
    print('LOLO ppdf2:', ppdf2[:])
    print('LOLO ppdf3:', ppdf3[:])
    
    XHVMLR = np.zeros((2,Np))
    XHVMLR[0,:] = np.log10(ppdf2[:]) - np.log10(ppdf1[:])
    XHVMLR[1,:] = np.log10(ppdf3[:]) - np.log10(ppdf1[:])
    
    print(XHVMLR)


    ki = FigInitStyle( fntzoom=4. )

    fig = plt.figure( num = 1, figsize=(10*5/3,5), dpi=None )
    ax = plt.axes([0.12, 0.5, 0.83, 0.4])

    cm = plt.cm.get_cmap('RdBu')
    cn = colors.Normalize(vmin=-2., vmax=2., clip = False)
    #cn = colors.LogNorm(vmin=1.e-9, vmax=10., clip = False)
    

    print('LOLO: pbinc =',pbinc)

    vx  = pbinc

    # Y-axis
    vy  = np.array([1,2]) - 0.5
    ax.set_ylim(0,2)
    plt.yticks( np.array([0,1])+0.5 )
    ax.set_yticklabels([str(vorig[1]),str(vorig[2])])

    
    #X,Y = np.meshgrid(vx,vy)
    #plt.pcolormesh( X, Y, XHVMLR, cmap=cm, norm=cn );#, edgecolors='k')
    plt.pcolormesh( vx, vy, XHVMLR, cmap=cm, norm=cn );#, edgecolors='k')

    plt.axhline(1, color='0.5')
    
    ax.set_xscale('log')
    
    ax.set_xlim(xlog_min, xlog_max)
    ax.set_xticks(rxlabs)
    ax.set_xticklabels(cxlabs)
    plt.xlabel(r'[day$^{-1}$]', color='k')
    
    # Name of experiments as Y-axis:

        
    #ax.grid(color='0.5', linestyle='-', which='minor', linewidth=0.2, zorder=0.1)
    #ax.grid(color='0.5', linestyle='-', which='major', linewidth=0.4, zorder=0.1)

    ax2 = plt.axes([0.2, 0.2, 0.6, 0.05])
    clb = mpl.colorbar.ColorbarBase(ax=ax2, cmap=cm, norm=cn, orientation='horizontal', extend='both')
    clb.set_label('Deviation', **cfont_clbunit)

    
    plt.savefig(cfig, dpi=100, orientation='portrait', transparent=False)
    plt.close(1)
    print(' * [HovmlrPDF()]: created figure '+cfig)

    return 0


#=================================
 


def _power_law_fit_(x, y):
    from scipy.optimize import curve_fit
    #
    # Define the power law function
    def _power_law_(x, a, b):
        return a * np.power(x, b)
    #
    # Perform the curve fitting
    zcoeffs, _ = curve_fit(_power_law_, x, y)
    #
    # Extract the fitted parameters
    # zcoeffs == [zA, zExp]
    #
    return zcoeffs


def _quadratic_fit_(x, y):
    from scipy.optimize import curve_fit
    #
    # Define the power law function
    def _parabole_(x, a, b, c):
        return a*x**2 + b*x + c
    #
    # Perform the curve fitting
    zcoeffs, _ = curve_fit(_parabole_, x, y)
    #
    return zcoeffs



def plotScalingDef( pscales, pF, pcOrig, what='Mean', name='Total Deformation',
                    cfig='Scaling.png', lAddPowerLawFit=False ):
    '''
    '''
    #    
    xlog_min, xlog_max = 7.5 , 800.
    if   what=='Mean':
        ylog_min,ylog_max =  6.e-3, 0.2e-1
    elif what=='Variance':
        ylog_min,ylog_max =  5.e-5, 5.e-3
    elif what=='Skewness':
        ylog_min,ylog_max =  5.e-7, 1.e-3

    rxlabs = [ 10, 20, 40, 80, 100, 200, 300, 500, 800 ]
    cxlabs = np.array(rxlabs,dtype='U4')

    (Ns,No) = np.shape(pscales)
    if np.shape(pcOrig) != (No,):
        print('ERROR [plotScalingDef]: wrong shape for `pcOrig` or `pscales` !',np.shape(pcOrig),np.shape(pscales)); exit(0)
    if np.shape(pF) != (Ns,No):
        print('ERROR [plotScalingDef]: wrong shape for `pF` !'); exit(0)

    ki = FigInitStyle( fntzoom=3 )
    
    fig = plt.figure( num = 1, figsize=(10,9), dpi=None )
    ax = plt.axes([0.11, 0.085, 0.85, 0.85])

    for jo in range(No):
        plt.loglog( pscales[:,jo], pF[:,jo],
                    vmrk[jo], markersize=vmrksz[jo], fillstyle=vmrkfs[jo], markeredgewidth=2,
                    linestyle=vlstyl[jo], linewidth=vlwdth[jo],
                    color=vcolor[jo], label=vorig[jo], zorder=5 )

    # Fit power-law to points:
    if lAddPowerLawFit:
        jo = 0
        zvx = np.array( [ 2.**k for k in range(3,11) ] )
        (idxKeep,) = np.where(pscales[:,jo]<300)
        [zA,zB] = _linear_fit_loglog_(pscales[idxKeep,jo], pF[idxKeep,jo])    
        
        plt.loglog( zvx, np.exp(zA*np.log(zvx))*np.exp(zB), vlstyl[jo], linewidth=2,
                    color='#F5BD3B', label=r'l$^{'+str(round(zB,2))+'}$', zorder=5 )
        #                    markersize=0, fillstyle=vmrkfs[jo],        
        
    #X-axis:
    plt.xlabel('Spatial scale [km]')
    ax.set_xlim(xlog_min, xlog_max)
    ax.set_xticks(rxlabs)
    ax.set_xticklabels(cxlabs)
    # Y-axis:
    plt.ylabel(r'Total Deformation Rate [day$^{-1}$]', **cfont_uya)
    ax.set_ylim(ylog_min, ylog_max)
    #
    #ax.grid(color='0.5', linestyle='-', which='minor', linewidth=0.2, zorder=0.1)
    #ax.grid(color='0.5', linestyle='-', which='major', linewidth=0.4, zorder=0.1)
    ax.legend(loc='lower left', fancybox=True) ; # , bbox_to_anchor=(1.07, 0.5)
    ax.annotate(what, xy=(0.5, 0.95), xycoords='figure fraction', ha='center', **cfont_ttl)
    #
    plt.savefig(cfig, dpi=100, orientation='portrait', transparent=False)
    plt.close(1)
    print(' * [plotScalingDef()]: created figure '+cfig)
    return 0






#lili:paper:
def plot3ScalingDef( pscales, pMQ, pcOrig, pXQ=[], pXS=[], name='Total Deformation', lAddPowerLawFit=False,
                     lAddNumberPoints=False, cfig='Scaling.png', lOnlyObs=False, lShowScat=True, Naxis=None ):
    '''
        According to Fiffure's taste...
    '''
    xlog_min, xlog_max = 7.5 , 1.e3
    ylog_min,ylog_max  =  0.5e-6, 0.3e-1
    #
    #rxlabs = [ 10, 20, 40, 80, 100, 200, 300, 500, 800 ]
    #cxlabs = np.array(rxlabs,dtype='U4')
        
    (Ns,No) = np.shape(pscales)
    if np.shape(pcOrig) != (No,):
        print('ERROR [plot3ScalingDef]: wrong shape for `pcOrig` or `pscales` !',np.shape(pcOrig),np.shape(pscales)); exit(0)
    if np.shape(pMQ) != (Ns,No,3):
        print('ERROR [plot3ScalingDef]: wrong shape for `pMQ` !',np.shape(pMQ)); exit(0)

    lAddCloud = ( lShowScat and len(np.shape(pXQ))==4 and len(np.shape(pXS))==3 )

    if lAddCloud:
        (Nm,n1,n2,n3) = np.shape(pXQ)
        if (n1,n2,n3) != (Ns,No,3):
            print('ERROR [plot3ScalingDef]: wrong shape for `pXQ` !',np.shape(pXQ)); exit(0)
        (Nm,n1,n2) = np.shape(pXS)
        if (n1,n2,n3) != (Ns,No,3):
            print('ERROR [plot3ScalingDef]: wrong shape for `pXS` !',np.shape(pXS)); exit(0)


    # Add power-law to points:
    if lAddPowerLawFit:
        zAB = np.zeros((2,No,3)) ; # 2 coeffs, `No` origins, 3 moments
        for jo in range(No):
            for jq in range(3):
                (idxKeep,) = np.where(pscales[:,jo]<600)
                zAB[:,jo,jq] = _linear_fit_loglog_(pscales[idxKeep,jo], pMQ[idxKeep,jo,jq])


    # Number of valid points for each scale and origin, used for the labels on the figures.
    # It can only be computed when the point cloud `pXQ` is given with the expected 4D shape;
    # before, this loop always ran and crashed when `pXQ` was not given (default `[]`).
    # `np.ma.getdata()` works for both plain and masked arrays (`.data` only works for masked arrays):
    lHaveXQ = ( len(np.shape(pXQ))==4 and np.shape(pXQ)[1:]==(Ns,No,3) )
    vNbPoints = np.zeros((Ns,No), dtype=int)
    if lHaveXQ:
        for js in range(Ns):
            for jo in range(No):
                (idxOk,) = np.where(np.ma.getdata(pXQ[:,js,jo,0])>0)
                vNbPoints[js,jo] = len(idxOk)

        
    ki = FigInitStyle( fntzoom=3 )

    fig = plt.figure( num = 1, figsize=(7,12), dpi=None )
    ax = plt.axes([0.157, 0.065, 0.81, 0.93])

    if lOnlyObs: No=1

    for jo in range(No):
        zlw, cxtralab = vlwdth[jo], ''
        if lAddPowerLawFit:
            zlw = 0             # 
            cxtralab=' ('+str(round(zAB[0,jo,0],2))+', '+str(round(zAB[0,jo,1],2))+', '+str(round(zAB[0,jo,2],2))+')'
        plt.loglog( pscales[:,jo], pMQ[:,jo,0], vmrk[jo], markersize=vmrksz[jo], fillstyle=vmrkfs[jo], markeredgewidth=2,
                    color=vcolor[jo], label=None, zorder=5 )
        plt.loglog( pscales[:,jo], pMQ[:,jo,1], vmrk[jo], markersize=vmrksz[jo], fillstyle=vmrkfs[jo], markeredgewidth=2,
                    color=vcolor[jo], label=vorig[jo], zorder=5 )
        plt.loglog( pscales[:,jo], pMQ[:,jo,2], vmrk[jo], markersize=vmrksz[jo], fillstyle=vmrkfs[jo], markeredgewidth=2,
                    color=vcolor[jo], label=None, zorder=5 )
        
    # Add power-law to points:
    if lAddPowerLawFit:
        for jo in range(No):
            for jq in range(3):
                [zA,zB] = zAB[:,jo,jq]
                plt.loglog( pscales[:,jo], np.exp(zA*np.log(pscales[:,jo]))*np.exp(zB), vlstyl[jo],
                            linewidth=vlwdth[jo], color=vcolor[jo], label=None, zorder=5 )
        
    #X-axis:
    plt.xlabel('Spatial scale [km]')
    ax.set_xlim(xlog_min, xlog_max)
    #ax.set_xticks(rxlabs)
    #ax.set_xticklabels(cxlabs)
    #
    # Y-axis:
    plt.ylabel(r'Total Deformation Rate [day$^{-1}$]', **cfont_uya)
    ax.set_ylim(ylog_min, ylog_max)
    #
    #ax.grid(color='0.5', linestyle='-', which='minor', linewidth=0.2, zorder=0.1)
    #ax.grid(color='0.5', linestyle='-', which='major', linewidth=0.4, zorder=0.1)
    #
    ax.legend(loc='lower left', fancybox=True) ; # , bbox_to_anchor=(1.07, 0.5)
    ax.annotate('q=1', xy=(610, 0.015), xycoords='data', ha='left', **cfont_clbunit)
    ax.annotate('q=2', xy=(610, 2.5e-4), xycoords='data', ha='left', **cfont_clbunit)
    ax.annotate('q=3', xy=(610, 4.5e-6),  xycoords='data', ha='left', **cfont_clbunit)
    #
    # Point-count labels: only when the counts could be computed (`pXQ` given):
    if lAddNumberPoints and lHaveXQ:
        for js in range(Ns):
            for jo in range(No):
                cflabN  = { 'fontname':'Open Sans', 'fontweight':'medium', 'fontsize':14, 'color':vcolor[jo] }
                ax.annotate( str(vNbPoints[js,jo]), xy=(pscales[js,0],(1.+jo*0.3)*0.08*ylog_max), ha='center', xycoords='data', **cflabN )
    #
    plt.savefig(cfig, dpi=100, orientation='portrait', transparent=False)
    plt.close(1)
    print(' * [plot3ScalingDef()]: created figure '+cfig)


    
    # **********************************
    # Same figure With cloud of points *
    # **********************************
    cfig = str.replace(cfig,'total','mean')
    cfig_cld = str.replace(cfig,'svg','png')
    ylog_min, ylog_max = 0.5e-5,1.
    fig = plt.figure( num = 1, figsize=(8,12), dpi=None )
    ax = plt.axes([0.12, 0.07, 0.85, 0.9])

    for jo in range(No):
        plt.loglog( pscales[:,jo], pMQ[:,jo,0], 'o', markersize=vmrksz[jo], fillstyle=vmrkfs[jo], markeredgewidth=2,
                    linestyle=vlstyl[jo], linewidth=vlwdth[jo],
                    color=vcolor[jo], label=None, zorder=50 )

    #X-axis:
    plt.xlabel('Spatial scale [km]')
    ax.set_xlim(xlog_min, xlog_max)
    # Y-axis:
    plt.ylabel(r'Total Deformation Rate [day$^{-1}$]', **cfont_uya)
    ax.set_ylim(ylog_min, ylog_max)
    #
    #ax.legend(loc='lower left', fancybox=True) ; # , bbox_to_anchor=(1.07, 0.5)
    #
    if lAddCloud:
        if Naxis:
            jo = Naxis
            plt.loglog( pXS[:,:,jo], pXQ[:,:,jo,0], 'o', markersize=1, linestyle='none', fillstyle=vmrkfs[jo],
                        color=vcolor[jo], label=None, alpha=0.25, zorder=5 )
        else:
            for jo in range(No):
                plt.loglog( pXS[:,:,jo], pXQ[:,:,jo,0], 'o', markersize=1, linestyle='none', fillstyle=vmrkfs[jo],
                            color=vcolor[jo], label=None, alpha=0.25, zorder=5 )

    # Point-count labels at the bottom of the cloud figure: only when the counts could be computed (`pXQ` given):
    if lHaveXQ:
        for js in range(Ns):
            for jo in range(No):
                cflabN  = { 'fontname':'Open Sans', 'fontweight':'medium', 'fontsize':14, 'color':vcolor[jo] }
                ax.annotate( str(vNbPoints[js,jo]) , xy=(pscales[js,0],(1.-jo*0.2)*1.5*ylog_min), ha='center', xycoords='data', **cflabN )
    #
    plt.savefig(cfig_cld, dpi=300, orientation='portrait', transparent=False)
    plt.close(1)
    print(' * [plot3ScalingDef()]: created figure '+cfig_cld)



    # ********************
    # Structure function *
    # ********************
    if lAddPowerLawFit:
        cfig = str.replace(cfig,'SCALING_mean','StructureFunction')
        cfig_str = str.replace(cfig,'_dt0','')

        fig = plt.figure( num = 1, figsize=(8,8), dpi=None )
        ax = plt.axes([0.13, 0.09, 0.84, 0.88])

        zx = np.arange(0,4.,1.)
        #zx = np.arange(1,4.,1.)

        l_ignore_0=False
        
        for jo in range(No):
            zy = -1. * np.concatenate([[0],zAB[0,jo,:]])
            if l_ignore_0:
                [zA,zB,zC] = _quadratic_fit_(zx[1:], zy[1:])
            else:
                [zA,zB,zC] = _quadratic_fit_(zx[:], zy[:])
            zzx = np.arange(0,4.,0.001)
            #            
            zy = np.ma.masked_where( zy<=0., zy )
            #
            clbl = vorig[jo]
            plt.plot( zx, zy, vmrk[jo], label=clbl, color=vcolor[jo], linewidth=vlwdth[jo],
                      markersize=vmrksz[jo], fillstyle=vmrkfs[jo], markeredgewidth=2)
            #
            cs='~+~'
            if zB<0.:cs='~-~'
            plt.plot( zzx, zA*zzx*zzx+zB*zzx+zC, '-', label=r'$'+str(round(zA,2))+r'\,q^2'+cs+str(round(abs(zB),3))+r'\,q$',
                      color=vcolor[jo], linewidth=vlwdth[jo] )

        ax.grid(color='0.5', linestyle='-', which='major', linewidth=0.4, zorder=0.1)
        #X-axis:
        plt.xlabel('Moment order (q)')
        ax.set_xlim(-0.1,3.1)
        # Y-axis:
        plt.ylabel(r'$\beta(q)$', **cfont_uya)
        ax.set_ylim(-0.1, 1.75)
        #
        ax.legend(loc='upper left', fancybox=True) ; # , bbox_to_anchor=(1.07, 0.5)
        
        plt.savefig(cfig_str, dpi=100, orientation='portrait', transparent=False)
        plt.close(1)
        print(' * [plot3ScalingDef()]: created figure '+cfig_str)


    # Summary of the slopes:
    if lAddPowerLawFit:
        print('\n\n\n##############################################')
        print(      '################ Slopes Summary ##############')
        for jq in range(3):
            print(' **** q =',jq+1,':') # 
            for jo in range(No):
                print(' * '+vorig[jo]+' => a =',zAB[0,jo,jq]) # 
            print('~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~')
        print('##############################################\n')

        
    return 0






def PlotP90Series( vt1,V1, vt2=[],V2=[], vt3=[],V3=[], field=None, dt_days=3, whatP='90',
                   figname='fig_series_P90.png', y_range=(0.,0.1), x_range=None, dy=0.01, letter='' ):
    '''
        * vt1: time array as Epoch Unix time 
    '''
    import matplotlib.dates as mdates
    from datetime import datetime as dtm
    (nT1,) = np.shape(vt1)

    if np.shape(V1) != (nT1,):
        print('ERROR: `V1` and `vt1` do not agree in shape!'); exit(0)

    ldo2 = ( np.shape(V2)!=(0,) and np.shape(vt2)==np.shape(V2) )
    ldo3 = ( np.shape(V3)!=(0,) and np.shape(vt3)==np.shape(V3) )

    if ldo3 and not ldo2:
        print('ERROR: `ldo3 and not ldo2` !!!'); exit(0)
    
    if x_range:
        (xmin,xmax) = x_range
    else:
        (xmin,xmax) = (np.min(vt1), np.max(vt1))
        
    vdate1 = np.array([ e2c(dt) for dt in vt1 ], dtype='U19')    
    VX1    = np.array([dtm.strptime(d, "%Y-%m-%d_%H:%M:%S").date() for d in vdate1])
    
    # Construt the generic time axis for the figure => PRETTY MUCH USELESS!!!!
    dt_sec = dt_days*24*3600
    vtg = np.arange(xmin,xmax+dt_sec,dt_sec)
    vdg = np.array([ e2c(vtg[jt], precision='D') for jt in range(len(vtg)) ], dtype='U10')    
    VX  = [dtm.strptime(d, "%Y-%m-%d").date() for d in vdg]
    
    if ldo2:
        (nT2,) = np.shape(vt2)
        vdate2 = np.array([ e2c(vt2[jt], precision='D') for jt in range(nT2) ], dtype='U10')    
        VX2 = [dtm.strptime(d, "%Y-%m-%d").date() for d in vdate2]
        
    if ldo3:
        (nT3,) = np.shape(vt3)
        vdate3 = np.array([ e2c(vt3[jt], precision='D') for jt in range(nT3) ], dtype='U10')    
        VX3 = [dtm.strptime(d, "%Y-%m-%d").date() for d in vdate3]


    # Stat analysis:
    lStat = (ldo3 and field=='total')
    if lStat:
        from scipy.stats import pearsonr
        #
        (nt1,), (nt2,), (nt3,) = np.shape(VX1), np.shape(VX2), np.shape(VX3)
        nt = np.min([nt1,nt2,nt3])
        if np.any([nt1,nt2,nt3]-nt != [0,0,0]):
            if nt2!=nt3:
                print('\n *** ERROR [PlotP90Series]: nt2!=nt3!'); exit(0)
            if nt1>nt2:
                print('\n *** ERROR [PlotP90Series]: nt1>nt2!'); exit(0)
        _,ind2keep,_ = np.intersect1d(VX2, VX1, return_indices=True)        
        #
        for jt in range(nt):
            jtn = ind2keep[jt]
            if VX2[jtn] != VX1[jt] or VX3[jtn] != VX1[jt]:
                print('\n *** ERROR [PlotP90Series]: `VX2[jtn] != VX1[jt] or VX3[jtn] != VX1[jt]` !'); exit(0)
        #
        Z1, Z2, Z3 = V1[:], V2[ind2keep], V3[ind2keep]
        iprec = 3
        zbias,zrmse,zcorr,zpval = np.zeros(3), np.zeros(3), np.zeros(3), np.zeros(3)
        #
        zd = Z2[:]-Z1[:]
        zbias[1] = round( np.sum(zd[:])/float(nt)  ,iprec)
        zrmse[1] = round( np.sqrt( np.sum(zd[:]*zd[:])/float(nt) ) ,iprec)
        (zcorr[1],zpval[1]) = pearsonr(Z2,Z1)
        #
        zd = Z3[:]-Z1[:]
        zbias[2] = round( np.sum(zd[:])/float(nt)  ,iprec)        
        zrmse[2] = round( np.sqrt( np.sum(zd[:]*zd[:])/float(nt) ) ,iprec)
        (zcorr[2],zpval[2]) = pearsonr(Z3,Z1)
        #        
        del Z1, Z2, Z3
        
    kk = FigInitStyle( fntzoom=3. )
        
    fig = plt.figure(num = 1, figsize=(16,8.75), facecolor='w', edgecolor='k')
    ax  = plt.axes([0.082, 0.18, 0.91, 0.78])

    # Date ticks stuff:
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m-%d'))
    plt.xticks(rotation=60)
    ax.xaxis.set_major_locator(mdates.AutoDateLocator())
    
    plt.plot(    VX1, V1, vmrk[0]+'-', color=vcolor[0], linewidth=vlwdth[0], markersize=vmrksz[0], fillstyle=vmrkfs[0], markeredgewidth=2,
                 label=vorig[0], zorder=10)
    if ldo2:
        #cxt=''
        #if lStat: cxt=' (B = '+str(zbias[1])+', E = '+str(zrmse[1])+r', $\rho=$ '+str(round(zcorr[1],2))+')'
        plt.plot(VX2, V2, vmrk[1]+'-', color=vcolor[1], linewidth=vlwdth[1], markersize=vmrksz[1], fillstyle=vmrkfs[1], markeredgewidth=2,
                 label=vorig[1], zorder=10)
    if ldo3:
        #cxt=''
        #if lStat: cxt=' (B = '+str(zbias[2])+', E = '+str(zrmse[2])+r', $\rho=$ '+str(round(zcorr[2],2))+')'        
        plt.plot(VX3, V3, vmrk[2]+'-', color=vcolor[2], linewidth=vlwdth[2], markersize=vmrksz[2], fillstyle=vmrkfs[2], markeredgewidth=2,
                 label=vorig[2], zorder=10)

    (ymin,ymax) = y_range

    plt.yticks( np.arange(ymin, ymax+dy, dy) )
    ax.set_ylim(ymin,ymax)

    if field:
        plt.ylabel(r'P'+whatP+': '+field+' deformation rate [days$^{-1}$]', **cfont_uya )
    ax.grid(color='0.5', linestyle='-', linewidth=0.3)
    plt.legend(loc='upper right', ncol=1, shadow=True, fancybox=True)

    if letter:
        ax.annotate(letter+')', xy=(0.005, 0.94), xycoords='figure fraction', **cfont_abc)
    
    print(' *** Saving figure',figname)
    plt.savefig( figname )
    plt.close(1)

    # Summary of the statistics:
    if lStat:
        print('\n\n\n%###############################################')
        print(      '%######## Stat Summary for P'+whatP+' of '+field+' #######')
        print(      '%###############################################')
        for jo in range(1,3):
            print('% **** ',vorig[jo],':') # 
            print('% * Bias, RMSE, Correlation, P-val = ',zbias[jo],zrmse[jo],round(zcorr[jo],3),zpval[jo])            
            print('%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~')
        print('%##############################################\n')


            
    return 0




def PlotCloud( ki, xdate, xdef, field=None, dt_days=3,
               figname='fig_series_P90.png', y_range=(0.,0.1), x_range=None, dy=0.01, zoom=1 ):
    '''
        * 
    '''
    import matplotlib.dates as mdates
    from datetime import datetime as dtm

    if np.shape(xdate) != np.shape(xdef):
        print('ERROR: `xdate` and `xdef` do not agree in shape!'); exit(0)

    if x_range:
        (xmin,xmax) = x_range
    else:
        (xmin,xmax) = (np.min(xdate), np.max(xdate))

    vdate = np.array([ e2c(dt) for dt in xdate ], dtype='U19')    
    VX    = np.array([dtm.strptime(d, "%Y-%m-%d_%H:%M:%S").date() for d in vdate])
    
    kk = FigInitStyle( fntzoom=1.5*zoom )
        
    fig = plt.figure(num = 1, figsize=(zoom*20,zoom*7), facecolor='w', edgecolor='k')
    ax  = plt.axes([0.07, 0.18, 0.9, 0.75])
    
    #plt.scatter( VX, xdef, marker=',', c=vcolor[ki-1], alpha=0.3, s=1, linewidths=0, edgecolors='r' )
    plt.scatter( VX, xdef, marker='o', c=vcolor[ki-1], alpha=0.2, s=2, linewidths=0, edgecolors='r' )
    #, cmap=None, norm=None, vmin=None, vmax=None, alpha=None, linewidths=None, *, edgecolors=None, plotnonfinite=False, data=None, **kwargs)
    # , s=None, c=None


    # Date ticks stuff:
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m-%d'))
    plt.xticks(rotation='60')
    #ax.xaxis.set_major_locator(mdates.MonthLocator(bymonth=(1, 7)))
    ax.xaxis.set_major_locator(mdates.AutoDateLocator())

    (ymin,ymax) = y_range
    plt.yticks( np.arange(ymin, ymax+dy, dy) )
    ax.set_ylim(ymin,ymax)

    #if field:
    #    plt.ylabel(r'P90: '+field+' [days$^{-1}$]', **cfont_uya)
    #ax.grid(color='0.5', linestyle='-', linewidth=0.3)
    #plt.legend(bbox_to_anchor=(0.55, 1.), ncol=1, shadow=True, fancybox=True)

    print(' *** Saving figure',figname)
    plt.savefig( figname, dpi=300 )
    plt.close(1)
    return 0




def MapDefBatch( pDef, cvar, cfig, corigin='RGPS' ):
    '''
       Map of one deformation variable for one batch, same figure as `diags/plot_map_def.py` with 1 file
       (same projection, zoom, ranges, color scale, title), but the deformations are taken from memory.

       The color scales are the `cfg.rc_*_max_fig` values: the caller must have called
       `config.updateConfig4Scale(reskm, mode='rgps_map')` before, as `plot_map_def.py` does.

       * pDef:    deformation dictionary of the batch (from `geomesh.DeformationFromQuads()` or `geomesh.SelectNonOverlapQuads()`)
       * cvar:    'divergence', 'shear' or 'total'
       * cfig:    name of the figure file
       * corigin: name in the title
    '''
    from . import config as cfg

    if not cvar in ['divergence','shear','total']:
        print('ERROR [MapDefBatch()]: wrong deformation variable:', cvar, '!!!'); exit(0)

    # Deformation rate in day^-1, and positions of the quads (same as read from the file in `plot_map_def.py`):
    zFD = cfg.rc_day2sec*pDef[cvar]
    zXc, zYc = pDef['Xc'], pDef['Yc']

    # Map limits: all the quads + 25 km around (as in `plot_map_def.py`):
    zrx = [ np.min(zXc)-25. , np.max(zXc)+25. ]
    zry = [ np.min(zYc)-25. , np.max(zYc)+25. ]

    # Color scale and short name of the variable (same values as in `plot_map_def.py`):
    if cvar == 'divergence':
        cwhat, zFmin, zFmax, zdF = 'div', -cfg.rc_div_max_fig, cfg.rc_div_max_fig, 0.025
    elif cvar == 'shear':
        cwhat, zFmin, zFmax, zdF = 'shr', 0., cfg.rc_shr_max_fig, cfg.rc_df_fig
    else:
        cwhat, zFmin, zFmax, zdF = 'tot', 0., cfg.rc_tot_max_fig, 0.025

    ShowDefQuadGeoArctic( pDef['X4'], pDef['Y4'], zFD, cfig=cfig, nmproj='SmallArctic', cwhat=cwhat,
                          pFmin=zFmin, pFmax=zFmax, pdF=zdF, zoom=1.5, rangeX=zrx, rangeY=zry,
                          unit=r'day$^{-1}$', title=corigin, idate=int(pDef['time']) )
    print(' *** Map saved: '+cfig)
    return 0



def MapsDefDebug( pDef, cfnm, figSfx='.png', corigin='RGPS' ):
    '''
       Maps of divergence, shear and total deformation of one batch, same figures as `deformation.py` (for
       one `rd_ss`) and `gatherSlctBatch.py` (after the `rd_ss` merge) with their default settings (`iplot=1`):
       `./figs/deformation/<reskm>km/map_z{d,s,t}_<cfnm>_{Divergence,Shear,Total}<figSfx>`

       The color scales are the `cfg.rc_*_max_fig` values of the mode of the run (set by the caller with
       `config.updateConfig4Scale()`), as in these scripts.

       * pDef:   deformation dictionary of the batch (from `geomesh.DeformationFromQuads()` or `geomesh.SelectNonOverlapQuads()`)
       * cfnm:   name of the batch in the file names, like 'RGPS_S000_dt6_10km', 'RGPS_S000_dt6_31-40km', 'RGPS_S000_dt6_SLCT40km'
       * figSfx: end of the file names: '_tbuoy.png' (`deformation.py`, `cfg.lc_accurate_time`), '.png' (`gatherSlctBatch.py`)
    '''
    from os import makedirs
    from . import config as cfg

    reskm = int(pDef['reskm_nmnl'])
    cfdir = './figs/deformation/'+str(reskm)+'km'
    makedirs( cfdir, exist_ok=True )

    # Same settings as the old scripts: projection of `NEMO_CONF=NANUK4`, zoom, 25 km around the quads:
    nmproj = 'SmallArctic'
    zoom   = 2
    cresinfo = '('+str(reskm)+' km)'
    zX, zY = pDef['X4'], pDef['Y4']
    zrx = [ np.min(zX)-25. , np.max(zX)+25. ]
    zry = [ np.min(zY)-25. , np.max(zY)+25. ]
    itimeC = int(pDef['time'])

    # Filled quads projected on the Arctic map, for the 3 deformation rates [day^-1]:
    ShowDefQuadGeoArctic( zX, zY, cfg.rc_day2sec*pDef['divergence'], cfig=cfdir+'/map_zd_'+cfnm+'_Divergence'+figSfx,
                          nmproj=nmproj, cwhat='div',
                          pFmin=-cfg.rc_div_max_fig, pFmax=cfg.rc_div_max_fig, pdF=cfg.rc_df_fig, zoom=zoom,
                          rangeX=zrx, rangeY=zry, unit=r'day$^{-1}$',
                          title=corigin+': divergence '+cresinfo, idate=itimeC, edgecolor=None )

    ShowDefQuadGeoArctic( zX, zY, cfg.rc_day2sec*pDef['shear'], cfig=cfdir+'/map_zs_'+cfnm+'_Shear'+figSfx,
                          nmproj=nmproj, cwhat='shr',
                          pFmin=0.,      pFmax=cfg.rc_shr_max_fig, pdF=cfg.rc_df_fig, zoom=zoom,
                          rangeX=zrx, rangeY=zry, unit=r'day$^{-1}$',
                          title=corigin+': shear '+cresinfo, idate=itimeC, edgecolor=None )

    ShowDefQuadGeoArctic( zX, zY, cfg.rc_day2sec*pDef['total'], cfig=cfdir+'/map_zt_'+cfnm+'_Total'+figSfx,
                          nmproj=nmproj, cwhat='tot',
                          pFmin=0.,      pFmax=cfg.rc_tot_max_fig, pdF=cfg.rc_df_fig, zoom=zoom,
                          rangeX=zrx, rangeY=zry, unit=r'day$^{-1}$',
                          title=corigin+': total deformation '+cresinfo, idate=itimeC, edgecolor=None )
    return 0
