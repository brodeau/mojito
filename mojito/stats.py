#!/usr/bin/env python3
# -*- Mode: Python; coding: utf-8; indent-tabs-mode: nil; tab-width: 4 -*-
##################################################################

#from sys import argv, exit
#from os import path, mkdir
#from glob import glob
import numpy as np
#from re import split
#import mojito   as mjt
from .util import epoch2clock as e2c

idebug=1
#iplot=1


def constructCstBins( rmin, rmax, wdthB, name='unknown', iverbose=0 ):
    #
    nB = (rmax - rmin) / wdthB
    if not nB%1.==0.:
        print('ERROR [constructBins()]: "'+name+'" => nB is not an integer! nB =',nB); exit(0)
    nB = int(nB)
    #
    zbin_bounds = [ rmin + float(i)*wdthB                 for i in range(nB+1) ]
    zbin_center = [ 0.5*(zbin_bounds[i]+zbin_bounds[i+1]) for i in range(nB)   ]    
    zbin_bounds = np.round( zbin_bounds, 6 )
    zbin_center = np.round( zbin_center, 6 )
    #
    if iverbose>0:
        for jb in range(nB):
            print( ' * [constructBins] Bin #',jb,' =>', zbin_bounds[jb],zbin_bounds[jb+1], zbin_center[jb] )
        
    # len(zbin_bounds) = nB + 1 !!!
    return nB, zbin_bounds, zbin_center


def constructExpBins( rfexp, rmin, rmax, wbmin, name='unknown', iverbose=0 ):
    #
    from math import exp
    #
    kc  = 0
    zwbin = []
    zacc  = rmin
    while not zacc>=rmax:
        rc = float(kc)
        wb = wbmin*exp(rfexp*rc)
        #wb = wbmin*10.**(rfexp*rc)
        zwbin.append(wb)
        zacc = zacc+wb
        kc = kc+1
    zwbin = np.array(zwbin)
    nB    = len(zwbin)
    zbin_bounds = np.zeros(nB+1)
    zbin_center = np.zeros(nB)

    zbin_bounds[0] = rmin
    for jb in range(nB):
        zbin_bounds[jb+1] = zbin_bounds[jb] + zwbin[jb]
        zbin_center[jb]   = zbin_bounds[jb] + 0.5*zwbin[jb]

    if iverbose>0:
        for jb in range(nB):
            print( ' * [constructExpBins] Bin #',jb,', width, start, end, center =>',zwbin[jb], zbin_bounds[jb],zbin_bounds[jb+1], zbin_center[jb] )

    print(' * [constructExpBins]: narrowest and widest bins:',zwbin[0],zwbin[-1])
    
    return nB, zbin_bounds, zbin_center



def computePDF( pBb, pBc, pX, cwhat='unknown', return_cleaned=False, iverbose=0 ):
    '''
        * pBb, pBc: vectors for boundaries and center of bins
    '''
    (nBins,) = np.shape(pBc)
    if np.shape(pBb)!=(nBins+1,):
        print('ERROR [computePDF()]: `shape(pBb)!=(nBins+1,)` !!!')
        exit(0)
    
    (nbP,) = np.shape(pX)
    #
    zxmin, zxmax = pBb[0], pBb[-1]

    zxrng = zxmax - zxmin
    zbW  = np.array( [ (pBb[i+1]-pBb[i]) for i in range(nBins) ] ) ; # width of bins...
    
    lvbw = (  np.sum(np.abs(zbW[1:]-zbW[:-1])) > 1.e-11 ) ; # Constant or variable-width bins?
    if lvbw:
        if iverbose>0: print(' * [computePDF()]: variable-width bins for '+cwhat+'!')
        #zscal   = zbW[0]/zbW[:]
        zscal   = 1./zbW[:]
    #
    if return_cleaned:
        zXclean = []
    
    zPDF = np.zeros(nBins)
    nPok = 0
    for iP in range(nbP):
    
        zX = pX[iP]
    
        if zX>zxmax or zX<zxmin:
            if iverbose>1:
                print(' * WARNING [computePDF()]: excluding tiny or extreme value of '+cwhat+': ',zX,'day^-1')
            #
        else:
            jf  = np.argmin( np.abs( pBc - zX ) )
            lOk = ( zX>pBb[jf] and zX<=pBb[jf+1] )
            if not lOk:
                if zX<=pBb[jf]:   jf = jf-1
                if zX >pBb[jf+1]: jf = jf+1
                if zX==pBb[0]:     jf=0
                if zX==pBb[nBins]: jf=nBins-1
                
            if not ( zX>=pBb[jf] and zX<=pBb[jf+1] ):
                print(' Binning error on field '+cwhat+'!')
                print('  => '+cwhat+' =',zX)
                print('  => bounds =',pBb[jf],pBb[jf+1])
                exit(0)
            zPDF[jf] = zPDF[jf] + 1.
            nPok = nPok + 1; # another valid point
            #
            if return_cleaned:
                zXclean.append(zX)

            

    # Normalization:
    if lvbw:
        zPDF[:] = zPDF[:]*zscal[:]
    #
    zPDF[:] = zPDF[:]/float(nPok)

    if return_cleaned:
        return nPok, zPDF, np.array(zXclean)
    else:
        return nPok, zPDF





def Construct90P( ifile, vdates_batch, pdates, pdef, pp=90, Nmin=1000, iverbose=0  ):
    '''
        * ifile: number of the file treated
        *  pdef must be in days^-1
        
    '''
    lmaskArrays = True
    (nbF,) = np.shape(vdates_batch)
    
    Z90P = np.zeros( nbF )
    zdat = np.zeros( nbF, dtype=int )
    imsk = np.zeros( nbF, dtype='i1' )

    zdates, zdef = pdates.copy(), pdef.copy()

    # Need to remove erroneous extremely small values:
    from mojito import config as cfg
    kk = cfg.updateConfig4Scale( 10, mode='rgps', ltalk=False )
    print(' * [Construct90P()] => uses `rc_MinDef` =',cfg.rc_MinDef,'to clean all data / rgps, regardless of origin!!!')        
    (idxKeep,) = np.where(pdef>cfg.rc_MinDef)
    zdef = pdef[idxKeep]
    zdates = pdates[idxKeep]

    
    ic = 0
    for jd in vdates_batch:
        if iverbose>0: print('\n *** file #'+str(ifile)+''+e2c(jd))

        (idxDate,) = np.where( zdates == jd )
        nV = len(idxDate)
        if iverbose>0: print('         => '+str(nV)+' deformation for this date....')
        
        if nV>=Nmin:
            # sample size must be large enough
            ztmp = zdef[idxDate]
            Z90P[ic] = np.percentile(ztmp, pp)
            zdat[ic] =  jd
            imsk[ic] = 1
            
        ic+=1

    if lmaskArrays:
        Z90Pm = np.ma.masked_where(imsk!=1, Z90P)
        zdatm = np.ma.masked_where(imsk!=1, zdat)
    
        zt = np.ma.MaskedArray.compressed( zdatm )
        zx = zt[1:] - zt[:-1]
        if np.any(zx<=0):
            print('ERROR [Construct90P]: `zdatm` is not increasing!'); exit(0)

        return zt, np.ma.MaskedArray.compressed( Z90Pm )
    else:
        (idxM,) = np.where(imsk==0)
        Z90P[idxM] = 0.

        return zdat, Z90P





def Construct90P_old( ifile, vdates_batch, pdates, pdef, Nmin=1000 ):
    '''
        * ifile: number of the file treated
        
    '''
    lmaskArrays = True
    (nbF,) = np.shape(vdates_batch)
    
    Z90P = np.zeros( nbF )
    zdat = np.zeros( nbF, dtype=int )
    imsk = np.zeros( nbF, dtype='i1' )

    zdates, zdef = pdates.copy(), pdef.copy()

    ic = 0
    for jd in vdates_batch:
        print('\n *** file #'+str(ifile)+''+e2c(jd))

        (idxDate,) = np.where( zdates == jd )
        nV = len(idxDate)
        print('         => '+str(nV)+' deformation for this date....')
        
        ztmp = zdef[idxDate]
        zdfw = np.sort(ztmp) ; # Sorted in increasing order!
        #for rr in zdfw:
        #    print(rr)
        #exit(0)
        
        if zdfw.shape != (nV,):
            print('ERROR [Construct90P_old()]: problem #1'); exit(0)

        ri90 = 0.9*float(nV)
        i90f = int( floor( ri90 ) ) - 1   ; # `-1` because C-indexing...
        rw = ri90 - float(i90f)           ; # weight for interpolation

        if nV>=Nmin and i90f<nV-2:
            # sample size must be large enough
            # and: otherwize we are too close to the end of the series, this probably a bad batch!
            z90 = (1.-rw)*zdfw[i90f] + rw*zdfw[i90f+1]
            
            Z90P[ic] = z90
            zdat[ic] =  jd
            imsk[ic] = 1
            if z90>=Nmin:
                imsk[ic] = 1            
            #print('         => z90 =', z90, '(mask =',imsk[ic],')')
            
        ic+=1

    if lmaskArrays:
        Z90Pm = np.ma.masked_where(imsk!=1, Z90P)
        zdatm = np.ma.masked_where(imsk!=1, zdat)
    
        zt = np.ma.MaskedArray.compressed( zdatm )
        zx = zt[1:] - zt[:-1]
        if np.any(zx<=0):
            print('ERROR [Construct90P_old]: `zdatm` is not increasing!'); exit(0)
        print('')        
        return zt, np.ma.MaskedArray.compressed( Z90Pm )
    else:
        (idxM,) = np.where(imsk==0)
        Z90P[idxM] = 0.

        return zdat, Z90P

    




def PDFsDef( ZDiv, Zshr, Ztot, reskm, dtbin, cd_out, corigin='RGPS', l_cst_bins=False, rfexp_bin=0.4,
             wVbin_min=0.0005, l_add_gaussian=False, iplot=1, idebug=1 ):
    '''
       PDFs of the deformation rates of one scale: shear, total, |divergence|, divergence (>0) and convergence
       (divergence <0). This is the code of the `__main__` of `diags/mkpdfs.py`, moved here without any change
       in the logic, so that it can be called by the driver `rgps_deformation.py` (deformations in memory) and
       by `diags/mkpdfs.py` (deformations read in the `def_*` files).

       Input:
        * ZDiv, Zshr, Ztot: 1D arrays of divergence, shear and total deformation rates [day^-1]
        * reskm:  nominal scale [km]
        * dtbin:  width of the time bins used to find the batches [hours] (only for file names and content)
        * cd_out: folder where the `PDF_*.npz` files are saved (figures go to `./figs/`)
        * l_cst_bins, rfexp_bin, wVbin_min, l_add_gaussian, iplot, idebug: same settings and default values as
          the global variables of `diags/mkpdfs.py`
       Saves:
        * `<cd_out>/PDF_<corigin>_dt<dtbin>_<reskm>km_<var>.npz` (var: shear, total, absDiv, divergence, convergence)
        * `./figs/loglogPDF_*.png` (and `./figs/PDF_*.png` if `idebug>0`) if `iplot>0`
    '''
    from os   import path, mkdir
    from .    import config as cfg
    from .util import StdDev
    from .plot import LogPDFdef, PlotPDFdef

    cdtbin = str(dtbin)

    # Width of bins in the case of constant bins:
    if l_cst_bins:
        wbin_div = 0.001 ; # day^-1
        wbin_shr = 0.001 ; # day^-1
        wbin_tot = 0.001 ; # day^-1

    # Minimum and maximum deformation values acceptable for pdf:
    k2 = cfg.updateConfig4Scale( reskm, mode='rgps', ltalk=False )
    print(' * [PDFsDef()] => uses `rc_MinDef` =',cfg.rc_MinDef,'to clean all data / rgps, regardless of origin!!!')
    zmin_def, zmax_def = cfg.rc_def_min_pdf, cfg.rc_def_max_pdf  ; # day^-1

    # For large scales, we must increase the size of bins:
    if   reskm >= 35. and reskm < 50.:
        wVbin_min = 1.5*wVbin_min
        rfexp_bin = rfexp_bin*1.2
    elif reskm >= 50. and reskm < 100.:
        wVbin_min = 2.*wVbin_min
        rfexp_bin = rfexp_bin*1.5
    elif reskm >= 100. and reskm < 200.:
        wVbin_min = 4.*wVbin_min
        rfexp_bin = rfexp_bin*2.
    elif reskm >= 200. and reskm < 400.:
        wVbin_min = 6.*wVbin_min
        rfexp_bin = rfexp_bin*2.5
    elif reskm >= 400. and reskm < 700.:
        wVbin_min = 8.*wVbin_min
        rfexp_bin = rfexp_bin*2.5
    if reskm >= 35.:
        print('\n * Increased the width of bins and exp growth!!! Because large scale! wVbin_min, rfexp_bin =',wVbin_min, rfexp_bin)

    # Bins for divergence, shear and total deformation:
    cxtra = ''
    if l_cst_bins:
        nBinsD, xbin_bounds_div, xbin_center_div = constructCstBins( zmin_def, zmax_def, wbin_div, name='divergence', iverbose=idebug )
        nBinsS, xbin_bounds_shr, xbin_center_shr = constructCstBins( zmin_def, zmax_def, wbin_shr, name='shear',      iverbose=idebug )
        nBinsS, xbin_bounds_tot, xbin_center_tot = constructCstBins( zmin_def, zmax_def, wbin_tot, name='shear',      iverbose=idebug )
    else:
        nBinsD, xbin_bounds_div, xbin_center_div = constructExpBins( rfexp_bin, zmin_def, zmax_def, wVbin_min, name='divergence', iverbose=idebug )
        nBinsS, xbin_bounds_shr, xbin_center_shr = constructExpBins( rfexp_bin, zmin_def, zmax_def, wVbin_min, name='shear',      iverbose=idebug )
        nBinsS, xbin_bounds_tot, xbin_center_tot = constructExpBins( rfexp_bin, zmin_def, zmax_def, wVbin_min, name='total',      iverbose=idebug )
        cxtra = '_incB'

    # Signed divergence: convergence (made positive for the graph) and divergence:
    (idxN,) = np.where(ZDiv<-zmin_def)
    nPn  = len(idxN)
    Zcnv = np.zeros(nPn)
    Zcnv[:] = - ZDiv[idxN]

    (idxP,) = np.where(ZDiv> zmin_def)
    nPp  = len(idxP)
    Zdiv = np.zeros(nPp)
    Zdiv[:] = ZDiv[idxP]

    # The PDFs:
    if l_add_gaussian:
        nPs, PDF_shr, ZshrClean = computePDF( xbin_bounds_shr, xbin_center_shr, Zshr, cwhat='shear', return_cleaned=True, iverbose=idebug )
    else:
        nPs, PDF_shr = computePDF( xbin_bounds_shr, xbin_center_shr,    Zshr,  cwhat='shear',      iverbose=idebug )

    # (own count `nPt` for the total deformation: before, in `mkpdfs.py`, it was put into `nPs` and replaced the
    #  count of the shear, so the shear file and figures showed the count of the total deformation)
    nPt, PDF_tot = computePDF( xbin_bounds_tot, xbin_center_tot,        Ztot,  cwhat='total',       iverbose=idebug )
    nPD, PDF_Div = computePDF( xbin_bounds_div, xbin_center_div, np.abs(ZDiv), cwhat='Divergence',  iverbose=idebug )
    nPd, PDF_div = computePDF( xbin_bounds_div, xbin_center_div,        Zdiv , cwhat='divergence',  iverbose=idebug )
    nPc, PDF_cnv = computePDF( xbin_bounds_div, xbin_center_div,        Zcnv , cwhat='convergence', iverbose=idebug )

    cfroot = 'PDF_'+corigin+'_dt'+cdtbin+'_'+str(reskm)+'km'

    # Saving PDFs in `npz` files:
    for (cvn, cname, zNp, zbb, zbc, zpdf) in [ ('shear',      'shear',      nPs, xbin_bounds_shr, xbin_center_shr, PDF_shr),
                                               ('total',      'total',      nPt, xbin_bounds_tot, xbin_center_tot, PDF_tot),
                                               ('absDiv',     'Divergence', nPD, xbin_bounds_div, xbin_center_div, PDF_Div),
                                               ('divergence', 'divergence', nPd, xbin_bounds_div, xbin_center_div, PDF_div),
                                               ('convergence','convergence',nPc, xbin_bounds_div, xbin_center_div, PDF_cnv) ]:
        np.savez_compressed( cd_out+'/'+cfroot+'_'+cvn+'.npz', name=cname, origin=corigin, reskm_nmnl=reskm, dtbin=dtbin,
                             Np=zNp, xbin_bounds=zbb, xbin_center=zbc, PDF=zpdf )
        print(' *** Saved: '+cd_out+'/'+cfroot+'_'+cvn+'.npz')

    # Gaussian with the same mean and standard deviation as the shear, for comparison:
    if l_add_gaussian:
        from math import pi, sqrt
        m_shear = np.mean(ZshrClean)
        s_shear = StdDev( m_shear, ZshrClean )
        print(' *** mean and sigma for shear =', m_shear, s_shear)
        zE = (xbin_center_shr[:] - m_shear )/s_shear
        zIntShear = np.sum( PDF_shr[:]*(xbin_bounds_shr[1:]-xbin_bounds_shr[:-1]) )
        print(' Integral of PDF of shear =', zIntShear)
        PDF_NormS = np.exp( -0.5 * zE[:]*zE[:] ) / ( s_shear * sqrt(2.*pi) )
        zIntGauss = np.sum( PDF_NormS[:]*(xbin_bounds_shr[1:]-xbin_bounds_shr[:-1]) )
        zcorr = zIntShear/zIntGauss
        print(' Integral of PDF of Gaussian =', zIntGauss)
        PDF_NormS = PDF_NormS*zcorr
        print(' New Integral of PDF of Gaussian =', np.sum( PDF_NormS[:]*(xbin_bounds_shr[1:]-xbin_bounds_shr[:-1]) ))
        np.savez_compressed( cd_out+'/'+cfroot+'_GAUSSIAN-shear.npz', name='shear', origin=corigin,
                             reskm_nmnl=reskm, dtbin=dtbin,
                             Np=nPs, xbin_bounds=xbin_bounds_shr, xbin_center=xbin_center_shr, PDF=PDF_NormS )

    # Integrals of the PDFs (should be ~1):
    zIntShr = np.sum( PDF_shr[:]*(xbin_bounds_shr[1:]-xbin_bounds_shr[:-1]) )
    print('\n * Integral of PDF of shear =', round(zIntShr,2) )
    zIntDiv = np.sum( PDF_div[:]*(xbin_bounds_div[1:]-xbin_bounds_div[:-1]) )
    print(' * Integral of PDF of divergence =', round(zIntDiv,2) )
    zIntTot = np.sum( PDF_tot[:]*(xbin_bounds_tot[1:]-xbin_bounds_tot[:-1]) )
    print(' * Integral of PDF of tot. def. =', round(zIntTot,2),'\n' )

    # Figures:
    if iplot>0:
        cdir = './figs'
        if not path.exists(cdir): mkdir(cdir)

        kk = LogPDFdef( xbin_bounds_shr, xbin_center_shr, PDF_shr, Np=nPs, name='Shear',
                        cfig=cdir+'/loglog'+cfroot+'_shear'+cxtra+'.png',      title=corigin, origin=corigin )
        kk = LogPDFdef( xbin_bounds_tot, xbin_center_tot, PDF_tot, Np=nPt, name='Total',
                        cfig=cdir+'/loglog'+cfroot+'_total'+cxtra+'.png',      title=corigin, origin=corigin )
        kk = LogPDFdef( xbin_bounds_div, xbin_center_div, PDF_Div, Np=nPD, name='|Divergence|',
                        cfig=cdir+'/loglog'+cfroot+'_Divergence'+cxtra+'.png', title=corigin, origin=corigin )
        kk = LogPDFdef( xbin_bounds_div, xbin_center_div, PDF_div, Np=nPd, name='Divergence',
                        cfig=cdir+'/loglog'+cfroot+'_divergence'+cxtra+'.png', title=corigin, origin=corigin )
        kk = LogPDFdef( xbin_bounds_div, xbin_center_div, PDF_cnv, Np=nPc, name='Convergence',
                        cfig=cdir+'/loglog'+cfroot+'_convergence'+cxtra+'.png', title=corigin, origin=corigin )

        if idebug>0:
            kk = PlotPDFdef( xbin_bounds_shr, xbin_center_shr, PDF_shr, Np=nPs, name='Shear',
                             cfig=cdir+'/'+cfroot+'_shear'+cxtra+'.png',           title=corigin )
            kk = PlotPDFdef( xbin_bounds_tot, xbin_center_tot, PDF_tot, Np=nPt, name='Total',
                             cfig=cdir+'/'+cfroot+'_total'+cxtra+'.png',           title=corigin )
            kk = PlotPDFdef( xbin_bounds_div, xbin_center_div, PDF_Div, Np=nPD, name='Divergence',
                             cfig=cdir+'/'+cfroot+'_Divergence'+cxtra+'.png',      title=corigin )
            # Each figure shows its own PDF (before, in `mkpdfs.py`, the "divergence" and "convergence" figures
            # showed the PDF of |divergence| `PDF_Div` by mistake):
            kk = PlotPDFdef( xbin_bounds_div, xbin_center_div, PDF_div, Np=nPd, name='Divergence',
                             cfig=cdir+'/'+cfroot+'_divergence'+cxtra+'.png',      title=corigin )
            kk = PlotPDFdef( xbin_bounds_div, xbin_center_div, PDF_cnv, Np=nPc, name='Convergence',
                             cfig=cdir+'/'+cfroot+'_convergence'+cxtra+'.png',      title=corigin )

        if l_add_gaussian:
            kk = LogPDFdef( xbin_bounds_shr, xbin_center_shr, PDF_NormS, Np=nPs, name='Shear',
                            cfig=cdir+'/loglog'+cfroot+'_GAUSSIAN-shear'+cxtra+'.png',      title=corigin )
            kk = PlotPDFdef( xbin_bounds_shr, xbin_center_shr, PDF_NormS, Np=nPs, name='Shear',
                             cfig=cdir+'/'+cfroot+'_GAUSSIAN_shear'+cxtra+'.png',           title=corigin )
    return 0
