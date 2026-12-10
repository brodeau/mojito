import numpy as np

dt0_RGPS = 3*24*3600 ; # the expected nominal time step of the input data, ~ 3 days [s]

from .ncio import FillValue


def batchSummaryRGPS( pTbin, pNBini, pidxBinN, pIDs, pNRc ):
    from .util import epoch2clock as ep2c
    #
    (Nbtch,NbMax) = np.shape(pIDs)
    if Nbtch != len(pNBini):
        print('ERROR: [batchSummaryRGPS()] => error #1')
    if not NbMax == max(pNBini):
        print('ERROR: [batchSummaryRGPS()] => error #2')
    print('\n ==========   SUMMARY   ==========')
    print(' *** Number of identified batches: '+str(Nbtch))
    print(' *** Number of buoys selected in each batch:')
    for js in range(Nbtch):
        cTc0, cTcA, cTcB  = ep2c(pTbin[pidxBinN[js],0]), ep2c(pTbin[pidxBinN[js],1]), ep2c(pTbin[pidxBinN[js],2])
        print('        * Batch #'+str(js)+' initiated at time bin centered around '+cTc0+' => has '+str(pNBini[js])+' buoys')
        print('                         => bounds of time bin: '+cTcA+' -- '+cTcB)
    print(' *** Max number of buoys possibly found in a batch = ',NbMax)
    print('     * shape of ZIDs =', np.shape(pIDs))
    print('     * shape of ZNRc =', np.shape(pNRc))
    print(' ===================================\n')


def KeepDataInterest( dt1, dt2, ptime0, pIDs0 ):
    '''
       Only keep data of interest in 1D arrays (except time array), based on date1 and date2.
       Excluded points are masked...
       Again, time array `ptime0` won't be masked (unnecessary and dangerous)
       Input:
                * dt1, dt2 : start & end time ([s] UNIX epoch time)

       Returns:
                * nB   : number of unique buoys that exist for at least 1 record during specified date range
                * zIDs : list (unique) of IDs for these buoys (array[nB] of int)
                * idx_msk: indices to mask to retain only data of interest (date range) in raw data arrays
    '''
    (nP,) = np.shape( pIDs0 )
    zIDs0 = pIDs0.copy()
    #
    # Will mask all point that are before and beyond our period of interest:
    (idx_msk,) = np.where( (ptime0 < dt1) | (ptime0 > dt2) )
    (idx_fub,) = np.where(  zIDs0 < 0 ) ; # just in case some negative IDs exist
    idx_msk    = np.unique( np.concatenate([idx_msk,idx_fub]) )
    #
    zIDs0[idx_msk] = -999
    #
    # Remaining buoys (IDs)
    (idx,) = np.where(zIDs0 >= 0) ; # yes, ID=0 exists in RGPS data
    zIDs = np.sort( np.unique( zIDs0[idx] ) ) ; # if not `[idx]` then `rmskVal` is counted once!!!
    nB   = len(zIDs)
    print('   * [KDI] We found '+str(nB)+' unique buoys alive during specified period of time.')
    #
    return nB, zIDs, idx_msk



def LoadData4TimeRange( idate1, idate2, fRGPS, l_doYX=False ):
    '''

    RETURNS:
     * nPr: number of points of interst
     * nBu: number of unique buoys of interest
     * zIDsU: unique IDs of the buoys of interest

    '''
    from .ncio import LoadDataRGPS

    # Open, inspect the input file and load raw data:
    if l_doYX:
        Np0, _, ztime0, zykm0, zxkm0, zlat0, zlon0, zIDs0, _ = LoadDataRGPS( fRGPS )
    else:
        Np0, _, ztime0,     _,     _, zlat0, zlon0, zIDs0, _ = LoadDataRGPS( fRGPS )
    print('   * [LD4TR] before time-range-exclusion we have '+str(Np0)+' points in the file.')

    nBu, zIDsU, idxmsk = KeepDataInterest( idate1, idate2, ztime0, zIDs0 )
    # * nBu: number of unique buoys that exist for at least 1 record during specified date range aka whole period (WP)
    # * zIDsU : array(nBu) list (unique) of IDs for these buoys
    # * idxmsk: indices of points to cancel

    # Masking all point that are before and beyond our period of interest (note: `ztime0` is not masked!):
    zmsk0 = np.ones(Np0, dtype='i1')
    zmsk0[idxmsk] = 0
    lcond = ( zmsk0 == 0 )
    zIDs0[idxmsk] = int(FillValue) ; zIDs0 =  np.ma.masked_where( lcond, zIDs0 )
    zlat0[idxmsk] =     FillValue  ; zlat0 =  np.ma.masked_where( lcond, zlat0 )
    zlon0[idxmsk] =     FillValue  ; zlon0 =  np.ma.masked_where( lcond, zlon0 )
    if l_doYX:
        zykm0[idxmsk] = FillValue  ; zykm0 =  np.ma.masked_where( lcond, zykm0 )
        zxkm0[idxmsk] = FillValue  ; zxkm0 =  np.ma.masked_where( lcond, zxkm0 )
    nPr = np.sum(zmsk0)
    print('   * [LD4TR] after time-range-exclusion we have '+str(nPr)+' / '+str(Np0)+' points.')
    del zmsk0, lcond

    if l_doYX:
        return nPr, nBu, zIDsU, ztime0, zIDs0, zlat0, zlon0, zykm0, zxkm0
    else:
        return nPr, nBu, zIDsU, ztime0, zIDs0, zlat0, zlon0


def ValidUpComingRecord( time_min, kidx, ptime0, pBIDs0, dtWin ):
    '''
        * time_min: date at the lower time bound of the considered time bin [s]
        * dtWin:    (dt_min,dt_max) window [s] of accepted time intervals to the upcoming position, normally
                    `(cfg.rc_dt_pair_min, cfg.rc_dt_pair_max)`: accepted if `dt_min < dt < dt_max`. If several
                    positions are accepted, the one closest to `dt0_RGPS` is used.
                    (Before, a symmetric tolerance `devdtNom` around `dt0_RGPS` could be given instead: removed.)
        * kidx:     integer => the index that accesses the currently treated buoy in the `*0` original arrays like `ptime0` or `pBIDs0`!
        * ptime0:   unmasked original time array data
        * pBIDs0:   masked original array of IDs (it is masked outside the whole period of interest)

       RETURNS:
            * nbROK: number of ok records for this point
                     0 -> this buoy (kID) has a mono record in the whole period (not only in the bin) => should be canceled
                     1 -> this point (kidx) has successors in time but none is reasonably timed (based on `dtWin`)
                     2 -> a "reasonably-timed" upcoming position has been found for this buoy
            * zidx0_recs: valid records including this one aka `kidx` in first position

        "VUCR" => Valid UpComing Record !
    '''
    from .util import epoch2clock as ep2c ; #debug
    #
    idxUC = -9999
    zt0   = -9999.
    nbROK = 0
    zidx0_recs = []

    kID = pBIDs0[kidx]                     ; # the ID of the buoy we are dealing with

    #(idxBuoy,) = np.where( (ptime0>=time_min) & (pBIDs0 == kID) ) ; # => probably more demanding than bellow:
    (idxBuoy,) = np.where( pBIDs0 == kID ) ;              # restricts to the buoy of interest
    (idxT,)    = np.where( ptime0[idxBuoy] >= time_min ); # restricts to the time of interest
    idxBuoy    = idxBuoy[idxT]
    del idxT

    # If time bins are wide, `idxBuoy` can contain indices before (smaller than) `kidx`, so clean this:
    if len(idxBuoy) > 0:
        if idxBuoy[0]<kidx:
            (idxKeep,) = np.where(idxBuoy>=kidx)
            idxBuoy = idxBuoy[idxKeep]
            del idxKeep

    if len(idxBuoy) > 1:
        # Ok, now we know that this point is not the mono-occurence of a mono-record buoy (in the whole period not only in the bin)
        nbROK = 1
        #
        idxT0 = idxBuoy[0]
        zt0   = ptime0[idxT0] ; # the first time position inside this bin
        ztUC  = zt0 + dt0_RGPS
        # Reasonable lower and upper time bounds for the successor point, from the window `dtWin`:
        ztR1  = zt0 + dtWin[0]
        ztR2  = zt0 + dtWin[1]
        #
        ll1 = (ptime0[idxBuoy]>ztR1)
        ll2 = (ptime0[idxBuoy]<ztR2)
        lHasVUCR = np.any( ll1 & ll2 ) ; # 1st record is ignored by definition
        #
        if lHasVUCR:
            # There is at least 1 upcoming position of our buoy within the "reasonable" expected upcomming time bin
            nbROK   = 2
            (idxS,) = np.where( ll1 & ll2 )
            if len(idxS)>1:
                #print('LOLOLOLOLOLO: more than one buoy position found in upcoming time bin!!! n=',len(idxS))
                #print('LOLO: time of buoy:',ep2c(zt0))
                #print('LOLO: expected ideal time is:',ep2c(ztUC))
                #print('LOLO: these times are:')
                #for it in ptime0[idxBuoy[idxS]]: print('       =>',ep2c(it))                
                # There are actually more than 1! Must pick the closest to expected time:
                ii = np.argmin( np.abs(ptime0[idxBuoy[idxS]] - ztUC) )
                idxUC = idxS[ii]
                #print('  ==> selected:',ep2c(ptime0[idxBuoy[idxUC]]))
                #print('')
            else:
                idxUC = idxS[0]
            #
            idxUC = idxBuoy[idxUC] ; # in the ref0 frame!

            zidx0_recs = np.array([idxT0, idxUC], dtype=int)
        else:
            zidx0_recs = np.array([idxT0], dtype=int)

        if zidx0_recs[0] != kidx:
            print('ERROR: [ValidUpComingRecord] => something wrong! `zidx0_recs[0] != kidx`')
            print('  => kidx       =', kidx)
            print('  => idxBuoy    =', idxBuoy)
            print('  => zidx0_recs =',zidx0_recs)
            exit(0)

    ### if len(idxBuoy) > 1
    #
    return nbROK, zidx0_recs




def ValidCnsctvRecordsBuoy( time_min, kidx, ptime0, pBIDs0, pidx_ignore, dt_expected, devdtNom ):
    '''
    LOLO: add test to see if time vector we return is increasing!!! and nothing stupid / boundaries!!!

         * Analysis of the time records for this particular buoy...
            => Must cut off the series of the buoys as soon as its dt is too far
               from the nominal time step:
           => based on the initial time for this particular buoy:
              - construct the ideal expected `ztime` (`ztime_ideal`) based on nominal dt
              - dezing tout ce qui s'eloigne trop de ce ztime_ideal !
       Input:
                * time_min: all buoys considered should exist at and after this time, not before!!! epoch time in [s]
                * kidx   : the indice of the point we are dealing with (in the frame of original raw data)
                * ptime0 : time array as in raw data
                * pBIDs0 : IDs array as in raw data
                * dt_expected: expected time gap between 2 consecutive records of a buoy [s]
                * devdtNom: overshoot tolerance for `dt_expected` [s]
       Returns:
               * nbROK   : number of valid consecutive records for this buoy
               * idx0_id : array of location indices (in the raw data arrays) for these valid records of this buoy
               * ztime   : array of dates associated with all these records [s]
    '''
    from .util import epoch2clock as ep2c
    #
    (idx_buoy,   ) = np.where( pBIDs0 == pBIDs0[kidx] )
    (idx_exclude,) = np.where( ptime0 < time_min )
    idx_keep0      = np.setdiff1d( idx_buoy,  idx_exclude ) ; # keep the values of `idx_buoy` that are not in `idx_exclude`
    idx_keep       = np.setdiff1d( idx_keep0, pidx_ignore ) ; # keep the values of `idx_keep0` that are not in `pidx_ignore`
    del idx_exclude, idx_buoy, idx_keep0
    #
    ztime  = ptime0[idx_keep] ; # all time records for this particular buoy
    if np.any( ztime<=time_min ):
        print('ERROR: [ValidCnsctvRecordsBuoy] => `np.any( ztime<=time_min )` !!!!'); exit(0)
    #
    nbR1b = len(idx_keep)      ; # n. of time records for this particulat buoy
    #
    nbROK = nbR1b
    #
    # We cut the series at the first occurence of a dt (time between 2 consec. pos.) > `devdtNom`
    ztime_ideal = np.array( [ ztime[0]+float(i)*float(dt_expected) for i in range(nbR1b) ], dtype=float )
    vtdev = np.abs(ztime - ztime_ideal)
    if np.any(vtdev > devdtNom):
        #print('LOLO: vtdev[:]/3600. = ',vtdev[:]/3600.)
        (indFU,) = np.where(vtdev > devdtNom)
        nbROK = np.min(indFU) ; # yes! no -1 !!!
        #print('LOLO => nbROK =',nbROK)
    #
    if nbROK < nbR1b:
        # Update with only keeping acceptable time records (#fixme: for now only those until first fuckup)
        idx_keep = idx_keep[0:nbROK]
        ztime   =   ztime[0:nbROK]
    #
    return nbROK, idx_keep, ztime




def mergeNPZ( list_npz_files, t_ref, cf_out='merged_file.npz', iverbose=0 ):
    '''
       Merge several npz files of the "considered identical" date into a single one!
        * t_ref: reference time for these files (epoch UNIX) [s]
    '''
    from .util import epoch2clock as ep2c

    nbf = len(list_npz_files)

    # First round to check the number of points in each file
    vit, vNbP = [], []
    for cf in list_npz_files:
        with np.load(cf) as data:
            it = int( data['itime'] ) ; # because otherwize it's an array of size 1 ?
            vit.append(it)
            npf = len(data['vids'])
            vNbP.append(npf)
        if iverbose>0: print('  '+cf+' => time ='+ep2c(it)+' | '+str(npf)+' points!')
    #
    # For merged file:
    itime_mean = int( round(np.mean(vit),0) )
    nP = np.sum(vNbP)
    if iverbose>0: print(' vNbP =', vNbP,'=>',nP,'points in total!, time =',ep2c(itime_mean))

    vtime  = np.zeros(nP)
    vx, vy = np.zeros(nP), np.zeros(nP)
    vlon, vlat = np.zeros(nP), np.zeros(nP)
    vids   = np.zeros(nP, dtype=int)

    nPmax = np.max(vNbP)
    xids   = np.zeros((nbf,nPmax),dtype=int) - 999

    jf=0
    i1, i2 = 0, 0
    for cf in list_npz_files:
        npf = vNbP[jf]
        i2=i2+npf
        with np.load(cf) as data:
            vtime[i1:i2]         = data['vtime']
            vx[i1:i2], vy[i1:i2] = data['vx'], data['vy']
            vlon[i1:i2], vlat[i1:i2] = data['vlon'], data['vlat']
            vids[i1:i2]          = data['vids']
        #
        xids[jf,:npf] = vids[i1:i2]
        #
        i1=i1+npf
        jf=jf+1

    # There might be IDs present more than once (that should not happen if initial scrips was good?)
    vids_u, idxvu = np.unique(vids, return_index=True )

    if len(vids_u) < nP:
        print(' WARNING: [util.mergeNPZ] => some IDs are identical :(',nP-len(vids_u),'of them...')

        # The function that used to remove these duplicates, `ExcludeMultiOccurences()`, does not exist
        # anymore in `mojito` (replaced by `EMO2()`, which has other arguments). Before, this branch
        # crashed with a `NameError`; now we stop with a clear message. The old code is kept below,
        # commented, until it is ported to `EMO2()`:
        from .util import printEE
        printEE('[mergeNPZ]: duplicate IDs found, and `ExcludeMultiOccurences()` no longer exists => port this to `EMO2()`!')
        #vids_ref = vids.copy()
        #vidx     = np.arange(nP)
        #nP, zidx = ExcludeMultiOccurences( vids, vtime, vids_ref, vidx, t_ref )
        #vids  = vids_ref[zidx]
        #vtime = vtime[zidx]
        #vx    = vx[zidx]
        #vy    = vy[zidx]
        #vlon  = vlon[zidx]
        #vlat  = vlat[zidx]
        #del vids_ref, vidx, zidx

    if ep2c(itime_mean) != ep2c(t_ref):
        print(' WARNING: [util.mergeNPZ] => `epoch2clock(itime_mean) != epoch2clock(t_ref)` !!!')

    # Time to save in the new npz file:
    if iverbose>0: print('  [util.mergeNPZ] ==> saving merged files into '+cf_out+' !')
    np.savez_compressed( cf_out, itime=itime_mean, date=ep2c(itime_mean), Npoints=nP, vids=vids,
                         vtime=vtime, vx=vx, vy=vy, vlon=vlon, vlat=vlat,  )
    return 0





def EMO2( pIDs, ptime, pIDsRef0, ptimeRef0, pidx0, binTctr, dtWin, criterion='nearest', iverbose=0 ):
    '''

                        "  Exclude Muti-Occurences of a given buoy under a given time period"

         For many possible reasons the same buoy ID can have multiple time-position occurences in a given time bin
         (especially in the case of a long time bin, > 3 days)
         => we need to keep only one of these occurences of the most approriate location within this time bin
         => one of the selection process is too look which of these multi-occuring positions is more promising
            in terms of upcomming position after about 3 days (`dt0_RGPS`) !
    INPUT:
            * pIDs     : 1D array of integers containing buoy IDs with possible multi-occurence of certain IDs
            * ptime    : 1D array of real containing epoch time date associated to each buoy [s] (UNIX time)
            * pIDsRef0 : 1D array of integers containing buoy IDs the "0" reference
            * pidx0    : 1D array of integers containing indices that do this: pIDs == pIDsRef0[pidx0]
            * binTctr  : time at center of time bin/range we are dealing with [s] (UNIX time)
            * dtWin    : (dt_min,dt_max) window [s] for an acceptable successor: `dt_min < dt < dt_max`, normally
                         `(cfg.rc_dt_pair_min, cfg.rc_dt_pair_max)` (before, a symmetric tolerance `devdtNom`
                         around `dt0_RGPS` could be given instead: removed)
            * criterion: criterion used to decide which of the multi-occurence of the same buoy within the time bin/range should stay!
                         - 'nearest' => keep the occurence closest to that of center of time bin
                         - 'first'  => keep the occurence closest to begining of time bin
                         - 'last'   => keep the occurence closest to the end of time bin
                         - 'successors' => keep the occurence that is the most likely to have an appropriate successor in time

    RETURN:
            Updated (or not) `pidx0` and its length

            `pIDs`, `ptime` and `pidx0` have the same length!

    '''
    if not criterion in ['nearest','first','last']:
        print('ERROR [EMO2]: criterion "'+criterion+'" is unknown!')
        exit(0)
    #
    if np.shape(ptimeRef0) != np.shape(pIDsRef0):
         print('ERROR [EMO2]: `ptimeRef0` has a wrong shape!', np.shape(ptimeRef0))
         exit(0)
    if np.sum(np.abs(ptimeRef0[pidx0] - ptime)) != 0:
        print('ERROR [EMO2]: `ptimeRef0[pidx0]` not equal to `ptime` !')
        exit(0)
    #
    (Nok0,) = np.shape(pIDs)
    if np.shape(ptime)!=(Nok0,):
        print('ERROR [EMO2]: `np.shape(ptime)!=np.shape(pIDs)`!'); exit(0)
    if np.shape(pidx0)!=(Nok0,):
        print('ERROR [EMO2]: `np.shape(pidx0)!=np.shape(pIDs)`!'); exit(0)

    # Unique buoys ?
    _, idxU = np.unique(pIDs, return_index=True)
    NokU    = len(idxU) ; # NokU is the number of buoys once multi-occurences are removed!
    np2rm   = Nok0-NokU

    if np2rm>0:
        if iverbose>0: print('    * [EMO2] => ',NokU,'unique buoy IDs in array featuring ',Nok0,' buoy IDs! => '+str(np2rm)+' points to exclude!')
        #
        idxOKU = pidx0[idxU] ; # because `idxU` are indices in the `pIDs` world, not in the original `pIDsRef0` world...
        # Indices of the multi-occurences:
        idxMO = np.setdiff1d( pidx0, idxOKU ) ; # keep the values of `pidx0` that are not in `idxOKU`
        del idxOKU
        zIDsMO = np.unique( pIDsRef0[idxMO] ); # unique IDs of the buoys that exist more than once in current time bin...
        #
        # Analysis:
        idxRMall = []
        for jMO in zIDsMO:
            (idxMlt,) = np.where(pIDs==jMO)
            #
            # ----------------
            idxMlt0 = pidx0[idxMlt]
            isuccess = np.zeros(len(idxMlt),dtype='i1') ; # "1" if an acceptable successor was found for this point 0 otherwize
            #
            jm = 0
            for idx0 in idxMlt0:
                zt0 = ptimeRef0[idx0]
                (idxFuture0,) = np.where( (pIDsRef0==jMO) & (ptimeRef0>zt0) )
                if len(idxFuture0)>0:
                    # Acceptable successor: any future position inside the `dt` window:
                    zdtF = ptimeRef0[idxFuture0] - zt0
                    if np.any( (zdtF > dtWin[0]) & (zdtF < dtWin[1]) ):
                        isuccess[jm] = 1
                jm += 1
            #
            NpS = np.sum(isuccess)
            if NpS == 0:
                # No candidate, none of the multi positions of this buoy has a possible good successor in time :(
                # => keep the time position closest to the center of bin...
                # In the end it does not really matter which one we keep since no good successor
                # means it won't be used later...
                #jk = np.argmin( ptime[idxMlt] )
                jk = np.argmin(np.abs(ptime[idxMlt]-binTctr))
                #
            else:
                # Nps > 0 !
                (iis,) = np.where(isuccess==1)
                if NpS == 1:
                    # Only 1 of the multi positions of this buoy has a possible good successor in time :)
                    # => obviously the one we pick
                    jk = iis[0]
                    #
                else:
                    # More than 1 of the multi positions of this buoy has a possible good successor in time :)
                    # => we have to pick one of them based on the specified criterion
                    if   criterion=='nearest':
                        jk = iis[ np.argmin(np.abs(ptime[idxMlt[iis]]-binTctr)) ]
                    elif criterion=='first':
                        jk = iis[0]
                    elif criterion=='last':
                        jk = iis[-1]
            # ----------------
            #
            idxRM = np.setdiff1d( idxMlt, [idxMlt[jk]] ) ; # exclude `idxMlt[jk]` from `idxMlt`
            idxRMall.extend( pidx0[idxRM] ) ; # add to exclusion list, once converted to `pidx0` frame!
        #
        if len(idxRMall)!=np2rm:
            print('ERROR [EMO2]: `len(idxRMall)!=np2rm`', len(idxRMall), np2rm) ; exit(0)
        #
        pidx0 = np.setdiff1d( pidx0, idxRMall ) ; # exclude `idxRMall` from `pidx0`
        Nok0 = len(pidx0)
        if iverbose>0: print('    * [EMO2] => excluded '+str(np2rm)+' pt. of time bin due to multi-occur. of same buoy ID! (criterion='+criterion+')')
    else:
        if iverbose>0: print('    * [EMO2] => no suppression to perform...')
    #
    return Nok0, pidx0






def BatchTimeSanityCheck( cbtch, ptim, pmsk, pBpR, tdev_max, pTbin_bounds, lAllRecs=True, iverbose=0):
    from .util import StdDev
    '''
       * cbtch: string to identufy current batch
       * ptim:  2D masked time array  (NRmax,NvB) or original RGPS time positions [s]
       * pmsk:  2D mask array (NRmax,NvB) for canceled points (int)
       * pBpR:  1D (NRmax) array of the number of buoys alive at each record (int)
       * tdev_max: max authorized time deviation from the mean for a buoy [s]
       * pTbin_bounds: array (NRmax,2) of bounds of time bin in which each record was IDed (2 records can be in the same time bin if dt_bin was big !!!)
       * lAllRecs: if True (old behavior) the "too far from the mean time" test is done at every record,
                   if False only at the 1st record (needed when the accepted `dt` window between the 2 records
                   is wide, like 64h-100h: the 2nd-record times are then spread on purpose (~72h and ~94h successors),
                   and the test would remove most of the ~94h ones again)
    '''
    # Now, in each record of the batch we should exclude buoys which time position is not inside the expected time bin
    # or is just too far away from the mean of all buoys
    # => if such a buoy is canceld at batch # k, it should also be canceled at following records
    (NRmax,nB) = np.shape(ptim)
    #if np.shape(pVTb)!=(NRmax,3):
    #    print('ERROR [BatchTimeSanityCheck]: wrong shape for `pVTb`',np.shape(pVTb)); exit(0)
    if np.shape(pmsk)!=(NRmax,nB):
        print('ERROR [BatchTimeSanityCheck]: wrong shape for `pmsk`',np.shape(pmsk)); exit(0)
    if np.shape(pBpR)!=(NRmax,):
        print('ERROR [BatchTimeSanityCheck]: wrong shape for `pBpR`',np.shape(pBpR)); exit(0)
    #
    zmsk = pmsk.copy()
    zBpR = pBpR.copy()
    #for jr in range(NRmax):
    #    print('SUMMARY BEFORE/ rec.',jr,': zBpR[jr], sum(zmsk[jr,:]) =',zBpR[jr], np.sum(zmsk[jr,:]))
    #
    kFU = 0
    if iverbose>0: print('  * [BTSC]: time location sanity test and fix for batch #'+str(cbtch))
    for jrec in range(NRmax):
        # At this record, the time position of all buoys of this batch is: ztim[jrec,:]
        t_mean = np.mean(ptim[jrec,:])
        rStdDv = StdDev(t_mean, ptim[jrec,:])
        zadiff = np.abs(ptim[jrec,:]-t_mean)
        zdtworse = np.max(zadiff)/3600.
        if iverbose>0:
            from .util import epoch2clock as ep2c
            print('  * [BTSC]: rec #',jrec,'of this batch:')
            print('  * [BTSC]: mean time for this record is:',ep2c(t_mean))
            print('  * [BTSC]: bounds of time bin used:',ep2c(pTbin_bounds[jrec,0]), ep2c(pTbin_bounds[jrec,1]))
            #print('  * [BTSC]: bin used (lb,c,hb) =>',ep2c(pVTb[jrec,1])+' | '+ep2c(pVTb[jrec,0])+' | '+ep2c(pVTb[jrec,2]))
            print('  * [BTSC]: standard Deviation =',round(rStdDv/3600.,3),' hours!, nb of buoys ='+str(np.sum(zmsk[jrec,:])))
            print('  * [BTSC]:  ==> furthest point is '+str(round(zdtworse,2))+'h away from mean! Max dev. allowed =',round(tdev_max/3600.,2),'h')
        
        ## Outside of the bin?
        if t_mean<pTbin_bounds[jrec,0] or t_mean>pTbin_bounds[jrec,1]:
            print(' ERROR [BatchTimeSanityCheck]: mean time for selected points does not fall inside expected bin!!!')
            exit(0)
        ## => mind that with wide time bins the second record can still be inside the first bin !!!
        ##zoutside = (ptim[jrec,:]<pVTb[jrec,1]) | (ptim[jrec,:] > pVTb[jrec,2])
        #zoutside = (ptim[jrec,:]<pVTb[0,1]) | (ptim[jrec,:] > pVTb[jrec,2]) ; # => using 0 rather than jrec in `pVTb` !!!
        #lOutside = np.any( zoutside )
        #if lOutside:
        #    print(' ERROR [BatchTimeSanityCheck]: the time position of some buoys are outside of what seems reasonable!!!')
        #    (idx_rmO,) = np.where( zoutside )
        #    print('  * [BTSC]: =>  jrec, ptim[jrec,idx_rmO] =', jrec, np.array( [ ep2c(ptim[jrec,i]) for i in idx_rmO ] ) )
        #    print('  * [BTSC]: => pVTb[0,1], pVTb[jrec,1]',ep2c(pVTb[0,1]), ep2c(pVTb[jrec,1]))
        #    print('  * [BTSC]: =>     pVTb[jrec,2]', ep2c(pVTb[jrec,2]))
        #    exit(0)
        #    #(idx_rmO,) = np.where( zoutside )
        #    #if np.sum(zmsk[jrec:,idx_rmO])>0:
        #    #    if iverbose>0:
        #    #        print(' WARNING [BatchTimeSanityCheck]: the time position of some buoys are outside of that of the expected time bin!!!')
        #    #        print('  * [BTSC]: ==> we have to cancel '+str(len(idx_rmO))+' points / '+str(np.sum(zmsk[jrec,:])))
        #    #    jr = jrec
        #    #    if jrec<2:
        #    #        kFU += 1 ; # => means fields will be shrinked later on...
        #    #        jr=0  ; # if 2nd record (jrec=1) to be canceled then the 1st record becomes useless!
        #    #    zmsk[jr:,idx_rmO] = 0 ; # This and following records!!!

        # Too far from the mean? (only at the 1st record if `lAllRecs==False`)
        idx_rmB = []
        lTooFar = np.any(zadiff>tdev_max) and ( lAllRecs or jrec==0 )
        if lTooFar:
            (idx_rmB,) = np.where( zadiff>tdev_max )
            if np.sum(zmsk[jrec:,idx_rmB])>0:
                if iverbose>0:
                    print('  * [BTSC]: WARNING: the time pos. of some buoys too far from time mean of all buoys of this record of this batch!')
                    print('  * [BTSC]: ==> we have to cancel '+str(len(idx_rmB))+' points / '+str(np.sum(zmsk[jrec,:])))
                jr = jrec
                if jrec<2:
                    kFU += 1 ; # => means fields will be shrinked later on...
                    jr=0  ; # if 2nd record (jrec=1) to be canceled then the 1st record becomes useless!
                #zBpR[jr:] = zBpR[jr:] - len(idx_rmB)
                zmsk[jr:,idx_rmB] = 0
    #
    for jr in range(NRmax):
        zBpR[jr] = np.sum(zmsk[jr,:])
        #print('SUMMARY AFTER/ rec.',jr,': zBpR[jr], sum(zmsk[jr,:]) =',zBpR[jr], np.sum(zmsk[jr,:]))


    #for jr in range(NRmax):
    #    if zBpR[jr] != np.sum(zmsk[jr,:]):
    #        print('ERROR [BatchTimeSanityCheck()]: `zBpR[jr] != np.sum(zmsk[jr,:])`',zBpR[jr], np.sum(zmsk[jr,:]))
    #        exit(0)

    return kFU, zmsk, zBpR




def ScanBatchesRGPS( idt1, idt2, dt_bin_sec, Nb, vIDsU0, vtime0, vIDs0, vlat0, vlon0, NbtchMax=200, idebug=0 ):
    '''
       Finds the "batches" in the RGPS data: this is the code of the `__main__` of `rgps/00_scan_batches.py`,
       moved here without any change in the logic, so that it can be called from a single driver script
       (no intermediate npz file is needed any longer, but the caller can still save the result).

       A batch is a time bin (width `dt_bin_sec`) in which at least `cfg.nc_min_buoys_in_batch` buoys have:
        * one position inside the bin (the nearest to the bin center if several),
        * a valid upcoming position (`ValidUpComingRecord()`), i.e. exactly 2 consecutive records,
        * an initial position far enough from the coast (if `cfg.lc_cancelShore`).

       `config.initialize()` must have been called by the caller before (it sets all the `cfg.*` values used here).

       Input:
        * idt1, idt2:  start & end of the period of interest ([s] UNIX epoch time)
        * dt_bin_sec:  width of the time bins used for the scanning [s]
        * Nb, vIDsU0, vtime0, vIDs0, vlat0, vlon0: the RGPS data as returned by `LoadData4TimeRange()`
                       for the same period `idt1,idt2`
        * NbtchMax:    upper bound guess for the number of batches (only to dimension work arrays)

       Returns the same things that `00_scan_batches.py` saved into its npz file:
        * vTbin:    (NTbin,3) time bins: center, lower bound, upper bound [s]
        * Nbatches: number of batches found
        * ZNB_ini:  (Nbatches) number of valid buoys in each batch
        * ZjtBinN:  (Nbatches) index of the time bin (in `vTbin`) where each batch starts
        * ZIDs:     (Nbatches,NbuoysMax) masked array of the buoy IDs of each batch
        * ZNRc:     (Nbatches,NbuoysMax) masked array of the number of valid consecutive records of each buoy
        * ZIX0:     (Nbatches,NbuoysMax,2) indices (in the `*0` data arrays) of the 2 records of each buoy (-999 if none)
    '''
    from .         import config as cfg
    from .util     import epoch2clock, TimeBins4Scanning, Dist2Coast
    from .ncio     import LoadDist2CoastNC

    # Load `distance to coast` data:
    vlon_dist, vlat_dist, xdist = LoadDist2CoastNC( cfg.fdist2coast_nc )

    # Window of accepted time intervals `dt` between the 2 positions of a buoy (see `config.py`):
    zdtWin = ( cfg.rc_dt_pair_min, cfg.rc_dt_pair_max )
    print('\n *** Accepted time interval between the 2 positions of a buoy: '
          +str(zdtWin[0]/3600.)+'h < dt < '+str(zdtWin[1]/3600.)+'h')

    # Build binning time axis:
    NTbin, vTbin = TimeBins4Scanning( idt1, idt2, dt_bin_sec, iverbose=idebug-1 )

    # Arrays along batches and buoys:
    # In the following, both NbtchMax & Nb are excessive upper bound values....
    VjtBinN = np.zeros( NbtchMax     ,    dtype=int) - 999 ; # index that accesses the relevant time bin for the batch
    VNB_ini = np.zeros( NbtchMax,         dtype=int) - 999 ; # n. of valid buoys at inititialization of each batch
    XIDs    = np.zeros((NbtchMax, Nb),    dtype=int) - 999 ; # stores buoys IDs in use in a given batch
    XNRc    = np.zeros((NbtchMax, Nb),    dtype=int) - 999 ; # stores the number of records for each buoy in a given batch
    Xmsk    = np.zeros((NbtchMax, Nb),    dtype='i1')      ; # tells if given buoy of given batch is alive (1) or dead (0)
    XIX0    = np.zeros((NbtchMax, Nb, 2), dtype=int) - 999 ;

    # Loop along all the time bins, a time bin with enough valid buoys becomes a new batch:
    ibatch = -1
    for jt in range(NTbin):
        #
        rTc = vTbin[jt,0] ; # center of the current time bin
        rTa = vTbin[jt,1] ; # begining of the current time bin
        rTb = vTbin[jt,2] ; # end of the current time bin
        #
        print('\n *** Selecting point pos. that exist at '+epoch2clock(rTc)+' +-'+str(int(dt_bin_sec/2./3600))+
              'h => between',epoch2clock(rTa),'&',epoch2clock(rTb) )

        # All the valid positions inside this time bin:
        (idxOK0,) = np.where( (vtime0>=rTa) & (vtime0<rTb) & (vIDs0.data>=0) )

        zIDsOK0 = vIDs0[idxOK0]
        ztimOK0 = vtime0[idxOK0]
        Nok0 = len(idxOK0)
        print('     => after "inside time bin" selection: '+str(Nok0)+' pos. involving '+str(len(np.unique(zIDsOK0)))+' different buoys!')

        if Nok0>0:
            # If the width of the time bin is large enough (normally>3days),
            # the same buoy (ID) can have more than 1 position during the time bin,
            # => need to keep only one position:
            Nok0, idxOK0 = EMO2( zIDsOK0, ztimOK0, vIDs0, vtime0, idxOK0, rTc, criterion='nearest',
                                 dtWin=zdtWin, iverbose=1 )
            del zIDsOK0, ztimOK0
            print('     => after "multi-occurence" exclusions: '+str(Nok0)+' pos. involving '+str(len(np.unique(vIDs0[idxOK0])))+' different buoys!')

            # Sanity check: each buoy must now appear only once in this time bin:
            idxOK  = idxOK0
            Nok    = len(idxOK)
            zIDsOK = vIDs0[idxOK] ; # the buoys IDs we work with
            if len(np.unique(zIDsOK)) != Nok:
                print('ERROR: `unique(zIDsOK) != Nok` => `ExcludeMultiOccurences()` did not do its job :('); exit(0)

            if idebug>0:
                # Sanity check: if any of the buoys found here do not belong to the whole-period reference buoy list `vIDsU0`:
                vOUT = np.setdiff1d( zIDsOK, vIDsU0) ; # keep the values of `zIDsOK` that are not in `vIDsU0`
                if len(vOUT)!=0:
                    print('ERROR: the IDs of '+str(len(vOUT))+' buoys involved in this date range bin are not refenced in `vIDsU0` !!!')
                    print(' ==>', vOUT)
                    exit(0)
                print('     => '+str(Nok)+' buoys still in the game! ('+str(Nok0-Nok)+' removed because index already in use...)')

            NBinBtch  = 0  ; # number of buoys in the batch
            iBcnl_CR  = 0  ; # counter for buoys excluded because of consecutive records...
            iBcnl_DC  = 0  ; # counter for buoys excluded because of excessive proximity to coastline

            if Nok >= cfg.nc_min_buoys_in_batch:

                ibatch += 1 ; # that's a new batch
                if idebug>0: print('    => this date range is potentially the first of batch #'+str(ibatch)+', with '+str(Nok)+' buoys!')

                # Now, loop on all the remaining point positions involved in this time bin,
                # and keep the buoys that have exactly 2 valid consecutive records and are not too close to land:
                jb = -1              ; # buoy index
                for jidx in idxOK:

                    jb += 1

                    jID = vIDs0[jidx]

                    nbRecOK, idx0VUCR = ValidUpComingRecord( rTa, jidx, vtime0, vIDs0, dtWin=zdtWin )
                    # * nbRecOK : number of valid consecutive records for this buoy
                    # * idx0VUCR : array of location indices (in the raw data arrays) for these valid records of this buoy, including the present
                    #              `jidx` index at first position !

                    if nbRecOK == 2:
                        #
                        lOkDC = True
                        if cfg.lc_cancelShore:
                            # We want the buoy to be located at least `cfg.nc_MinDistFromLand` km off the coast
                            it1 = idx0VUCR[0]    ; # initial position for the buoy
                            rd_ini = Dist2Coast( vlon0[it1], vlat0[it1], vlon_dist, vlat_dist, xdist )
                            lOkDC = ( rd_ini > cfg.nc_MinDistFromLand )
                            del it1, rd_ini
                        #
                        if lOkDC:
                            NBinBtch += 1   ; # this is another valid buoy for this batch
                            Xmsk[ibatch,jb] = 1                ; # flag for valid point
                            XIDs[ibatch,jb] = jID              ; # keeps memory of select buoy
                            XNRc[ibatch,jb] = nbRecOK          ; # keeps memory of n. of "retained" consec. records
                            XIX0[ibatch,jb,:nbRecOK] = idx0VUCR[:nbRecOK] ; # indices for these valid records of this buoy
                        else:
                            iBcnl_DC += 1
                        #
                    else:
                        iBcnl_CR += 1
                    #
                ### for jidx in idxOK

                if Nok-NBinBtch != iBcnl_CR+iBcnl_DC:
                    print('ERROR: `ok-NBinBtch != iBcnl_CR+iBcnl_DC` !!!',Nok-NBinBtch, iBcnl_CR+iBcnl_DC)
                    exit(0)
                #
                print('  *** '+str(Nok-NBinBtch)+' buoys were canceled:')
                print('         => '+str(iBcnl_CR)+' for not having a reasonable upcomming position in time! (criterion: '
                      +str(zdtWin[0]/3600.)+'h < dt < '+str(zdtWin[1]/3600.)+'h)')
                if cfg.lc_cancelShore:
                    print('         => '+str(iBcnl_DC)+' for being excessively close to land! (d < '
                          +str(int(cfg.nc_MinDistFromLand))+'km)')
                else:
                    print('  *** Distance to coast is not a cause for concern as `lc_cancelShore==False` !')

                # Confirm the batch only if enough buoys survived, otherwise forget it (rewind the batch counter):
                if NBinBtch >= cfg.nc_min_buoys_in_batch:
                    print('   +++ C O N F I R M E D   V A L I D   B A T C H   #'+str(ibatch)+' +++ => selected '+str(NBinBtch)+' buoys!')
                    VNB_ini[ibatch] = NBinBtch
                    VjtBinN[ibatch] = jt
                else:
                    print('  * Well, this batch did not make it through the selection process... :(')
                    Xmsk[ibatch,:] = 0
                    XIDs[ibatch,:] = -999
                    XNRc[ibatch,:] = -999
                    XIX0[ibatch,:,:] = -999
                    ibatch = ibatch - 1 ; # REWIND!
                    if idebug>0: print('    => this was not a batch! So back to batch #'+str(ibatch)+' !!!')

            ### if Nok > cfg.nc_min_buoys_in_batch

        else:
            print(' ==> no points to be found inside this period !!!')
        ### if Nok0>0
        print('')

    ### for jt in range(NTbin)

    Nbatches   = ibatch+1
    Nbuoys_max = np.max(VNB_ini)
    Ncsrec_max = np.max(XNRc) ; # maximum number of valid consecutive records for a buoy

    if Ncsrec_max != 2:
        print('ERROR: `Ncsrec_max != 2` !'); exit(0)

    # Now that we know how many batches and what is the maximum possible number of buoys into a batch,
    # we can reduce the arrays:
    ZjtBinN = np.zeros( Nbatches             , dtype=int) - 999
    ZNB_ini = np.zeros( Nbatches             , dtype=int) - 999
    ZIDs    = np.zeros((Nbatches, Nbuoys_max), dtype=int) - 999 ; # Stores the IDs used for a given batch...
    ZNRc    = np.zeros((Nbatches, Nbuoys_max), dtype=int) - 999 ; # Stores the number of records
    Zmsk    = np.zeros((Nbatches, Nbuoys_max), dtype='i1')
    ZIX0    = np.zeros((Nbatches, Nbuoys_max, Ncsrec_max), dtype=int) - 999

    for js in range(Nbatches):
        (indOK,) = np.where(Xmsk[js,:]==1)
        NvB=VNB_ini[js]
        if len(indOK) != NvB:
            print('ERROR: len(indOK) != NvB !!!'); exit(0)
        #
        ZjtBinN[js]     = VjtBinN[js]
        ZNB_ini[js]     = VNB_ini[js]
        Zmsk[js,:NvB]   = Xmsk[js,indOK]
        ZIDs[js,:NvB]   = XIDs[js,indOK]
        ZNRc[js,:NvB]   = XNRc[js,indOK]
        ZIX0[js,:NvB,:] = XIX0[js,indOK,:Ncsrec_max]

    del Xmsk, VNB_ini, VjtBinN, XIDs, XNRc, XIX0

    # Masking arrays (same as in `00_scan_batches.py`: `ZIX0` keeps -999 where there is no buoy):
    ZIDs = np.ma.masked_where( Zmsk==0, ZIDs )
    ZNRc = np.ma.masked_where( Zmsk==0, ZNRc )
    for jr in range(Ncsrec_max):
        ZIX0[:,:,jr] = np.ma.masked_where( Zmsk==0, ZIX0[:,:,jr] )
    del Zmsk

    batchSummaryRGPS( vTbin, ZNB_ini, ZjtBinN, ZIDs, ZNRc)

    return vTbin, Nbatches, ZNB_ini, ZjtBinN, ZIDs, ZNRc, ZIX0



def BatchCloud2Rec( jS, vTbin, ZNB_ini, ZjtBinN, ZIDs, ZNRc, ZIX0, vtime0, vlat0, vlon0, vykm0, vxkm0,
                    max_t_dev_allowed_in_bin, iplot=0, idebug=0 ):
    '''
       Builds the 2-record cloud of points of batch #`jS`: this is the code of the loop on batches of the
       `__main__` of `rgps/01_selection_xy.py`, moved here without any change in the logic.
       Instead of writing the `nc/SELECTION_RGPS_S<jS>_*.nc` file, it returns a `Cloud2R` object with the
       same content as what was read back from this file by the next script.

       `config.initialize()` must have been called by the caller before (it sets all the `cfg.*` values used here).

       Input:
        * jS: index of the batch
        * vTbin, ZNB_ini, ZjtBinN, ZIDs, ZNRc, ZIX0: what `ScanBatchesRGPS()` returns (or what was saved
                        from it: plain arrays with -999 where there is no buoy are fine too)
        * vtime0, vlat0, vlon0, vykm0, vxkm0: the RGPS data as returned by `LoadData4TimeRange(..., l_doYX=True)`
                        for the same period as used in `ScanBatchesRGPS()`
        * max_t_dev_allowed_in_bin: inside a record, max time deviation of a point from the mean time
                        of all the points [s]
        * iplot: >0 => same figure as `01_selection_xy.py`: the buoys of the batch on the Arctic map, one
                        figure per record, `./figs/SELECTION/SELECTION_RGPS_S<jS>_dt<dtbin>_<date>.png`

       Returns:
        * a `Cloud2R` object, or `None` if the batch has to be forgotten (mean time of the buoys outside
          of the time bins), as the old script then did not write any file for this batch.
    '''
    from .         import config as cfg
    from .util     import epoch2clock, Cloud2R, SubSampCloud

    (NTbin,_) = np.shape(vTbin)

    # Same as after loading the npz file in `01_selection_xy.py`: masked values are not kept by
    # `savez/load`, so they are masked again here (no effect if the arrays are already masked):
    zIDs = np.ma.masked_where( ZIDs<0, ZIDs )
    zNRc = np.ma.masked_where( ZNRc<0, ZNRc )
    Ncsrec_max = np.max(zNRc) ; # maximum number of valid consecutive records for a buoy

    cs   = str(jS)
    vIDs = np.ma.MaskedArray.compressed( zIDs[jS,:] ) ; # valid IDs for current batch: shrinked, getting rid of masked points
    NvB  = ZNB_ini[jS]
    jt_bin = ZjtBinN[jS]
    rTc, rTa, rTb  = vTbin[jt_bin,0], vTbin[jt_bin,1], vTbin[jt_bin,2]
    zTbin_bounds = np.zeros((Ncsrec_max,2), dtype=int)
    zTbin_bounds[0,:] = [ rTa, rTb ]

    if NvB != len(vIDs): print('ERROR Z1!'); exit(0)
    print('\n *** Having a look at batch #'+cs+' initiated for time bin centered around '+epoch2clock(rTc)+' !')

    if cfg.nc_forced_batch_length:
        NCRmax = cfg.nc_forced_batch_length
    else:
        NCRmax = np.max(zNRc[jS,:]) ; # Max number of record from the buoy that has the most
        print('     ===> has '+str(NvB)+' valid buoys at start!')
        print('     ===> the buoy with most records has '+str(NCRmax)+' of them!')

    # Creating arrays specific to this batch, filled with the positions and times of its buoys
    # at their consecutive records:
    nBpR = np.zeros( NCRmax      , dtype=int) ; # number of remaining buoys at given record
    xXkm = np.zeros((NCRmax,NvB)) + FillValue
    xYkm = np.zeros((NCRmax,NvB)) + FillValue
    xlon = np.zeros((NCRmax,NvB)) + FillValue
    xlat = np.zeros((NCRmax,NvB)) + FillValue
    xtim = np.zeros((NCRmax,NvB)) + FillValue      ; # the exact time for each buoy!
    xmsk = np.zeros((NCRmax,NvB) , dtype='i1')  ; # the mask for exluding buoys that stick out in time...
    xix0 = np.zeros((NCRmax,NvB) , dtype=int)  ;

    for jb in range(NvB):
        #
        nvr = zNRc[jS,jb] ; # how many successive valid records for this buoy (at least `cfg.nc_min_cnsctv`)
        if cfg.nc_forced_batch_length:
            nvr = min( nvr, cfg.nc_forced_batch_length )
        if nvr<cfg.nc_min_cnsctv: print('ERROR Z2!'); exit(0)
        #
        xix0[0:nvr,jb] = ZIX0[jS,jb,0:nvr] ; # all consecutive point position (indices as in `*0` arrays) for thi buoy
        #
        indv = xix0[0:nvr,jb].copy()
        #
        xXkm[0:nvr,jb] = vxkm0[indv]
        xYkm[0:nvr,jb] = vykm0[indv]
        xmsk[0:nvr,jb] = 1
        xlon[0:nvr,jb] = vlon0[indv]
        xlat[0:nvr,jb] = vlat0[indv]
        xtim[0:nvr,jb] = vtime0[indv]

    # Testing time between 1st and 2nd record:
    zdt = xtim[1,:] - xtim[0,:]
    if np.any( zdt == 0. ):
        print('ERROR: some identical times between 1st and 2nd records!!!')
        (idxFU,) = np.where( zdt == 0. )
        print('  => for '+str(len(idxFU))+' points!')
        exit(0)
    del zdt

    nBpR[:] = [ np.sum(xmsk[jr,:]) for jr in range(NCRmax) ] ; # How many buoys still present at each record?
    if np.max(nBpR) != NvB: print('ERROR: max(nBpR) != NvB !'); exit(0)
    if idebug>1: print('     +++ num. of boys still present at each record of batch #'+cs+':',nBpR[:])

    # A "mean" time axis along records based on mean accross the buoys remaining at this record...
    ztim = xtim.copy()
    ztim = np.ma.masked_where( xmsk==0, ztim ) ; # otherwize the `mean` in next line would use zeros!!!!
    vtim = np.mean(ztim, axis=1) ; # average on the buoy axis, so `vtim` only dimension is records...

    # Nearest interpolation of vtim on the VTbin calendar !!!
    #    => so VT contains the mean date for all buoys at a given record but
    #       corresponding to a value taken from VTbin
    VT = np.zeros( (NCRmax,3), dtype=int )
    jr=0
    for rt in vtim:
        kp = np.argmin( np.abs(vTbin[:,0]-rt) )
        lBatchOk = ( rt>=vTbin[kp,1] and rt<vTbin[kp,2] )
        if not lBatchOk:
            print(' WARNING: could not locate mean buoy time `rt` in the identified time bin :() ')
            print('          => rt, and time bounds =', epoch2clock(rt), epoch2clock(vTbin[kp,1]), epoch2clock(vTbin[kp,2]))
            print('          => identified time bin is #'+str(kp+1)+' out of '+str(NTbin)+' in total')
            print('          ==> forget this batch!\n')
            break
        #
        if idebug>1: print('      rt =',rt,' => ',epoch2clock(rt),' => nearest of VTbin =',epoch2clock(vTbin[kp,0]))
        VT[jr,:] = vTbin[kp,:]
        if jr>=1: zTbin_bounds[jr,:] = vTbin[kp,1:]
        #
        jr+=1

    # The batch must be forgotten (the old script wrote no file for it):
    if not lBatchOk:
        return None

    # Now, in each record of the batch we should exclude buoys which time position is just too far
    # away from the mean of all buoys
    # => if such a buoy is canceld at batch # k, it should also be canceled at following records
    # The "too far from the mean time" test is done at the 2nd record only if `cfg.lc_time_chck_rec2` (see
    # `config.py`): with a wide `dt` window (like 60h-100h) the 2nd-record times are spread on purpose
    # (successors at ~72h and ~94h), so the test must then only be done at the 1st record. The quads still
    # need consistent vertex times at both records later (`rc_t_dev_cancel`), so no quad can mix a ~72h and
    # a ~94h successor:
    iFU, xmsk, nBpR = BatchTimeSanityCheck( cs, ztim, xmsk, nBpR, max_t_dev_allowed_in_bin, zTbin_bounds,
                                            lAllRecs=cfg.lc_time_chck_rec2, iverbose=2 )
    #
    del ztim

    # Sanity check: the time interval between the 2 records of each valid buoy must be inside the accepted window:
    lv  = ( xmsk[0,:]==1 ) & ( xmsk[1,:]==1 )
    zdt = xtim[1,lv] - xtim[0,lv]
    if np.any( (zdt <= cfg.rc_dt_pair_min) | (zdt >= cfg.rc_dt_pair_max) ):
        print('ERROR [BatchCloud2Rec]: some buoys have a `dt` between the 2 records outside of the accepted window!'); exit(0)
    del lv, zdt

    if iFU>0:
        # => we masked some first and/or second buoy records, so we can shrink the arrays accordingly
        (idxK0,) , (idxK1,) = np.where(xmsk[0,:]==1) , np.where(xmsk[1,:]==1)

        if len(idxK0)==0 or len(idxK1)==0:
            print('FIXME: `len(idxK0)==0 or len(idxK1)==0`')
            exit(0)

        idxK = np.unique( np.concatenate([idxK0,idxK1]) )
        NvB  = len(idxK)
        xmsk = xmsk[:,idxK]
        xXkm = xXkm[:,idxK]
        xYkm = xYkm[:,idxK]
        xlon = xlon[:,idxK]
        xlat = xlat[:,idxK]
        xtim = xtim[:,idxK]
        vIDs = vIDs[  idxK]
        #
        ztim = xtim.copy()
        ztim = np.ma.masked_where( xmsk==0, ztim ) ; # otherwize the `mean` in next line would use zeros!!!!
        vtim = np.mean(ztim, axis=1) ; # average on the buoy axis, so `vtim` only dimension is records...

    # Optional removal of the points too close to each other at the 1st record (`cfg.lc_drop_overlap`):
    if cfg.lc_drop_overlap:
        jr = 0 ; # we work with first record !!!
        (idxn,) = np.where( xmsk[jr,:]==1 )
        zcoor = np.array([ xXkm[jr,:], xYkm[jr,:] ]).T ; # for `gudhi` coord = [X,Y] !
        _, _, idx_keep = SubSampCloud( cfg.rc_Dtol_km, zcoor )
        idx_rm = np.setdiff1d( idxn, idx_keep ) ; # keep values of `idxn` that are not in `idx_keep`
        xmsk[jr:,idx_rm] = 0 ; # supressing at this time records and all those following!!!
        Nrm = len(idx_rm)
        #
        (idxK,) = np.where(xmsk[0,:]==1)
        NvB  = len(idxK)
        xmsk = xmsk[jr:,idxK]
        xlat = xlat[jr:,idxK]
        xlon = xlon[jr:,idxK]
        xYkm = xYkm[jr:,idxK]
        xXkm = xXkm[jr:,idxK]
        xtim = xtim[jr:,idxK]
        vIDs =     vIDs[idxK]
        del zcoor, idxn, idx_keep, idx_rm, idxK
        #
        print('\n *** UPDATE: "sub-sampling" cleaning at scale of '+str(cfg.rc_Dtol_km)+' km => '+str(NvB)+' buoys left to follow! ('+str(Nrm)+' removed)')

    # Name of the batch, as in the name of the `nc/SELECTION_*.nc` file of `01_selection_xy.py`: batch number,
    # width of the time bins [h] (same for all bins), bounds of the time bins of the 1st and last records
    # (at the hour precision), like 'RGPS_S000_dt6_19970101h12_19970101h18'. Used in the names of the figures:
    cdtbin_h = str( int( round( (vTbin[0,2]-vTbin[0,1])/3600. ) ) )
    cout_root = 'RGPS_S'+'%3.3i'%(jS)+'_dt'+cdtbin_h
    cdt1, cdt2 = epoch2clock(VT[0,1]).split(':')[0] , epoch2clock(VT[-1,2]).split(':')[0]
    cdt1, cdt2 = cdt1.replace('-','').replace('_','h') , cdt2.replace('-','').replace('_','h')
    cfname = cout_root+'_'+cdt1+'_'+cdt2

    # Figure of `01_selection_xy.py`: batch time evolution on the Arctic map (with the masked positions,
    # before the float32 rounding of the file, as in the old script):
    if iplot>0:
        from os import makedirs
        from .plot import ShowBuoysMap_Trec
        makedirs( './figs/SELECTION', exist_ok=True )
        kf = ShowBuoysMap_Trec( vtim, np.ma.masked_where( xmsk==0, xlon ), np.ma.masked_where( xmsk==0, xlat ),
                                cnmfig='SELECTION/SELECTION_'+cout_root, clock_res='d', NminPnts=cfg.nc_min_buoys_in_batch )

    # Build the `Cloud2R` object with EXACTLY what the next script used to read back from the
    # `SELECTION_*.nc` file (`ncSaveCloudBuoys()` then `LoadNCdataMJT(..., convention='F')`),
    # so that the results are identical to those of the old chain of scripts:
    #  * x, y, lat, lon were stored as float32 in the file => same rounding here;
    #  * the record time `vtim` (mean across buoys) was stored as an integer => same truncation here;
    #  * longitudes were put back into [0:360[ when read;
    #  * masked points were written as `FillValue` and read back as such.
    lok = ( xmsk==1 ) ; # shape (Nrec,NvB)
    def _asInFile_( px ):
        # float32 rounding, then `FillValue` where the point is masked:
        zz = np.ma.getdata(px).astype(np.float32).astype(float)
        zz[~lok] = FillValue
        return zz
    zx, zy, zlat = _asInFile_(xXkm), _asInFile_(xYkm), _asInFile_(xlat)
    zlon = np.ma.getdata(xlon).astype(np.float32)
    zlon = np.mod( zlon, np.float32(360.) ).astype(float)
    zlon[~lok] = FillValue
    ztpos = np.where( lok, np.ma.getdata(xtim), FillValue ).astype(int)
    #
    Nrec = len(vtim)
    xGC  = np.zeros((NvB,2,Nrec))
    xXY  = np.zeros((NvB,2,Nrec))
    for jr in range(Nrec):
        xGC[:,0,jr], xGC[:,1,jr] = zlon[jr,:], zlat[jr,:]
        xXY[:,0,jr], xXY[:,1,jr] =   zx[jr,:],   zy[jr,:]

    CLD = Cloud2R( vdate=np.ma.getdata(vtim).astype(int), vIDs=np.array(vIDs, dtype=int),
                   xGC=xGC, xXY=xXY, xmsk=xmsk.T.astype('i1'), xtim=ztpos.T,
                   origin='RGPS', cbatch='S'+'%3.3i'%(jS), cfname=cfname )

    print('   * Batch =',jS,' => 2-record cloud of '+str(NvB)+' points ready!')
    return CLD
