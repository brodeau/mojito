
from sys import argv, exit
from os import path ; #, environ, mkdir
import numpy as np

#from re import split
from netCDF4 import Dataset

from .util import chck4f, epoch2clock, ConvertGeo2CartesianNPSkm



tunits_default = 'seconds since 1970-01-01 00:00:00'

# Variables that must be in an RGPS input file. `x`,`y` [km] and `idstream` (+ dimension `streams`) are optional
# (the `*_traj.nc4` files do not have them): `LoadDataRGPS()` then computes `x`,`y` from `lat`,`lon`:
list_required_var_RGPS = [ 'index', 'lon', 'lat', 'time' ]

FillValue = -9999.


def SaveRGPStoNC( ncFile, ptime, pIDs, pykm, pxkm, plat, plon, pqual=[], Nstrm=None, pSid=[] ):

    (nP,) = np.shape(ptime)

    ldoQual   = ( np.shape(pqual)==(nP,) )
    ldoStream = ( Nstrm and np.shape(pSid)==(nP,) )

    with Dataset(ncFile, 'w') as ds:

        points  = ds.createDimension( "points", nP )
        if ldoStream:
            streams = ds.createDimension( "streams", Nstrm )

        time   = ds.createVariable("time", "f8", ("points",), zlib=True, complevel=9)
        x      = ds.createVariable("x", "f8", ("points",), zlib=True, complevel=9)
        y      = ds.createVariable("y", "f8", ("points",), zlib=True, complevel=9)
        lon    = ds.createVariable("lon", "f8", ("points",), zlib=True, complevel=9)
        lat    = ds.createVariable("lat", "f8", ("points",), zlib=True, complevel=9)
        index  = ds.createVariable("index", "long", ("points",), zlib=True, complevel=9)
        if ldoQual:
            # `q_flag` is stored as UNSIGNED bytes ("u1", 0-255), as in the original Kwok `.mat` files (`uint8`).
            # Before, it was stored as a signed "byte" (-128..127), so all values above 127 wrapped around
            # to negative values (v -> v-256). (Existing files can be fixed with `util/fix_qflag_nco.sh`.)
            qual   = ds.createVariable("q_flag", "u1", ("points",), zlib=True, complevel=9)
        if ldoStream:
            idstream = ds.createVariable("idstream", "byte", ("points",), zlib=True, complevel=9)
            streams = ds.createVariable("streams", "byte", ("streams",) )

        time[:] = ptime[:]
        time.setncattr('units', "seconds since 1970-01-01 00:00:00")
        time.setncattr('standard_name', "time")
        time.setncattr('long_name', "time of virtual buoy")
        time.setncattr('calendar', "standard")

        x[:] = pxkm[:]
        x.setncattr('units', "km")
        x.setncattr('long_name', "X-coordinate in Polar Stereographic projection, lon_0=-45, lat_ts=70")
        x.setncattr('standard_name', "x_coordinate")

        y[:] = pykm[:]
        y.setncattr('units', "km")
        y.setncattr('long_name', "Y-coordinate in Polar Stereographic projection, lon_0=-45, lat_ts=70")
        y.setncattr('standard_name', "y_coordinate")

        lon[:] = plon[:]
        lon.setncattr('units', "degrees_east") ; # CF standard units (was a typo: "degrees_easth")
        lon.setncattr('long_name', "longitude coordinate of virtual buoy")
        lon.setncattr('standard_name', "longitude")

        lat[:] = plat[:]
        lat.setncattr('units', "degrees_north")
        lat.setncattr('long_name', "latitude coordinate of virtual buoy")
        lat.setncattr('standard_name', "latitude")

        index[:] = pIDs[:]
        index.setncattr('long_name', "Id of virtual buoy")

        if ldoQual:
            qual[:] = pqual[:]
            qual.setncattr('long_name', "Quality flag of virtual buoy")

        if ldoStream:
            idstream[:] = pSid[:]
            idstream.setncattr('long_name', "ID of the stream the virtual buoy belongs to")

            streams[:] = np.arange(Nstrm) + 1
            streams.setncattr('long_name', "IDs of existing streams")

        ds.setncattr('title', 'RGPS trajectories')
        ds.setncattr('reference', 'Kwok, Ronald. “The RADARSAT Geophysical Processor System.” (1998).')

    print(' *** File '+ncFile+' generated!\n')

    return 0




def LoadDataRGPS( cfile, iverbose=0 ):
    '''
       Open & inspect the RGPS NetCDF input file and load the raw data
    '''
    #
    chck4f(cfile)
    with Dataset(cfile) as id_in:

        list_dim = list( id_in.dimensions.keys() )
        if not 'points' in list_dim:
            print(' ERROR [LoadDataRGPS()]: no dimensions `points` found into input file!'); exit(0)

        list_var = list( id_in.variables.keys() )
        if iverbose>0: print(' ==> variables: ', list_var, '\n')
        #
        for cv in list_required_var_RGPS:
            if not cv in list_var:
                print(' ERROR [LoadDataRGPS()]: no variable `'+cv+'` found into input file!'); exit(0)

        nP = id_in.dimensions['points'].size
        if iverbose>0: print('\n *** Total number of points in the file = ', nP)
        # Number of streams, only if the file has them (they are not used for the deformation):
        lStreams = ( 'streams' in list_dim ) and ( 'idstream' in list_var )
        nS = 0
        if lStreams:
            nS = id_in.dimensions['streams'].size
            if iverbose>0: print('\n *** Total number of streams in the file = ', nS)

        # Time records:
        ctunits = id_in.variables['time'].units
        if not ctunits == tunits_default:
            print(' ERROR [LoadDataRGPS()]: we expect "'+tunits_default+'" as units for the time record vector, yet we have: '+ctunits)
            exit(0)
        ztime = id_in.variables['time'][:]

        # Coordinates: `x`,`y` are read only if the file has both, otherwise they are computed below:
        lXY = ( 'x' in list_var ) and ( 'y' in list_var )
        if lXY:
            zx    = id_in.variables['x'][:]
            zy    = id_in.variables['y'][:]
        zlon  = id_in.variables['lon'][:]
        zlat  = id_in.variables['lat'][:]

        # Buoys' IDs:
        kBIDs    = np.zeros(nP, dtype=int)
        kBIDs[:] = id_in.variables['index'][:]

        # Buoy stream, only if the file has them (-1 for all points otherwise):
        kStrm    = np.zeros(nP, dtype='i1') - 1
        if lStreams:
            kStrm[:] = id_in.variables['idstream'][:]

    # No `x`,`y` in the file: compute them [km] from `lat`,`lon` with the North Polar Stereographic
    # projection of RGPS (`lat0=70`, `lon0=-45`). Done before the longitudes are moved to [0:360]
    # (the projection does not care, but this way we use exactly what is in the file):
    if not lXY:
        print('   * [LoadDataRGPS()]: no `x`,`y` in the file => computing them from `lat`,`lon` (RGPS North Polar Stereographic projection)')
        zy, zx = ConvertGeo2CartesianNPSkm( np.ma.getdata(zlat), np.ma.getdata(zlon) )

    zlon[:] = np.mod(zlon, 360.) ; # Longitudes in the [0:360] frame...

    return nP, nS, ztime, zy, zx, zlat, zlon, kBIDs, kStrm



def GetModelGrid( fNCmeshmask ):

    chck4f( fNCmeshmask)

    # Reading mesh metrics into mesh-mask file:
    with Dataset(fNCmeshmask) as id_mm:
        kmaskt = id_mm.variables['tmask'][0,0,:,:]
        zlonF  = id_mm.variables['glamf'][0,:,:]
        zlatF  = id_mm.variables['gphif'][0,:,:]
        zlonT  = id_mm.variables['glamt'][0,:,:]
        zlatT  = id_mm.variables['gphit'][0,:,:]
        ze1T   = id_mm.variables['e1t'][0,:,:] / 1000. ; # km
        ze2T   = id_mm.variables['e2t'][0,:,:] / 1000. ; # km

    (nj,ni) = np.shape(kmaskt)

    kmaskt = np.array(kmaskt, dtype='i1')


    zXt = np.zeros((nj,ni))
    zYt = np.zeros((nj,ni))
    zXf = np.zeros((nj,ni))
    zYf = np.zeros((nj,ni))

    # Conversion from Geographic coordinates (lat,lon) to Cartesian in km,
    #  ==> same North-Polar-Stereographic projection as RGPS data...
    zlonT = np.mod( zlonT, 360. )
    zlonF = np.mod( zlonF, 360. )
    zYt[:,:], zXt[:,:] = ConvertGeo2CartesianNPSkm(zlatT, zlonT)
    zYf[:,:], zXf[:,:] = ConvertGeo2CartesianNPSkm(zlatF, zlonF)
    del zlatF, zlonF

    # Local resolution in km (for ):
    zResKM = np.zeros((nj,ni))
    zResKM[:,:] = np.sqrt( ze1T*ze1T + ze2T*ze2T )
    del ze1T, ze2T

    return kmaskt, zlatT, zlonT, zYt, zXt, zYf, zXf, zResKM


def GetModelUVGrid( fNCmeshmask ):

    chck4f( fNCmeshmask)

    # Reading mesh metrics into mesh-mask file:
    with Dataset(fNCmeshmask) as id_mm:
        zlonV = id_mm.variables['glamv'][0,:,:]
        zlatV = id_mm.variables['gphiv'][0,:,:]
        zlonU = id_mm.variables['glamu'][0,:,:]
        zlatU = id_mm.variables['gphiu'][0,:,:]

    (nj,ni) = np.shape(zlonV)

    zXv = np.zeros((nj,ni))
    zYv = np.zeros((nj,ni))
    zXu = np.zeros((nj,ni))
    zYu = np.zeros((nj,ni))

    # Conversion from Geographic coordinates (lat,lon) to Cartesian in km,
    #  ==> same North-Polar-Stereographic projection as RGPS data...
    zlonV = np.mod( zlonV, 360. )
    zlonU = np.mod( zlonU, 360. )
    zYv[:,:], zXv[:,:] = ConvertGeo2CartesianNPSkm(zlatV, zlonV)
    zYu[:,:], zXu[:,:] = ConvertGeo2CartesianNPSkm(zlatU, zlonU)
    del zlatV, zlonV, zlatU, zlonU

    return zYv, zXv, zYu, zXu


def GetModelSeaIceConc( fNCsi3, name='siconc', krec=0, expected_shape=[] ):

    chck4f( fNCsi3)

    print('    * [GetModelSeaIceConc]: reading "'+name+'" at record '+str(krec)+' in '+fNCsi3+' !')
    with Dataset(fNCsi3) as id_si3:
        zsic   = id_si3.variables[name][krec,:,:]
        
    if len(expected_shape)>0:
        if np.shape(zsic) != expected_shape:
            print('ERROR [GetModelSeaIceConc]: wrong shape for sea-ice concentration read:',np.shape(zsic),', expected:',expected_shape)
            exit(0) ; # `exit` is imported from `sys` at the top (before: `sys.exit` with `sys` not imported => NameError)
            
    return zsic






def ncSaveCloudBuoys( cf_out, ptime, pIDs, pY, pX, pLat, pLon, mask=[], xtime=[],
                      tunits=tunits_default, fillVal=FillValue, corigin=None ):
    '''
    '''
    print('\n *** [ncSaveCloudBuoys]: About to generate file: '+cf_out+' ...')
    (Nt,) = np.shape(ptime)
    (Nb,) = np.shape(pIDs)
    #
    if Nt>1:
        if np.shape(pY)!=(Nt,Nb) or np.shape(pX)!=(Nt,Nb) or np.shape(pLat)!=(Nt,Nb) or np.shape(pLon)!=(Nt,Nb):
            print('ERROR [ncSaveCloudBuoys]: one of the 2D arrays has a wrong shape!!!')
            exit(0)
        lSaveMask = (np.shape(mask)  == (Nt,Nb))
        lSaveTime = (np.shape(xtime) == (Nt,Nb)) ; # time for each buoy!            
    else:
        if np.shape(pY)!=(Nb,) or np.shape(pX)!=(Nb,) or np.shape(pLat)!=(Nb,) or np.shape(pLon)!=(Nb,):
            print('ERROR [ncSaveCloudBuoys]: one of the 1D arrays has a wrong shape!!!')
            exit(0)
        lSaveMask = (np.shape(mask)  == (Nb,))
        lSaveTime = (np.shape(xtime) == (Nb,)) ; # time for each buoy!            
    #
    f_out = Dataset(cf_out, 'w', format='NETCDF4')
    #
    # Dimensions:
    cd_time = 'time'
    cd_buoy = 'buoy'
    f_out.createDimension(cd_time, None)
    f_out.createDimension(cd_buoy, Nb  )
    #
    # Variables:
    v_time = f_out.createVariable(cd_time,     'i4',(cd_time,))
    v_buoy = f_out.createVariable(cd_buoy,     'i4',(cd_buoy,))
    v_bid  = f_out.createVariable('id_buoy',   'i4',(cd_buoy,))
    x_lat  = f_out.createVariable('latitude' , 'f4',(cd_time,cd_buoy,), fill_value=fillVal, zlib=True, complevel=9)
    x_lon  = f_out.createVariable('longitude', 'f4',(cd_time,cd_buoy,), fill_value=fillVal, zlib=True, complevel=9)
    x_ykm  = f_out.createVariable('y_pos' ,    'f4',(cd_time,cd_buoy,), fill_value=fillVal, zlib=True, complevel=9)
    x_xkm  = f_out.createVariable('x_pos',     'f4',(cd_time,cd_buoy,), fill_value=fillVal, zlib=True, complevel=9)
    #
    v_time.units = tunits
    v_bid.units  = 'ID of buoy'
    # CF standard units, so that netCDF tools recognize latitude and longitude
    # (before: 'degrees north' and 'degrees south', the latter being wrong for a longitude):
    x_lat.units = 'degrees_north'
    x_lon.units = 'degrees_east'
    x_ykm.units    = 'km'
    x_xkm.units    = 'km'
    #
    if lSaveMask:
        v_mask = f_out.createVariable('mask',  'i1',(cd_time,cd_buoy,),                      zlib=True, complevel=9)
    if lSaveTime:
        x_tim  = f_out.createVariable('time_pos', 'i4',(cd_time,cd_buoy,), fill_value=fillVal, zlib=True, complevel=9)
        x_tim.units = tunits
    #
    v_buoy[:] = np.arange(Nb,dtype='i4')
    v_bid[:]  = pIDs[:]
    #
    if Nt>1:
        for jt in range(Nt):
            v_time[jt]  = ptime[jt]
            x_lat[jt,:] =  pLat[jt,:]
            x_lon[jt,:] =  pLon[jt,:]
            x_ykm[jt,:] =    pY[jt,:]
            x_xkm[jt,:] =    pX[jt,:]
            if lSaveMask:
                v_mask[jt,:] = mask[jt,:]
            if lSaveTime:
                x_tim[jt,:] = xtime[jt,:]
    else:
        jt = 0
        v_time[jt]  = ptime[jt]
        x_lat[jt,:] =  pLat[:]
        x_lon[jt,:] =  pLon[:]
        x_ykm[jt,:] =    pY[:]
        x_xkm[jt,:] =    pX[:]
        if lSaveMask:
            v_mask[jt,:] = mask[:]
        if lSaveTime:
            x_tim[jt,:] = xtime[:]
    #
    if corigin:
         f_out.Origin = corigin
    f_out.About  = 'Lagrangian sea-ice drift'
    f_out.Author = 'Generated with `'+path.basename(argv[0])+'` of `mojito` (L. Brodeau, 2023)'
    f_out.close()
    print('      ===> '+cf_out+' saved!')
    #
    return 0


def LoadDist2CoastNC( cNCfile, iverbose=0 ):
    #
    if iverbose>0:
        print('  +++ [util.LoadDist2CoastNC()] Loading "distance to coast" from file:')
        print('       '+cNCfile)
    chck4f(cNCfile)
    with Dataset(cNCfile) as id_in:
        vlon  = id_in.variables['lon'][:]
        vlat  = id_in.variables['lat'][:]
        xdist = id_in.variables['dist'][:,:]
    if iverbose>0: print('       => ok!\n')
        #
    return vlon, vlat, xdist



def LoadNCtimeMJT( cfile, iverbose=0 ):
    '''
       Open & inspect a `mojito-generated` NetCDF file (like that generated by `ncSaveCloudBuoys`)
       and load the time vector only !
    '''
    #
    chck4f(cfile)
    with Dataset(cfile) as id_in:

        list_dim = list( id_in.dimensions.keys() )
        if not 'time' in list_dim:
            print(' ERROR [LoadNCtimeMJT()]: no dimensions `'+time+'` found into input file!'); exit(0)
        #
        list_var = list( id_in.variables.keys() )
        if not 'time' in list_var:
            print(' ERROR [LoadNCtimeMJT()]: no variable `'+time+'` found into input file!'); exit(0)

        Nt = id_in.dimensions['time'].size

        # Time record:
        ctunits = id_in.variables['time'].units
        if not ctunits == tunits_default:
            print(' ERROR [LoadNCtimeMJT()]: we expect "'+tunits_default+'" as units for the time record vector, yet we have: '+ctunits)
            exit(0)
        ztime = id_in.variables['time'][:]

        print('    * [LoadNCtimeMJT] => reading "time" ('+str(Nt)+' records) in file '+path.basename(cfile))

    return Nt, ztime



def LoadNCdataMJT( cfile, krec=-1, lmask=False, lGetTimePos=False, convention='C', iverbose=0 ):
    '''
       Open & inspect a `mojito-generated` NetCDF file (like that generated by `ncSaveCloudBuoys`)
       and load the data

       * krec: record to extract, if krec==None => all records are extracted

    '''
    #
    list_var_needed = ['id_buoy','latitude','longitude','y_pos','x_pos']
    if lGetTimePos:
        list_var_needed.append('time_pos')

    if not convention in ['C','F']:
        print(' ERROR [LoadNCdataMJT()]: unknown indexing convention type: '+convention); exit(0)
        
    chck4f(cfile)
    with Dataset(cfile) as id_in:

        list_dim = list( id_in.dimensions.keys() )
        for cd in ['time','buoy']:
            if not cd in list_dim:
                print(' ERROR [LoadNCdataMJT()]: no dimensions `'+cd+'` found into input file!'); exit(0)

        list_var = list( id_in.variables.keys() )
        for cv in list_var_needed:
            if not cv in list_var:
                print(' ERROR [LoadNCdataMJT()]: no variable `'+cv+'` found into input file!'); exit(0)

        Nt = id_in.dimensions['time'].size
        nP = id_in.dimensions['buoy'].size
        if iverbose>0:
            print('\n *** Total number of records in the file = ', Nt)
            print('  *** Total number of buoys in the file = ', nP)

        # Time record:
        ctunits = id_in.variables['time'].units
        if not ctunits == tunits_default:
            print(' ERROR [LoadNCdataMJT()]: we expect "'+tunits_default+'" as units for the time record vector, yet we have: '+ctunits)
            exit(0)

        if krec>=0:
            idxR =  krec  ; # => `idxR` is an integer !
        else:
            # All records will be read:
            idxR = np.arange( Nt, dtype=int ) ; # => `idxR` is a vector of integers !
            
        ztime = id_in.variables['time'][idxR]

        # Buoys' IDs:
        kBIDs    = np.zeros(nP, dtype=int)
        kBIDs[:] = id_in.variables['id_buoy'][:]

        # Coordinates:
        zlat  = id_in.variables['latitude'][idxR,:]
        zlon  = id_in.variables['longitude'][idxR,:]
        zy    = id_in.variables['y_pos'][idxR,:]
        zx    = id_in.variables['x_pos'][idxR,:]
        if lmask:
            zmsk = id_in.variables['mask'][idxR,:]
        if lGetTimePos:
            ztpos = id_in.variables['time_pos'][idxR,:]

    zlon[:] = np.mod(zlon, 360.) ; # Longitudes in the [0:360] frame...

    if krec>=0:
        zGcoor = np.zeros((nP,2))
        zCcoor = np.zeros((nP,2))
        if convention=='C':
            zGcoor[:,:] = np.array([zlat,zlon]).T
            zCcoor[:,:] = np.array([ zy , zx ]).T        
        else:
            zGcoor[:,:] = np.array([zlon,zlat]).T
            zCcoor[:,:] = np.array([ zx , zy ]).T
    else:
        if convention=='C':
            zGcoor = np.zeros((Nt,nP,2))
            zCcoor = np.zeros((Nt,nP,2))
        else:
            zGcoor = np.zeros((nP,2,Nt))
            zCcoor = np.zeros((nP,2,Nt))
        for jt in range(Nt):
            if convention=='C':
                zGcoor[jt,:,:] = np.array([zlat[jt,:],zlon[jt,:]]).T
                zCcoor[jt,:,:] = np.array([  zy[jt,:] , zx[jt,:]]).T
            else:
                zGcoor[:,:,jt] = np.array([zlon[jt,:],zlat[jt,:]]).T
                zCcoor[:,:,jt] = np.array([  zx[jt,:],  zy[jt,:]]).T
                
    if convention=='F':
        if lmask: zmsk = zmsk.T
        if lGetTimePos:
            ztpos = ztpos.T
                
    if lmask:
        if lGetTimePos:
            return ztime, kBIDs, zGcoor, zCcoor, zmsk, ztpos
        else:
            return ztime, kBIDs, zGcoor, zCcoor, zmsk
    else:
        if lGetTimePos:
            return ztime, kBIDs, zGcoor, zCcoor, ztpos
        else:
            return ztime, kBIDs, zGcoor, zCcoor


def GetDimNCdataMJT( cfile ):
    '''
    '''
    chck4f(cfile)
    with Dataset(cfile) as id_in:
        list_dim = list( id_in.dimensions.keys() )
        for cd in ['time','buoy']:
            if not cd in list_dim:
                print(' ERROR [GetDimNCdataMJT()]: no dimensions `'+cd+'` found into input file!'); exit(0)
        Nt = id_in.dimensions['time'].size
        nP = id_in.dimensions['buoy'].size
        corgn = id_in.Origin
        print('   * [GetDimNCdataMJT]: total number of records in file '+cfile+' =>', Nt)
        print('   * [GetDimNCdataMJT]: max. number of buoys (at start) in file '+cfile+' =>', nP)
        print('   * [GetDimNCdataMJT]: origin of data: "'+corgn+'"')
        list_var = list( id_in.variables.keys() )
        ltimePos = ('time_pos' in list_var)
    return Nt, nP, corgn, ltimePos



def SeedFileTimeInfo( fSeedNc, iverbose=0 ):
    from re import split
    #
    cSeed = str.replace( path.basename(fSeedNc), 'SELECTION_', '' )
    cSeed = str.replace( cSeed, '.nc', '' )
    cBtch = split('_',path.basename(fSeedNc))[2]

    chck4f(fSeedNc)
    ntr, zt = LoadNCtimeMJT( fSeedNc, iverbose=iverbose )
    idate0 = zt[0]     ; cdate0 = epoch2clock(idate0)
    idateN = zt[ntr-1] ; cdateN = epoch2clock(idateN)
    print('    * [SeedFileTimeInfo] => earliest and latest time position in the SEED file: '+cdate0+' - '+cdateN)

    zdDate =  int( round( (idateN - idate0)/3600., 0 ) * 3600. )
    print('    * [SeedFileTimeInfo] => rounded time span =>',zdDate/3600.,'hours')
    idate0 =  int( round( idate0/3600., 0 ) * 3600. ) ; cdate0 = epoch2clock(idate0)
    idateN = int( idate0 + zdDate )  ; cdateN = epoch2clock(idateN)
    print('    * [SeedFileTimeInfo]  ==> will actually use rounded to the hour! => '+cdate0+' - '+cdateN)

    return idate0, idateN, cSeed, cBtch


def ModelFileTimeInfo( fModelNc, iverbose=0 ):
    #
    from re import split
    #
    with Dataset(fModelNc) as ds_mod:
        Nt = ds_mod.dimensions['time_counter'].size
        if ds_mod.variables['time_counter'].units != tunits_default:
            print('ERROR: wrong units for time calendar in file:',fModelNc)
            exit(0)
        ztime = np.array( ds_mod.variables['time_counter'][:] , dtype='i4' )
    #
    print('    * [ModelFileTimeInfo] => '+str(Nt)+' records in input MODEL file!')
    #
    idate0, idateN = np.min(ztime), np.max(ztime)
    
    print('    * [ModelFileTimeInfo] => earliest and latest time position in the MODEL file: '
          +epoch2clock(idate0)+' - '+epoch2clock(idateN))
    #
    zdDate =  int( round( (idateN - idate0)/3600., 0 ) * 3600. )
    print('    * [ModelFileTimeInfo] => rounded time span =>',zdDate/3600.,'hours')
    # Infer name of NEMO CONFIG and experiment from SI3 file:
    vn = split('_',path.basename(fModelNc))
    nconf, nexpr = vn[0], split('-',vn[1])[1]
    print('    * [ModelFileTimeInfo] => NEMO config and experiment =', nconf, nexpr)
    #
    return Nt, ztime, idate0, idateN, nconf, nexpr




def SaveDefFiles( cd_out, pDefs, dtbin_h, reskm, corigin='RGPS' ):
    '''
       Puts together the deformations of all the batches and saves them into the 3 files used by the
       PDF and scaling scripts: `def_SHR_*`, `def_DIV_*` and `def_TOT_*`. This is the code of the
       `__main__` of `gatherDef.py`, moved here without any change in the logic, working on the
       dictionaries returned by `DeformationFromQuads()` or `SelectNonOverlapQuads()` instead of files.
       New: the time interval `dt` [s] between the 2 records of each quad is also saved (`dt_point`).

       * cd_out:  folder where to save the files
       * pDefs:   list of the deformation dictionaries, one per batch, in batch order
       * dtbin_h: width of the time bins used to find the batches [hours]
       * reskm:   nominal scale [km]
       Returns: the 3 file names
    '''
    from . import config as cfg ; # `cfg.rc_day2sec` is set by `config.initialize()`, called by the caller before

    nbFiles = len(pDefs)
    if nbFiles<1:
        print('ERROR [SaveDefFiles()]: no deformation to save!'); exit(0)

    kiDate    = np.array( [ int(dd['time'])    for dd in pDefs ], dtype=int ) ; # date at which deformations were calculated
    kNbPoints = np.array( [ int(dd['Npoints']) for dd in pDefs ], dtype=int ) ; # number of points of each batch
    for dd in pDefs:
        if int(dd['reskm_nmnl']) != int(reskm):
            print('ERROR [SaveDefFiles()]: spatial scale (km) does not match that found in deformations!'); exit(0)
    nP = np.sum(kNbPoints)
    print('  ==> Total number of points:', nP)

    # Put the batches one after the other, rates in day^-1:
    ZDiv = np.concatenate( [ cfg.rc_day2sec*dd['divergence'] for dd in pDefs ] ) ; # day^-1
    Zshr = np.concatenate( [ cfg.rc_day2sec*dd['shear']      for dd in pDefs ] ) ; # day^-1
    Ztot = np.concatenate( [ cfg.rc_day2sec*dd['total']      for dd in pDefs ] ) ; # day^-1
    ZAqd = np.concatenate( [            dd['quadArea']   for dd in pDefs ] ) ; # km^2
    Zdtp = np.concatenate( [            dd['dt']         for dd in pDefs ] ) ; # s
    Zdat = np.concatenate( [ np.zeros(kNbPoints[kf], dtype=int)+kiDate[kf] for kf in range(nbFiles) ] )

    dtbin = int(dtbin_h)
    cfroot = corigin+'_dt'+str(dtbin)+'_'+str(reskm)+'km'

    # Save it for the scaling and PDFs to come (same content as before, plus `dt_point`):
    lfout = []
    for cvar, cname, ckey, zarr in [ ('SHR','shear','xshr',Zshr), ('DIV','divergence','xdiv',ZDiv),
                                     ('TOT','total','xtot',Ztot) ]:
        # (`name='total'` for `def_TOT_*`: before, `gatherDef.py` wrote `name='shear'` there by mistake)
        cf = cd_out+'/def_'+cvar+'_'+cfroot+'.npz'
        print(' *** Saving: '+cf)
        np.savez_compressed( cf, name=cname, origin=corigin, Nbatch=nbFiles, dates_batch=kiDate,
                             reskm_nmnl=reskm, dtbin=dtbin, Np=nP, quadArea=ZAqd, dates_point=Zdat,
                             dt_point=Zdtp, **{ckey:zarr} )
        lfout.append(cf)
    return lfout



def SaveDefBatch( cd_out, pDef, cbatch, dtbin_h, reskm, crdss='', corigin='RGPS' ):
    '''
       Saves the deformations of one batch into a `DEFORMATIONS_*.npz` file, with the same name and the same
       content as the files of `deformation.py` / `gatherSlctBatch.py` (read by `diags/plot_map_def.py` for maps),
       plus `dt`: (Npoints) time interval between the 2 records of each quad [s].

       * cd_out:  folder where to save the file
       * pDef:    deformation dictionary of the batch (from `geomesh.DeformationFromQuads()` or `geomesh.SelectNonOverlapQuads()`)
       * cbatch:  batch name, like 'S005'
       * dtbin_h: width of the time bins used to find the batches [hours]
       * reskm:   nominal scale [km]
       * crdss:   '' => one sub-sampling radius only: `DEFORMATIONS_RGPS_S005_dt72_40km.npz`
                  'SLCT' => several radii put together: `DEFORMATIONS_RGPS_S005_dt72_SLCT40km.npz`
       Returns: the file name
    '''
    cf = cd_out+'/DEFORMATIONS_'+corigin+'_'+cbatch+'_dt'+str(int(dtbin_h))+'_'+crdss+str(reskm)+'km.npz'
    np.savez_compressed( cf, time=pDef['time'], date=pDef['date'], Npoints=pDef['Npoints'],
                         Xc=pDef['Xc'], Yc=pDef['Yc'], X4=pDef['X4'], Y4=pDef['Y4'],
                         divergence=pDef['divergence'], shear=pDef['shear'], total=pDef['total'],
                         quadArea=pDef['quadArea'], origin=pDef['origin'], reskm_nmnl=pDef['reskm_nmnl'],
                         dt=pDef['dt'] )
    print(' *** Saved: '+cf)
    return cf
