#!/usr/bin/env python3
# -*- Mode: Python; coding: utf-8; indent-tabs-mode: nil; tab-width: 4 -*-
#
##################################################################
#
#  Converts the original RGPS Lagrangian trajectory files of R. Kwok (`RGPS_*_traj.mat`, one file per winter)
#  into the NetCDF4 files read by mojito (`mojito.LoadDataRGPS()`).
#
#  The output file has, for each point (= 1 position of 1 virtual buoy):
#   * `time`:     seconds since 1970-01-01 00:00:00
#   * `x`, `y`:   coordinates [km] in the RGPS Polar Stereographic projection (lon_0=-45, lat_ts=70),
#                 exactly as in the `.mat` file (`x_map`, `y_map`)
#   * `lat`,`lon`: computed from `x`,`y` with this same projection
#   * `index`:    ID of the virtual buoy (0, 1, 2, ... one per trajectory, in the order of the `.mat` file)
#   * `q_flag`:   quality flag, unsigned byte (0-255) as in the `.mat` file
#   * `idstream`: ID of the stream (1, 2, ...) the trajectory belongs to
#
#  Time: in the `.mat` file the time of a position is given by `year` and `time`, the fractional day of year
#  with **day 1 = January 1** (this is what Kwok's metadata says: e.g. 1996-97 season starts on day 312.42
#  of 1996 = Nov 7, and ends on day 152.42 of 1997 = Jun 1, as the file name `RGPS_1996-11-07_1997-06-01_traj.mat`).
#  !!! Before (older version of this script) day 0 was taken as January 1 => all times were 1 day too late !!!
#
#  Usage:
#    ./mat2nc_rgps.py --outdir <output folder> <file1.mat> [<file2.mat> ...]
#  => `<outdir>/RGPS_*_traj.nc4` (an existing output file is never overwritten)
#
##################################################################

import argparse
from os import path
from calendar import timegm
from datetime import datetime, timezone

import numpy as np
from scipy.io import loadmat
from netCDF4 import Dataset

import mojito as mjt


def _ReadMatRGPS_( cfmat ):
    '''
       Reads all the trajectories of all the streams of a Kwok `RGPS_*_traj.mat` file.
       Returns 1D arrays (one value per point), in the order of the `.mat` file (stream after stream,
       trajectory after trajectory, position after position):
        time [s since 1970], x [km], y [km], q_flag, buoy ID, stream ID; and the number of streams
    '''
    # `squeeze_me` + `struct_as_record=False`: each structure of the `.mat` file becomes an object with attributes:
    dm = loadmat( cfmat, squeeze_me=True, struct_as_record=False )
    vstreams = np.atleast_1d( dm['out'] )
    NbStreams = len(vstreams)
    print('   * number of streams =', NbStreams)

    # Go through all the trajectories of all the streams and collect their positions:
    lyear, ltime, lx, ly, lq, lbid, lsid = [], [], [], [], [], [], []
    ibuoy = 0 ; # buoy ID: 0, 1, 2, ... one per trajectory (same as the older version of this script)
    for jS in range(NbStreams):
        vtraj = np.atleast_1d( vstreams[jS].trajectories )
        print('   * stream #'+str(jS+1)+': '+str(len(vtraj))+' trajectories')
        for ztr in vtraj:
            # `atleast_1d`: with `squeeze_me`, a trajectory with a single position gives scalars:
            zx = np.atleast_1d(ztr.x_map)
            nobs = len(zx)
            lx.append( zx )
            ly.append( np.atleast_1d(ztr.y_map) )
            lyear.append( np.atleast_1d(ztr.year) )
            ltime.append( np.atleast_1d(ztr.time) )
            lq.append( np.atleast_1d(ztr.q_flag) )
            lbid.append( np.zeros(nobs, dtype=int) + ibuoy )
            lsid.append( np.zeros(nobs, dtype='i1') + (jS+1) )
            ibuoy += 1

    # Put all the positions in 1D arrays:
    vyear, vdoy = np.concatenate(lyear).astype(int), np.concatenate(ltime).astype(float)
    vx, vy      = np.concatenate(lx).astype(float), np.concatenate(ly).astype(float)
    vq          = np.concatenate(lq).astype(np.uint8)
    vbid, vsid  = np.concatenate(lbid), np.concatenate(lsid)
    del lyear, ltime, lx, ly, lq, lbid, lsid

    # Some checks: all arrays have the same length, no missing coordinates or times:
    nP = len(vx)
    for za in [vy, vyear, vdoy, vq, vbid, vsid]:
        if len(za) != nP:
            mjt.printEE('[_ReadMatRGPS_()]: arrays read in the `.mat` file do not have the same length!')
    if not ( np.all(np.isfinite(vx)) and np.all(np.isfinite(vy)) and np.all(np.isfinite(vdoy)) ):
        mjt.printEE('[_ReadMatRGPS_()]: some non-finite values in `x_map`, `y_map` or `time`!')

    # Time in seconds since 1970-01-01 (UTC): epoch of January 1st of the year + (day of year - 1) days,
    # as day 1 = January 1 (see header):
    zepoch_jan1 = { iy:timegm( (int(iy),1,1,0,0,0) ) for iy in np.unique(vyear) }
    vtime = np.array( [ zepoch_jan1[iy] for iy in vyear ], dtype=float ) + ( vdoy - 1. )*86400.

    return vtime, vx, vy, vq, vbid, vsid, NbStreams



if __name__ == '__main__':

    # Command line:
    parser = argparse.ArgumentParser( description='Converts Kwok RGPS `*_traj.mat` files into mojito `*_traj.nc4` files.' )
    parser.add_argument('--outdir', required=True, help='folder for the output `.nc4` files')
    parser.add_argument('fmat', nargs='+', help='RGPS `*_traj.mat` file(s)')
    args = parser.parse_args()

    for cfmat in args.fmat:

        mjt.chck4f(cfmat)
        cfout = args.outdir+'/'+path.basename(cfmat).replace('.mat','.nc4')
        print('\n *** '+cfmat+' => '+cfout)

        # Never overwrite an existing file (go to the next one):
        if path.exists(cfout):
            print('   * WARNING: '+cfout+' already exists! => skipping this file')
            continue

        # Read the `.mat` file:
        vtime, vx, vy, vq, vbid, vsid, NbStreams = _ReadMatRGPS_( cfmat )
        print('   * '+str(len(vtime))+' points, '+str(len(np.unique(vbid)))+' buoys')
        print('   * first and last time: '+mjt.epoch2clock(np.min(vtime))+' -- '+mjt.epoch2clock(np.max(vtime)))

        # lat,lon from x,y with the RGPS projection (the same function is used everywhere in mojito):
        vlat, vlon = mjt.ConvertCartesianNPSkm2Geo( vy, vx )

        # Write the file (all variables), then add global attributes about the source and the time convention:
        kk = mjt.SaveRGPStoNC( cfout, vtime, vbid, vy, vx, vlat, vlon, pqual=vq, Nstrm=NbStreams, pSid=vsid )
        with Dataset(cfout, 'a') as ds:
            ds.setncattr('source', 'converted from the original file '+path.basename(cfmat)+' by mojito `util/mat2nc_rgps.py`')
            ds.setncattr('time_convention', '`time` of the .mat file is the fractional day of year with day 1 = January 1')
            ds.setncattr('history', datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')+': created by `util/mat2nc_rgps.py`')
