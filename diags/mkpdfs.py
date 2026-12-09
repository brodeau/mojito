#!/usr/bin/env python3
# -*- Mode: Python; coding: utf-8; indent-tabs-mode: nil; tab-width: 4 -*-
##################################################################

from sys import argv, exit
from os import path, mkdir
#from glob import glob
import numpy as np
 #from re import split
import mojito   as mjt
from mojito import config as cfg

idebug=1
iplot=1

l_cst_bins = False ; rfexp_bin = 0.4
#l_cst_bins = False ; rfexp_bin = 0.25

cprefixIn='DEFORMATIONS_' ; # Prefix of deformation files...

# About width of bins: narrowest bin width for exponential bins (for the smallest values of deformation);
# (the widths of constant bins, `l_cst_bins=True`, are set in `mojito.stats.PDFsDef()`):
wVbin_min = 0.0005

l_add_gaussian = False


if __name__ == '__main__':

    #if not len(argv) in [3,5]:
    #    print('Usage: '+argv[0]+' <directory_input_npz_files> <dtbin_h> <creskm> <string_id_origin>')
    #    print('   or: '+argv[0]+' <directory_input_npz_files> <file_prefix>')
    #    exit(0)
    if not len(argv) in [3]:
        print('Usage: '+argv[0]+' <file_divergence.npz> <mode (rgps,model,xlose)>')
        exit(0)

    cf_div_in    = argv[1]

    quality_mode = argv[2]
    k1 = cfg.controlModeName( path.basename(__file__), quality_mode )

    cf_shr_in = str.replace( cf_div_in, 'DIV', 'SHR' )
    cf_tot_in = str.replace( cf_div_in, 'DIV', 'TOT' )

    cd_in = path.dirname(cf_div_in)
    if cd_in == '': cd_in = '.'

    with np.load(cf_div_in) as data:
        dtbin1 = data['dtbin']
        reskm1 = data['reskm_nmnl']
        corig1 = str(data['origin'])
        #cperd1 = str(data['period'])
        nbF1 = int(data['Nbatch'])
        ZDiv = data['xdiv']

    with np.load(cf_shr_in) as data:
        dtbin2 = data['dtbin']
        reskm2 = data['reskm_nmnl']
        corig2 = str(data['origin'])
        #cperd2 = str(data['period'])
        nbF2   = int(data['Nbatch'])
        Zshr   =     data['xshr']

    with np.load(cf_tot_in) as data:
        dtbin3 = data['dtbin']
        reskm3 = data['reskm_nmnl']
        corig3 = str(data['origin'])
        #cperd3 = str(data['period'])
        nbF3   = int(data['Nbatch'])
        Ztot   =     data['xtot']


    # Control agreement:
    if dtbin1!=dtbin2 or dtbin1!=dtbin3:
        print('ERROR: `dtbin1!=dtbin2` !!!'); exit(0)
    if reskm1!=reskm2 or reskm1!=reskm3:
        print('ERROR: `reskm1!=reskm2` !!!'); exit(0)
    if corig1!=corig2 or corig1!=corig3:
        print('ERROR: `corig1!=corig2` !!!'); exit(0)
    #if cperd1!=cperd2 or cperd1!=cperd3:
    #    print('ERROR: `cperd1!=cperd2` !!!'); exit(0)
    if nbF1!=nbF2 or nbF1!=nbF3:
        print('ERROR: `nbF1!=nbF2` !!!'); exit(0)

    dtbin   = dtbin1
    reskm   = reskm1
    corigin = corig1

    # PDFs (bins, `PDF_*.npz` files next to the input files, figures in `./figs/`): the code that was here is now
    # in `mojito.stats.PDFsDef()`, also used by the driver `rgps_deformation.py` (same settings as before):
    kk = mjt.PDFsDef( ZDiv, Zshr, Ztot, reskm, dtbin, cd_in, corigin=corigin, l_cst_bins=l_cst_bins, rfexp_bin=rfexp_bin,
                      wVbin_min=wVbin_min, l_add_gaussian=l_add_gaussian, iplot=iplot, idebug=idebug )
