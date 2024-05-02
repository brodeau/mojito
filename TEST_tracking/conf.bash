#!/bin/bash

YEAR="1997"

SITRCK_DIR="${HOME}/DEV/sitrack"

. ../TEST_rgps/conf.bash

export NEMO_CONF="NANUK4"
LIST_NEMO_EXP="BBM2304 EVP2304"

export SI3DATE1="19961215"
export SI3DATE2="19970420"

XTRA_SFX_SI3=""

# IMPORTANT:
ISEED_BASE='selection' ; # 'selection' or 'quads' or 'defs' => will seed based on one or the other
# * "selection": seed RGPS buoys used in `../TEST_rgps`
# * "quads": seed only RGPS buoys that define quads in `../TEST_rgps`
# * "defs": seed only RGPS buoys that define quads that have actually been used to compute deformations `../TEST_rgps`

# IMPORTANT:
#  => in what directory we find all the mojito-processed RGPS stuff
export DIRIN_PREPARED_RGPS="${MOJITO_DIR}/TEST_rgps"


if [ "${MODE}" = "rgps" ]; then
    MODE="rgps_track"
fi

host=`hostname | cut -d '.' -f2`
case ${host} in
    #
    "frazilo")
        NJPAR=26
        export DATA_DIR="/data/${USER}"
        #
        # Date of simu, as in file name !!!
        export SI3DATE1="19961201"
        export SI3DATE2="19970420"
        #
        #LIST_NEMO_EXP="EVP2403 BBM2406 BBM2407 BBM2408" ; ISEED_BASE='defs' ; # For scaling
        LIST_NEMO_EXP="BBM2412" ; ISEED_BASE='defs' ; # For scaling
        #
        ;;
    #
    "merlat")
        export DATA_DIR="/MEDIA/data"
        XTRA_SFX_SI3="_LIGHT480"
        LIST_NEMO_EXP="BBM00"
        #ISEED_BASE='quads'
        ISEED_BASE='defs'; # use remaining Quads of deformation...
        ;;
    "mcp-oceannext-01")
        export DATA_DIR="/data/gcm_setup"
        XTRA_SFX_SI3="_LIGHT480"
        LIST_NEMO_EXP="BBM00"
        ISEED_BASE='defs'; # use remaining Quads of deformation...
        #
        ;;
    "jackzilla")
        export DATA_DIR="/data1/nobackup/laurent"
        #
        LIST_NEMO_EXP="EVP2306" ; ISEED_BASE='defs' ; # For scaling
        #LIST_NEMO_EXP="BBM2305" ; ISEED_BASE='defs' ; # For scaling
        #LIST_NEMO_EXP="BBM2304" ; ISEED_BASE='defs' ; # For scaling
        #LIST_NEMO_EXP="BBM2304 EVP2304" ; ISEED_BASE='defs' ; # For maps
        #
        ;;
    *)
        echo "Unsupported host: ${host} !"
        exit
esac

echo; echo " * MIND: mode = ${MODE} !"; echo



export FNMM="${DATA_DIR}/${NEMO_CONF}/${NEMO_CONF}.L31-I/mesh_mask_${NEMO_CONF}_L31_4.2_1stLev.nc"


echo "FNMM = ${FNMM}"

mkdir -p ./figs ./npz

