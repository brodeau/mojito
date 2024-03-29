#!/bin/bash

# Deformation only

. ./conf.bash

EXE2="python3 -u ${MOJITO_DIR}/gatherSlctBatch.py"


if [ "$1" = "" ]; then
    echo "USASGE: ${0} <batch number to gather>"
    exit
fi

list_btch=${1}



#MAX_T_DEV=7200 ; # 2 hours
MAX_T_DEV=$((DT_BINS_H*3600)) ; # like RGPS !!!

mkdir -p ./logs

ijob=0




if [ "${LIST_RD_SS}" != "" ] && [ "${USE_S}" != "" ]; then

    for NEMO_EXP in ${LIST_NEMO_EXP}; do
        echo; echo

        for cbtch in ${list_btch}; do



            CMD="${EXE2} ./npz ${cbtch} dt${DT_BINS_H} ${RESKM} NEMO-SI3_${NEMO_CONF}_${NEMO_EXP}"

            flog="gatherSlctBatch_${cbtch}_dt${DT_BINS_H}_${RESKM}"

            echo "  ==> ${CMD}"; echo

            ${CMD} 1>logs/${flog}.out 2>logs/${flog}.err &
            echo; echo
            ijob=$((ijob+1))
            if [ $((ijob%NJPAR)) -eq 0 ]; then
                echo "Waiting! (ijob = ${ijob})...."
                wait; echo; echo
            fi

        done





    done
    wait

fi
