#!/bin/bash

# Deformation only

. ./conf.bash

EXE2="python3 -u ${MOJITO_DIR}/gatherSlctBatch.py"



#if [ "${LIST_RD_SS}" != "" ] && [ "${USE_S}" != "" ]; then

if [ "${LIST_RD_SS}" = "" ]; then
    echo "Wait!!! You have LIST_RD_SS empty in the conf file!!!!"; exit
fi



if [ "$1" = "" ]; then
    echo "USASGE: ${0} <batch number to gather/all>"
    exit
fi


if [ "$1" = "all" ]; then
    csf="_${RESKM}km"
    if [ "${LIST_RD_SS}" != "" ]; then
        cr1=`echo ${LIST_RD_SS} | cut -d' ' -f5` ; # 5eme resolution `rd_ss` !!!
        csf="_${cr1}-${RESKM}km"
    fi

    # Populating the batches available:
    NEMO_EXP=`echo ${LIST_NEMO_EXP} | cut -d' ' -f1`
    listD=`\ls ./npz/DEFORMATIONS_NEMO-SI3_${NEMO_CONF}_${NEMO_EXP}_S???_dt${DT_BINS_H}${csf}.npz`   
    #echo "${listD}"; exit
    list_btch=""
    for ff in ${listD}; do
        list_btch+="`echo ${ff} | cut -d'_' -f5` "
    done

else

    list_btch=${1}
fi


echo ; echo ${list_btch}; echo
#exit


#MAX_T_DEV=7200 ; # 2 hours
MAX_T_DEV=$((DT_BINS_H*3600)) ; # like RGPS !!!

mkdir -p ./logs

ijob=0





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

