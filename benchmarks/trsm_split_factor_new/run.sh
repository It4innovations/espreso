#!/usr/bin/env bash

if [ $# -lt 1 ]; then
    echo "not enough arguments"
    exit 1
fi

machine="${1}"

basedir="benchmarks/trsm_split_factor_new"

datestr="$(date +%Y%m%d_%H%M%S)"

resultsdir="${basedir}/results/${datestr}"

mkdir -p "${resultsdir}"

array_domains_x_3d=(  16  16  16  16  16  16  16   8   8   7   7   7)
array_domains_y_3d=(  16  16  16  16  16  16   8   8   7   4   4   4)
array_domains_z_3d=(  14  14  14  14  14   7   7   7   4   4   2   1)
array_elements_x_3d=(  3   4   5   6   8  10  13  16  20  25  32  40)
array_elements_y_3d=(  3   4   5   6   8  10  13  16  20  25  32  40)
array_elements_z_3d=(  3   4   5   6   8  10  13  16  20  25  32  40)

array_size=${#array_elements_x_3d[@]}

strategies_ecf=(SPLIT_FACTOR SPLIT_FACTOR_NEW AUTO)
strategies_names=(old new none)
use_graph=(FALSE TRUE FALSE)
schur_impls_ecf=(TRIANGULAR TRIANGULAR MANUAL_SIMPLE)
schur_impls_names=(tria tria manual)






if [ "${machine}" == "karolina" ]; then
    . ./env/it4i.karolina.gcc.ompi.mkl.cuda.sh legacy
    export ECF_GPU_NUM_QUEUES="16"
elif [ "${machine}" == "lumi" ]; then
    . ./env/csc.lumi.hipcc.mpich.mkl.rocm.sh
    export ECF_GPU_NUM_QUEUES="14"
fi

for (( i=0 ; i<${array_size} ; i++ ))
do
    export ECF_DOMAINS_X="${array_domains_x_3d[$i]}"
    export ECF_DOMAINS_Y="${array_domains_y_3d[$i]}"
    export ECF_DOMAINS_Z="${array_domains_z_3d[$i]}"
    export ECF_ELEMENTS_X="${array_elements_x_3d[$i]}"
    export ECF_ELEMENTS_Y="${array_elements_y_3d[$i]}"
    export ECF_ELEMENTS_Z="${array_elements_z_3d[$i]}"

    for idx in 0 1 2
    do

        outfile="${resultsdir}/out_${schur_impls_names[$idx]}_${strategies_names[$idx]}_${array_elements_x_3d[$i]}.txt"

        export ECF_TRSM_STRATEGY="${strategies_ecf[$idx]}"
        export ECF_USE_GRAPH="${use_graph[$idx]}"
        export ECF_SCHUR_IMPL="${schur_impls_ecf[$idx]}"

        echo "starting ${outfile}"

        srun -n 1 ./build/espreso -c "${basedir}/heat_3d.ecf" > "${outfile}"

        echo "finished ${outfile}"

    done

done
