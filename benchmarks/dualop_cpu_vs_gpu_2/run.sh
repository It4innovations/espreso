#!/usr/bin/env bash

if [ $# -lt 1 ]; then
    echo "not enough arguments"
    exit 1
fi

machine="${1}"

basedir="benchmarks/dualop_cpu_vs_gpu_2"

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

dual_operators=("IMPLICIT_GENERALSPARSESOLVER_CPU" "EXPLICIT_GENERALSCHUR_GPU")
preconditioners=("DIRICHLET_IMPLICIT" "DIRICHLET_GENERALSCHUR_GPU")

approach_names=("IMPLICITCPU" "EXPLICITGPU")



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

    for approach_idx in 0 1
    do

        outfile="${resultsdir}/out_${approach_names[$approach_idx]}_${array_elements_x_3d[$i]}.txt"

        export ECF_DUAL_OPERATOR="${dual_operators[$approach_idx]}"
        export ECF_PRECONDITIONER="${preconditioners[$approach_idx]}"

        echo "starting ${outfile}"

        srun -n 1 ./build/espreso -c "${basedir}/heat_3d.ecf" > "${outfile}"

        echo "finished ${outfile}"

    done

done
