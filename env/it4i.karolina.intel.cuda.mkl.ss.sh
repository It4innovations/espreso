#!/usr/bin/env bash

cudaversionname="${1}"
cudaversion=""
if [ "${cudaversionname}" == "legacy" ]
then
    cudaversion="11.7.0"
fi
if [ "${cudaversionname}" == "modern" ]
then
    cudaversion="12.8.0"
fi
if [ "${cudaversion}" == "" ]
then
    echo "wrong argument - cuda version name - legacy/modern"
    return
fi



build_name="it4i-karolina-intel-cuda-mkl-ss"
build_dir_name="build-${build_name}"
export WAFLOCK=".lock-waf_linux_${build_dir_name}"
curr_build_dir_name="$(readlink build || true)"
if [ "${curr_build_dir_name}" != "${build_dir_name}" ]
then
    rm -rf build
    ln -s "${build_dir_name}" build
fi



ml CMake/3.29.3-GCCcore-13.3.0
ml intel/2024a

. env/dependencies/_prologue.sh
. env/dependencies/gklib.sh "${build_name}" icx
. env/dependencies/metis.sh "${build_name}" icx 32
. env/dependencies/parmetis.sh "${build_name}" mpiicx
. env/dependencies/suitesparse.sh "${build_name}" icx ifx
. env/dependencies/_epilogue.sh

ml "CUDA/${cudaversion}"



export CXX=mpiicpx
export ES_INT_WIDTH=32
export CXXFLAGS+=" -fmax-errors=1"
export CXXFLAGS+=" -DESPRESO_STACKTIMER_ENABLE"

export ESPRESO_CUDA_ALLOW_UNSUPPORTED_COMPILER=1
export CUDA_SCALE_LAUNCH_QUEUES="4x"

export OMP_PLACES=cores
export OMP_PROC_BIND=close
export OMP_NUM_THREADS=16,1

export ESPRESO_MAP_LOCALRANK_TO_GPU="2 3 0 1 6 7 4 5"

export ESPRESO_USE_WRAPPER_DNBLAS=mkl
export ESPRESO_USE_WRAPPER_DNSOLVER=mkl
export ESPRESO_USE_WRAPPER_LAPACK=mkl
export ESPRESO_USE_WRAPPER_SPBLAS=mkl
export ESPRESO_USE_WRAPPER_SPSOLVER=suitesparse
export ESPRESO_USE_WRAPPER_SCSOLVER=mkl
export ESPRESO_USE_WRAPPER_GPU=cuda
