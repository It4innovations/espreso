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



# institution-machine-compiler-mpi-blas-specialname
build_name="it4i-karolina-gcc-ompi-mkl-cuda${cudaversionname}"
build_dir_name="build-${build_name}"
export WAFLOCK=".lock-waf_linux_${build_dir_name}"
curr_build_dir_name="$(readlink build || true)"
if [ "${curr_build_dir_name}" != "${build_dir_name}" ]
then
    rm -rf build
    ln -s "${build_dir_name}" build
fi



ml intel/2024a
if [ "${cudaversionname}" = "legacy" ]; then
    ml GCC/11.3.0
    ml CMake/3.24.3-GCCcore-11.3.0
    ml OpenMPI/4.1.4-GCC-11.3.0
fi
if [ "${cudaversionname}" = "modern" ]; then
    ml CMake/3.29.3-GCCcore-13.3.0
    ml OpenMPI/5.0.3-GCC-13.3.0
fi
ml "CUDA/${cudaversion}"

. env/dependencies/_prologue.sh
. env/dependencies/gklib.sh "${build_name}" gcc
. env/dependencies/metis.sh "${build_name}" gcc 32
. env/dependencies/parmetis.sh "${build_name}" mpicc
. env/dependencies/suitesparse.sh "${build_name}" gcc gfortran
. env/dependencies/pastix.sh "${build_name}" g++ gcc gfortran Intel10_64lp_seq
. env/dependencies/_epilogue.sh

export CXX=mpic++
export ES_INT_WIDTH=32
export CXXFLAGS+=" -fmax-errors=1"
export CXXFLAGS+=" -DESPRESO_STACKTIMER_ENABLE"

if [ "${cudaversionname}" = "legacy" ]; then
    export ESPRESO_USE_CUSPARSE_LEGACY="true"
fi
export CUDA_SCALE_LAUNCH_QUEUES="4x"

export OMP_PLACES=cores
export OMP_PROC_BIND=close
export OMP_NUM_THREADS=16,1

ngpus="$(nvidia-smi -L | wc -l)"
if [ "${ngpus}" -eq 1 ]; then
    export ESPRESO_MAP_LOCALRANK_TO_GPU="0"
elif [ "${ngpus}" -eq 8 ]; then
    export ESPRESO_MAP_LOCALRANK_TO_GPU="2 3 0 1 6 7 4 5"
else
    echo
    echo "WARNING: only support 1 or 8 GPUs per node"
    echo "  defaulting to using linear mpi-gpu map"
    echo "  set your own ESPRESO_MAP_LOCALRANK_TO_GPU env var to override"
    echo
fi

export ESPRESO_USE_WRAPPER_DNBLAS=mkl
export ESPRESO_USE_WRAPPER_DNSOLVER=mkl
export ESPRESO_USE_WRAPPER_LAPACK=mkl
export ESPRESO_USE_WRAPPER_SPBLAS=mkl
export ESPRESO_USE_WRAPPER_SPSOLVER=suitesparse
export ESPRESO_USE_WRAPPER_SCSOLVER=mkl
export ESPRESO_USE_WRAPPER_GPU=cuda



# mpirun -n XYZ --bind-to numa ...
