#!/usr/bin/env bash



# machine-compiler-mpi-blas-specialname
build_name="anl-polaris-gcc-mpich-mkl-cuda"
build_dir_name="build-${build_name}"
export WAFLOCK=".lock-waf_linux_${build_dir_name}"
curr_build_dir_name="$(readlink build || true)"
if [ "${curr_build_dir_name}" != "${build_dir_name}" ]
then
    rm -rf build
    ln -s "${build_dir_name}" build
fi



module load gcc-native/14.2
module load cuda/12.9
export LIBRARY_PATH="/opt/nvidia/hpc_sdk/Linux_x86_64/25.5/math_libs/12.9/lib64:${LIBRARY_PATH}"
export LIBRARY_PATH="/opt/nvidia/hpc_sdk/Linux_x86_64/25.5/cuda/12.9/lib64:${LIBRARY_PATH}"

export MPICH_CC=gcc
export MPICH_CXX=g++
export MPICH_FC=gfortran

. env/dependencies/_prologue.sh
. env/dependencies/cmake.sh "generic" x86_64
. env/dependencies/intel_toolkit.sh "generic" 2026.0.0 "mkl"
. env/dependencies/elfutils.sh "${build_name}" gcc
. env/dependencies/gklib.sh "${build_name}" gcc
. env/dependencies/metis.sh "${build_name}" gcc 32
. env/dependencies/parmetis.sh "${build_name}" mpicc
. env/dependencies/suitesparse.sh "${build_name}" gcc gfortran "-DBLA_VENDOR=Intel10_64lp_seq"
. env/dependencies/pastix.sh "${build_name}" g++ gcc gfortran Intel10_64lp_seq
. env/dependencies/_epilogue.sh



export CXX=mpicxx
export ES_INT_WIDTH=32
export CXXFLAGS+=" -fmax-errors=1"
export CXXFLAGS+=" -DESPRESO_STACKTIMER_ENABLE"

export OMP_PLACES=cores
export OMP_PROC_BIND=close
export OMP_NUM_THREADS=8,1

export ESPRESO_MAP_LOCALRANK_TO_GPU="3 2 1 0"

export ESPRESO_USE_WRAPPER_DNBLAS=mkl
export ESPRESO_USE_WRAPPER_DNSOLVER=mkl
export ESPRESO_USE_WRAPPER_LAPACK=mkl
export ESPRESO_USE_WRAPPER_SPBLAS=mkl
export ESPRESO_USE_WRAPPER_SPSOLVER=mkl
export ESPRESO_USE_WRAPPER_SCSOLVER=mkl
export ESPRESO_USE_WRAPPER_GPU=cuda



# mpirun -ppn 4 --depth 8 --cpu-bind depth -n 1 ./build/espreso
