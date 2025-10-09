#!/usr/bin/env bash

build_name="csc-lumi-intel"
build_dir_name="build-${build_name}"
export WAFLOCK=".lock-waf_linux_${build_dir_name}"
curr_build_dir_name="$(readlink build || true)"
if [ "${curr_build_dir_name}" != "${build_dir_name}" ]
then
    rm -rf build
    ln -s "${build_dir_name}" build
fi



module load LUMI/24.03
module load partition/G

if [ ! -d "dependencies/oneAPI-2024.2.0/install" ]
then
    echo "intel toolkit not installed in dependencies, please install it manually"
    return 1
fi
source dependencies/oneAPI-2024.2.0/install/setvars.sh



. env/dependencies/_prologue.sh
. env/dependencies/cmake.sh "${build_name}" x86_64
. env/dependencies/gklib.sh "${build_name}" icx
. env/dependencies/metis.sh "${build_name}" icx 32
. env/dependencies/parmetis.sh "${build_name}" mpiicx
. env/dependencies/_epilogue.sh



export CXX=mpiicpx
export CXXFLAGS+=" -ferror-limit=1"

export OMP_PLACES=cores
export OMP_PROC_BIND=close
# export OMP_NUM_THREADS=7,1

export ESPRESO_USE_WRAPPER_DNBLAS=mkl
export ESPRESO_USE_WRAPPER_DNSOLVER=mkl
export ESPRESO_USE_WRAPPER_LAPACK=mkl
export ESPRESO_USE_WRAPPER_SPBLAS=mkl
export ESPRESO_USE_WRAPPER_SPSOLVER=mkl
export ESPRESO_USE_WRAPPER_SCSOLVER=mkl
