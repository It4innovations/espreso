#!/usr/bin/env bash

if [ $# -lt 1 ]
then
    echo "ERROR: You have to specify which cpu spsolver to use (mkl/suitesparse)"
    return 1
fi
cpu_spsolver="${1}"
if [ "${cpu_spsolver}" == "ss" ]; then cpu_spsolver="suitesparse"; fi
if [ "${cpu_spsolver}" == "mklpardiso" ]; then cpu_spsolver="mkl"; fi
if [ "${cpu_spsolver}" != "suitesparse" ] && [ "${cpu_spsolver}" != "mkl" ]
then
    echo "ERROR: wrong cpu spsolver"
    return 2
fi



build_name="it4i-cs-spr-${cpu_spsolver}"
build_dir_name="build-${build_name}"
export WAFLOCK=".lock-waf_linux_${build_dir_name}"
curr_build_dir_name="$(readlink build || true)"
if [ "${curr_build_dir_name}" != "${build_dir_name}" ]
then
    rm -rf build
    ln -s "${build_dir_name}" build
fi



if [ ! -d "dependencies/oneAPI-2024.2.0/install" ]
then
    echo "intel toolkit not installed in dependencies, please install it manually"
    return 3
fi
source dependencies/oneAPI-2024.2.0/install/setvars.sh



. env/dependencies/_prologue.sh
. env/dependencies/cmake.sh "${build_name}" x86_64
if [ "${cpu_spsolver}" == "suitesparse" ]
then
    . env/dependencies/suitesparse.sh "${build_name}" icx ifx
fi
. env/dependencies/gklib.sh "${build_name}" icx
. env/dependencies/metis.sh "${build_name}" icx 32
. env/dependencies/parmetis.sh "${build_name}" mpiicx
. env/dependencies/_epilogue.sh



export CXX=mpiicpx
export CXXFLAGS+=" -ferror-limit=1"

export OMP_PLACES=cores
export OMP_PROC_BIND=close
export OMP_NUM_THREADS=12,1

export ESPRESO_USE_WRAPPER_DNBLAS=mkl
export ESPRESO_USE_WRAPPER_DNSOLVER=mkl
export ESPRESO_USE_WRAPPER_LAPACK=mkl
export ESPRESO_USE_WRAPPER_SPBLAS=mkl
export ESPRESO_USE_WRAPPER_SPSOLVER="${cpu_spsolver}"
export ESPRESO_USE_WRAPPER_SCSOLVER="${cpu_spsolver}"
