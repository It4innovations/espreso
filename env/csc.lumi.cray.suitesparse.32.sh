#!/usr/bin/env bash

build_name="csc-lumi-cray-suitesparse-32"
build_dir_name="build-${build_name}"
export WAFLOCK=".lock-waf_linux_${build_dir_name}"
curr_build_dir_name="$(readlink build || true)"
if [ "${curr_build_dir_name}" != "${build_dir_name}" ]
then
    rm -rf build
    ln -s "${build_dir_name}" build
fi



ml LUMI/24.03
ml buildtools/24.03
ml Boost/1.83.0-cpeCray-24.03
ml Eigen/3.4.0
ml buildtools-python/24.03-cray-python3.11

export CXX=CC
export ES_INT_WIDTH=32
export BLAS_LIBRARIES=sci_cray
export LAPACK_LIBRARIES=sci_cray

. env/dependencies/_prologue.sh
. env/dependencies/gklib.sh "${build_name}" cc
. env/dependencies/metis.sh "${build_name}" cc 32
. env/dependencies/parmetis.sh "${build_name}" mpicc
. env/dependencies/suitesparse.sh "${build_name}" cc ftn "-DLAPACK_LIBRARIES=/opt/cray/pe/libsci/24.03.0/CRAYCLANG/17.0/x86_64/lib/libsci_cray.so -DBLAS_LIBRARIES=/opt/cray/pe/libsci/24.03.0/CRAYCLANG/17.0/x86_64/lib/libsci_cray.so"
. env/dependencies/precice.sh "${build_name}" mpic++
. env/dependencies/_epilogue.sh
