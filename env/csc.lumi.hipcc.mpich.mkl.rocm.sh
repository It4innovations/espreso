#!/usr/bin/env bash

build_name="csc-lumi-hipcc-mpich-mkl-rocm"
build_dir_name="build-${build_name}"
export WAFLOCK=".lock-waf_linux_${build_dir_name}"
curr_build_dir_name="$(readlink build || true)"
if [ "${curr_build_dir_name}" != "${build_dir_name}" ]
then
    rm -rf build
    ln -s "${build_dir_name}" build
fi



module load LUMI/25.09
module load partition/G
module load rocm/6.4.4
module load lumi-CrayPath

if [ ! -d "dependencies/oneAPI-2025.3.1/install" ]
then
    echo "intel toolkit not installed in dependencies, please install it manually"
    return 1
fi
source dependencies/oneAPI-2025.3.1/install/mkl/latest/env/vars.sh



. env/dependencies/_prologue.sh
. env/dependencies/cmake.sh "${build_name}" x86_64
. env/dependencies/hwloc.sh "${build_name}" hipcc
. env/dependencies/gklib.sh "${build_name}" hipcc
. env/dependencies/metis.sh "${build_name}" hipcc 32
. env/dependencies/parmetis.sh "${build_name}" mpicc
. env/dependencies/suitesparse.sh "${build_name}" hipcc hipfc
. env/dependencies/pastix.sh "${build_name}" hipcc hipcc hipfc Intel10_64lp_seq
. env/dependencies/_epilogue.sh



# export LD_LIBRARY_PATH="/opt/rocm-6.3.4/lib/llvm/bin/../lib:${LD_LIBRARY_PATH}" # workaround

export LIBRARIES=mpich
export CPATH="${CRAY_MPICH_DIR}/include:${CPATH}"
export LIBRARY_PATH="${CRAY_MPICH_DIR}/lib:${LIBRARY_PATH}"
export LD_LIBRARY_PATH="${CRAY_MPICH_DIR}/lib:${LD_LIBRARY_PATH}"

export CXX=hipcc
export CXXFLAGS+=" -ferror-limit=1"
export CXXFLAGS+=" -DESPRESO_STACKTIMER_ENABLE"

export OMP_PLACES=cores
export OMP_PROC_BIND=close
export OMP_NUM_THREADS=7,1

# export ESPRESO_MAP_LOCALRANK_TO_GPU="0"
# export ESPRESO_MAP_LOCALRANK_TO_GPU="4 5 2 3 6 7 0 1" # dont use

export ESPRESO_ROCM_ARCH="gfx90a:sramecc+:xnack-"

export ESPRESO_USE_WRAPPER_DNBLAS=mkl
export ESPRESO_USE_WRAPPER_DNSOLVER=mkl
export ESPRESO_USE_WRAPPER_LAPACK=mkl
export ESPRESO_USE_WRAPPER_SPBLAS=mkl
export ESPRESO_USE_WRAPPER_SPSOLVER=suitesparse
export ESPRESO_USE_WRAPPER_SCSOLVER=mkl
export ESPRESO_USE_WRAPPER_GPU=rocm



# always use slurm options --gpus-per-task=1 --cpus-per-task=7 --mem-per-gpu=60G
# salloc --account=project_465000572 --partition=standard-g --ntasks=8 --gpus-per-task=1 --cpus-per-task=7 --mem-per-gpu=60G --time=8:00:00
# srun -n 8 ./build/espreso -c path/to/espreso.ecf
