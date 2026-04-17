#!/usr/bin/env bash



# institution-machine-compiler-mpi-blas-specialname
build_name="eviden-eupexsdv-gcc-ompi-nvpl-cuda"
build_dir_name="build-${build_name}"
export WAFLOCK=".lock-waf_linux_${build_dir_name}"
curr_build_dir_name="$(readlink build || true)"
if [ "${curr_build_dir_name}" != "${build_dir_name}" ]
then
    rm -rf build
    ln -s "${build_dir_name}" build
fi



module load openmpi/gnu/5.0.7.1.1



# CUDA compiler runtime
cuda_root="/opt/nvidia/hpc_sdk/Linux_aarch64/25.7/cuda/12.9"
export PATH="${cuda_root}/bin:${PATH}"
export LIBRARY_PATH="${cuda_root}/lib64:${LIBRARY_PATH}"
export LD_LIBRARY_PATH="${cuda_root}/lib64:${LD_LIBRARY_PATH}"
export CPATH="${cuda_root}/include:${CPATH}"

# CUDA libraries
cudalibs_root="/opt/nvidia/hpc_sdk/Linux_aarch64/25.7/math_libs/12.9"
export LIBRARY_PATH="${cudalibs_root}/lib64:${LIBRARY_PATH}"
export LD_LIBRARY_PATH="${cudalibs_root}/lib64:${LD_LIBRARY_PATH}"
export CPATH="${cudalibs_root}/include:${CPATH}"

# BLAS and LAPACK from nvidia (NVPL)
nvpl_root="/opt/nvidia/hpc_sdk/Linux_aarch64/25.7/math_libs/nvpl"
export LIBRARY_PATH="${nvpl_root}/lib:${LIBRARY_PATH}"
export LD_LIBRARY_PATH="${nvpl_root}/lib:${LD_LIBRARY_PATH}"
export CPATH="${nvpl_root}/include:${CPATH}"
export CMAKE_PREFIX_PATH="${nvpl_root}:${CMAKE_PREFIX_PATH}"



ESPRESO_DEPENDENCIES_STAGE="${ESPRESO_DEPENDENCIES_STAGE:-all}"
. env/dependencies/_prologue.sh
. env/dependencies/cmake.sh "${build_name}" aarch64
. env/dependencies/suitesparse.sh "${build_name}" gcc gfortran "-DBLAS_LIBRARIES=libnvpl_blas_lp64_seq.so -DLAPACK_LIBRARIES=libnvpl_lapack_lp64_seq.so"
. env/dependencies/gklib.sh "${build_name}" gcc
. env/dependencies/metis.sh "${build_name}" gcc 32
. env/dependencies/parmetis.sh "${build_name}" mpicc
. env/dependencies/pastix.sh "${build_name}" g++ gcc gfortran NVPL
. env/dependencies/_epilogue.sh



export CUDAARCH=sm_90
export CUDA_SCALE_LAUNCH_QUEUES="4x"



export CXX=mpic++
export CXXFLAGS+=" -fmax-errors=1"

export OMP_PLACES=cores
export OMP_PROC_BIND=spread
export OMP_NUM_THREADS=72,1

# export ESPRESO_MAP_LOCALRANK_TO_GPU="0,1,2,3"

export ESPRESO_USE_WRAPPER_DNBLAS=nvpl_blas
export ESPRESO_USE_WRAPPER_DNSOLVER=nvpl_lapack
export ESPRESO_USE_WRAPPER_LAPACK=nvpl_lapack
export ESPRESO_USE_WRAPPER_SPBLAS=suitesparse
export ESPRESO_USE_WRAPPER_SPSOLVER=suitesparse
export ESPRESO_USE_WRAPPER_SCSOLVER=suitesparse
export ESPRESO_USE_WRAPPER_GPU=cuda



# srun -n 4 -c 72 ./build/espreso -c espreso.ecf
# mpirun -n 4 --bind-to numa -x LD_LIBRARY_PATH ./build/espreso -c espreso.ecf
