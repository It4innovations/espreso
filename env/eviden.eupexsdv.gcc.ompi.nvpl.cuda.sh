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



module load openmpi/gnu/5.0.10.2.0



# CUDA compiler runtime and math libraries
cuda_root="/opt/software/easybuild/2025b/software/CUDA/12.9.1"
export PATH="${cuda_root}/bin:${PATH}"
export LIBRARY_PATH="${cuda_root}/lib64:${LIBRARY_PATH}"
export LD_LIBRARY_PATH="${cuda_root}/lib64:${LD_LIBRARY_PATH}"
export CPATH="${cuda_root}/include:${CPATH}"



. env/dependencies/_prologue.sh
. env/dependencies/cmake.sh "${build_name}" aarch64
. env/dependencies/nvpl.sh "${build_name}"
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
export CXXFLAGS+=" -DESPRESO_STACKTIMER_ENABLE"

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



# alloc compute nodes:
#   salloc --nodes 1 --ntasks-per-node 4 --cpus-per-task 72 --time 1:00:00
# from login node, in a slurm job:
#   mpirun -n 4 --bind-to numa ./build/espreso -c espreso.ecf
