
build_name="it4i-karolina-openmpi-mkl-32"
build_dir_name="build-${build_name}"
export WAFLOCK=".lock-waf_linux_${build_dir_name}"
curr_build_dir_name="$(readlink build || true)"
if [ "${curr_build_dir_name}" != "${build_dir_name}" ]
then
    rm -rf build
    ln -s "${build_dir_name}" build
fi

ml OpenMPI/4.1.6-GCC-13.2.0
ml OpenBLAS/0.3.24-GCC-13.2.0
ml imkl/2024.2.0
ml CMake/3.27.6-GCCcore-13.2.0
ml Boost/1.83.0-GCC-13.2.0
ml Eigen/3.4.0-GCCcore-13.2.0
ml Python/3.11.5-GCCcore-13.2.0
ml Boost.Python-NumPy

ESPRESO_DEPENDENCIES_STAGE="${ESPRESO_DEPENDENCIES_STAGE:-all}"
. env/dependencies/_prologue.sh
. env/dependencies/suitesparse.sh "${build_name}" gcc gfortran
. env/dependencies/gklib.sh "${build_name}" gcc
. env/dependencies/metis.sh "${build_name}" gcc 32
. env/dependencies/parmetis.sh "${build_name}" mpicc
. env/dependencies/precice.sh "${build_name}" mpic++
. env/dependencies/_epilogue.sh

export CXX=mpic++
export ES_INT_WIDTH=32
export BLAS_LIBRARIES=openblas
export LAPACK_LIBRARIES=openblas

export OMPI_MCA_btl=^openib
