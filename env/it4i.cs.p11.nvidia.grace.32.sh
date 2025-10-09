
build_name="it4i-cs-p11-nvidia-grace-32"
build_dir_name="build-${build_name}"
export WAFLOCK=".lock-waf_linux_${build_dir_name}"
curr_build_dir_name="$(readlink build || true)"
if [ "${curr_build_dir_name}" != "${build_dir_name}" ]
then
    rm -rf build
    ln -s "${build_dir_name}" build
fi

ml Python/3.10.4-GCCcore-11.3.0
ml OpenMPI/4.1.4-GCC-11.3.0
ml OpenBLAS/0.3.20-GCC-11.3.0
ml CMake/3.23.1-GCCcore-11.3.0

ESPRESO_DEPENDENCIES_STAGE="${ESPRESO_DEPENDENCIES_STAGE:-all}"
. env/dependencies/_prologue.sh
. env/dependencies/suitesparse.sh "${build_name}" gcc gfortran
. env/dependencies/gklib.sh "${build_name}" gcc
. env/dependencies/metis.sh "${build_name}" gcc 32
. env/dependencies/parmetis.sh "${build_name}" mpicc
. env/dependencies/nose2.sh "${build_name}"
. env/dependencies/_epilogue.sh

export CXX=mpic++
export ES_INT_WIDTH=32
export BLAS_LIBRARIES=openblas
export LAPACK_LIBRARIES=openblas
