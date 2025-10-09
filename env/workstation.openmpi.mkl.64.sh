
build_name="workstation-openmpi-mkl-64"
build_dir_name="build-${build_name}"
export WAFLOCK=".lock-waf_linux_${build_dir_name}"
curr_build_dir_name="$(readlink build || true)"
if [ "${curr_build_dir_name}" != "${build_dir_name}" ]
then
    rm -rf build
    ln -s "${build_dir_name}" build
fi



ESPRESO_DEPENDENCIES_STAGE="${ESPRESO_DEPENDENCIES_STAGE:-all}"
. env/dependencies/_prologue.sh
. env/dependencies/suitesparse.sh "${build_name}" gcc gfortran
. env/dependencies/gklib.sh "${build_name}" gcc
. env/dependencies/metis.sh "${build_name}" gcc 64
. env/dependencies/parmetis.sh "${build_name}" mpicc
. env/dependencies/precice.sh "${build_name}" mpic++
. env/dependencies/_epilogue.sh

export CXX=mpic++
export ES_INT_WIDTH=64
export CPATH=/usr/include/mkl:$CPATH
