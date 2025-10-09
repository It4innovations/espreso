
build_name="it4i-karolina-intel-32"
build_dir_name="build-${build_name}"
export WAFLOCK=".lock-waf_linux_${build_dir_name}"
curr_build_dir_name="$(readlink build || true)"
if [ "${curr_build_dir_name}" != "${build_dir_name}" ]
then
    rm -rf build
    ln -s "${build_dir_name}" build
fi



ml intel/2024a CMake/3.27.6-GCCcore-13.2.0 Boost/1.83.0-GCC-13.2.0 Eigen/3.4.0-GCCcore-13.2.0 libxml2/2.11.5-GCCcore-13.2.0 Python/3.11.5-GCCcore-13.2.0 Boost.Python-NumPy/1.83.0-gfbf-2023b

ESPRESO_DEPENDENCIES_STAGE="${ESPRESO_DEPENDENCIES_STAGE:-all}"
. env/dependencies/_prologue.sh
. env/dependencies/suitesparse.sh "${build_name}" icx ifx
. env/dependencies/gklib.sh "${build_name}" icx
. env/dependencies/metis.sh "${build_name}" icx 32
. env/dependencies/parmetis.sh "${build_name}" mpiicx
. env/dependencies/precice.sh "${build_name}" mpiicpx
. env/dependencies/_epilogue.sh

export CXX=mpiicpx
export ES_INT_WIDTH=32
