
build_name="workstation-intel-64"
build_dir_name="build-${build_name}"
export WAFLOCK=".lock-waf_linux_${build_dir_name}"
curr_build_dir_name="$(readlink build || true)"
if [ "${curr_build_dir_name}" != "${build_dir_name}" ]
then
    rm -rf build
    ln -s "${build_dir_name}" build
fi



. /opt/intel/oneapi/setvars.sh

ESPRESO_DEPENDENCIES_STAGE="${ESPRESO_DEPENDENCIES_STAGE:-all}"
. env/dependencies/_prologue.sh
. env/dependencies/gklib.sh "${build_name}" icx ifx
. env/dependencies/metis.sh "${build_name}" icx 64
. env/dependencies/parmetis.sh "${build_name}" mpiicx
. env/dependencies/precice.sh "${build_name}" mpiicpx
. env/dependencies/_epilogue.sh

export CXX=mpiicpx
export ES_INT_WIDTH=64
