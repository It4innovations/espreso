#!/usr/bin/env bash

prefix="${1}"
compiler_C="${2}"

software_name="GKlib"
software_dir_name="gklib"



internal_download()
{
    git clone https://github.com/KarypisLab/GKlib.git "${software_dir}"
    cd "${software_dir}"
    ln -s "${espreso_root_dir}/env/dependencies/gklib_patch.txt"
    perl -i -p0e 's/\/\* The array for the state vector \*\/\nstatic uint64_t mt\[NN\]; \n\/\* mti==NN\+1 means mt\[NN\] is not initialized \*\/\nstatic int mti=NN\+1; \n/`cat gklib_patch.txt`/se' src/random.c
    sed -i '1i#define USE_GKRAND' src/random.c
    rm gklib_patch.txt
}



internal_install()
{
    cd "${software_dir}"
    rm -rf build
    make config shared=1 cc=${compiler_C} prefix="${install_dir}"
    make -j$(nproc)
    make install
    if [ -e "${install_dir}/lib/libGKlib.so.0" ]; then
        ln -sf ${install_dir}/lib/libGKlib.so.0 ${install_dir}/lib/libGKlib.so
    fi
    if [ -e "${install_dir}/lib64/libGKlib.so.0" ]; then
        ln -sf ${install_dir}/lib64/libGKlib.so.0 ${install_dir}/lib64/libGKlib.so
    fi
}



internal_source()
{
    prepend_to_CPATH="${install_dir}/include"
    prepend_to_LIBRARY_PATH="${install_dir}/lib:${install_dir}/lib64"
    prepend_to_LD_LIBRARY_PATH="${install_dir}/lib:${install_dir}/lib64"
    export CPATH="${prepend_to_CPATH}:${CPATH}"
    export LIBRARY_PATH="${prepend_to_LIBRARY_PATH}:${LIBRARY_PATH}"
    export LD_LIBRARY_PATH="${prepend_to_LD_LIBRARY_PATH}:${LD_LIBRARY_PATH}"
    if [ "${ESPRESO_DEPENDENCIES_PRINT_VAR_UPDATE}" != "" ]
    then
        echo "          CPATH+=${prepend_to_CPATH}"
        echo "   LIBRARY_PATH+=${prepend_to_LIBRARY_PATH}"
        echo "LD_LIBRARY_PATH+=${prepend_to_LD_LIBRARY_PATH}"
    fi
}



source "env/dependencies/_common.sh"
