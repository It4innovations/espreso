#!/usr/bin/env bash

prefix="${1}"
compiler_C="${2}"
metis_int_size="${3}"

software_name="METIS"
software_dir_name="metis"



internal_download()
{
    git clone https://github.com/KarypisLab/METIS.git "${software_dir}"
    cd "${software_dir}"
    sed -i 's/add_subdirectory(\"programs\")/#add_subdirectory(\"programs\")/'g CMakeLists.txt
    sed -i 's|more BUILD.txt;|cat BUILD.txt;|'g Makefile
}



internal_install()
{
    cd "${software_dir}"
    rm -rf build
    if [ "${metis_int_size}" -eq 32 ]
    then
        make config shared=1 cc=${compiler_C} prefix="${install_dir}"
    elif [ "${metis_int_size}" -eq 64 ]
    then
        make config shared=1 cc=${compiler_C} prefix="${install_dir}" i64=1
    else
        echo "wrong metis_int_size: '${metis_int_size}'"
        return 1
    fi
    make -j$(nproc)
    make install
}



internal_source()
{
    prepend_to_CPATH="${install_dir}/include"
    prepend_to_LIBRARY_PATH="${install_dir}/lib"
    prepend_to_LD_LIBRARY_PATH="${install_dir}/lib"
    export CPATH="${prepend_to_CPATH}:${CPATH}"
    export LIBRARY_PATH="${prepend_to_LIBRARY_PATH}:${LIBRARY_PATH}"
    export LD_LIBRARY_PATH="${prepend_to_LD_LIBRARY_PATH}:${LD_LIBRARY_PATH}"
    export LIBRARY_PATH="${prepend_to_LIBRARY_PATH}64:${LIBRARY_PATH}"
    export LD_LIBRARY_PATH="${prepend_to_LD_LIBRARY_PATH}64:${LD_LIBRARY_PATH}"
    export METIS_DIR="${install_dir}"
    if [ "${ESPRESO_DEPENDENCIES_PRINT_VAR_UPDATE}" != "" ]
    then
        echo "          CPATH+=${prepend_to_CPATH}"
        echo "   LIBRARY_PATH+=${prepend_to_LIBRARY_PATH}"
        echo "LD_LIBRARY_PATH+=${prepend_to_LD_LIBRARY_PATH}"
        echo "   LIBRARY_PATH+=${prepend_to_LIBRARY_PATH}64"
        echo "LD_LIBRARY_PATH+=${prepend_to_LD_LIBRARY_PATH}64"
    fi
}



source "env/dependencies/_common.sh"
