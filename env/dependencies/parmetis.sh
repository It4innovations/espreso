#!/usr/bin/env bash

suffix="${1}"
compiler_C="${2}"

software_name="ParMETIS"
software_dir_name="parmetis"



internal_download()
{
    git clone https://github.com/KarypisLab/ParMETIS.git "${software_dir}"
    cd "${software_dir}"
    # skip building of METIS
    sed -i 's/add_subdirectory(${METIS_PATH}/#add_subdirectory(${METIS_PATH}/'g CMakeLists.txt
    sed -i 's/add_subdirectory(programs)/#add_subdirectory(programs)/'g CMakeLists.txt
    sed -i 's/cmake_minimum_required(VERSION 2.8)/cmake_minimum_required(VERSION 3.5)/'g CMakeLists.txt # so that I can use CMake >= 4
    sed -i 's|more BUILD.txt;|cat BUILD.txt;|'g Makefile
}



internal_install()
{
    cd "${software_dir}"
    rm -rf build
    make config shared=1 cc=${compiler_C} prefix="${install_dir}"
    make -j$(nproc)
    make install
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
