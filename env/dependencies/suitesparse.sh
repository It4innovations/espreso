#!/usr/bin/env bash

suffix="${1}"
compiler_C="${2}"
compiler_F="${3}"
more_cmake_options="${4}"

software_name="SuiteSparse"
version="v7.6.0"
software_dir_name="suitesparse-${version}"



internal_download()
{
    git clone -b "${version}" https://github.com/DrTimothyAldenDavis/SuiteSparse.git "${software_dir}"
}



internal_install()
{
    cd "${software_dir}"
    builddir_name="build_${suffix}"
    rm -rf "${builddir_name}"
    mkdir "${builddir_name}"
    cd "${builddir_name}"
    cmake -DCMAKE_C_COMPILER="${compiler_C}" -DCMAKE_Fortran_COMPILER="${compiler_F}" -DENABLE_CUDA=false -DSUITESPARSE_ENABLE_PROJECTS="cholmod;umfpack" ${more_cmake_options} -DCMAKE_INSTALL_PREFIX="${install_dir}" -DCMAKE_INSTALL_LIBDIR=lib ..
    cmake --build . -j $(nproc)
    cmake --install .
}



internal_source()
{
    prepend_to_CPATH="${install_dir}/include"
    prepend_to_LIBRARY_PATH="${install_dir}/lib"
    prepend_to_LD_LIBRARY_PATH="${install_dir}/lib"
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
