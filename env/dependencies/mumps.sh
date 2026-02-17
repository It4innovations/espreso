#!/usr/bin/env bash

suffix="${1}"
compiler_C="${2}"
compiler_F="${3}"
MY_MUMPS_LAPACK_LINK="${4}"
MY_MUMPS_SCALAP_LINK="${5}"
MY_MUMPS_BLAS_LINK="${6}"

software_name="MUMPS"
version="5.8.1"
software_dir_name="mumps-${version}"



internal_download()
{
    tarball_name="MUMPS_${version}.tar.gz"
    downloaded_dir_name="MUMPS_${version}"
    cd "${dependencies_dir}"
    "${espreso_root_dir}/env/dependencies/_download.sh" "https://mumps-solver.org/${tarball_name}"
    tar -xf "${tarball_name}"
    rm "${tarball_name}"
    mv "${downloaded_dir_name}" "${software_dir_name}"
}



internal_install()
{
    cd "${software_dir}"
    # originally from Makefile.inc.generic.SEQ
    cp "${espreso_root_dir}/env/dependencies/mumps.Makefile.inc" Makefile.inc
    # makefile uses CC and FC env vars, and also the MY_MUMPS_*_LINK
    export CC="${compiler_C}"
    export FC="${compiler_F}"
    export MY_MUMPS_LAPACK_LINK
    export MY_MUMPS_SCALAP_LINK
    export MY_MUMPS_BLAS_LINK
    make clean
    make allshared -j$(nproc)
    mkdir -p "${install_dir}"
    cd "${install_dir}"
    cp -r ../include .
    cp -r ../lib .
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
