#!/usr/bin/env bash

prefix="${1}"
compiler_C="${2}"

software_name="elfutils"
version="0.193"
software_dir_name="elfutils-${version}"



internal_download()
{
    tarball_name="elfutils-${version}.tar.bz2"
    downloaded_dir_name="elfutils-${version}"
    cd "${dependencies_dir}"
    "${espreso_root_dir}/env/dependencies/_download.sh" "https://sourceware.org/elfutils/ftp/${version}/${tarball_name}"
    tar -xf "${tarball_name}"
    rm "${tarball_name}"
    test -d "${software_dir_name}"
}



internal_install()
{
    cd "${software_dir}"
    mkdir -p "build_${prefix}"
    cd "build_${prefix}"
    CC=${compiler_C} CFLAGS+=" -Wno-error" ../configure --prefix="${install_dir}"
    make -j$(nproc)
    make install
}



internal_source()
{
    prepend_to_PATH="${install_dir}/bin"
    prepend_to_CPATH="${install_dir}/include"
    prepend_to_LIBRARY_PATH="${install_dir}/lib"
    prepend_to_LD_LIBRARY_PATH="${install_dir}/lib"
    export PATH="${prepend_to_PATH}:${PATH}"
    export CPATH="${prepend_to_CPATH}:${CPATH}"
    export LIBRARY_PATH="${prepend_to_LIBRARY_PATH}:${LIBRARY_PATH}"
    export LD_LIBRARY_PATH="${prepend_to_LD_LIBRARY_PATH}:${LD_LIBRARY_PATH}"
    if [ "${ESPRESO_DEPENDENCIES_PRINT_VAR_UPDATE}" != "" ]
    then
        echo "           PATH+=${prepend_to_PATH}"
        echo "          CPATH+=${prepend_to_CPATH}"
        echo "   LIBRARY_PATH+=${prepend_to_LIBRARY_PATH}"
        echo "LD_LIBRARY_PATH+=${prepend_to_LD_LIBRARY_PATH}"
    fi
}



source "env/dependencies/_common.sh"
