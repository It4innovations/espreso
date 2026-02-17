#!/usr/bin/env bash

suffix="${1}"
compiler_C="${2}"

software_name="hwloc"
version="2.12.2"
software_dir_name="hwloc-${version}"



internal_download()
{
    git clone -b "hwloc-${version}" https://github.com/open-mpi/hwloc.git "${software_dir}"
}



internal_install()
{
    cd "${software_dir}"
    builddir_name="build_${suffix}"
    mkdir -p "${builddir_name}"
    cd "${builddir_name}"
    ../autogen.sh
    CC="${compiler_C}" ../configure --prefix="${install_dir}"
    make -j$(nproc)
    make install
}



internal_source()
{
    prepend_to_PATH="${install_dir}/bin"
    prepend_to_CPATH="${install_dir}/include"
    prepend_to_LIBRARY_PATH="${install_dir}/lib"
    prepend_to_LD_LIBRARY_PATH="${install_dir}/lib"
    prepend_to_PKG_CONFIG_PATH="${install_dir}/lib/pkgconfig"
    export PATH="${prepend_to_PATH}:${PATH}"
    export CPATH="${prepend_to_CPATH}:${CPATH}"
    export LIBRARY_PATH="${prepend_to_LIBRARY_PATH}:${LIBRARY_PATH}"
    export LD_LIBRARY_PATH="${prepend_to_LD_LIBRARY_PATH}:${LD_LIBRARY_PATH}"
    export PKG_CONFIG_PATH="${prepend_to_PKG_CONFIG_PATH}:${PKG_CONFIG_PATH}"
    if [ "${ESPRESO_DEPENDENCIES_PRINT_VAR_UPDATE}" != "" ]
    then
        echo "           PATH+=${prepend_to_PATH}"
        echo "          CPATH+=${prepend_to_CPATH}"
        echo "   LIBRARY_PATH+=${prepend_to_LIBRARY_PATH}"
        echo "LD_LIBRARY_PATH+=${prepend_to_LD_LIBRARY_PATH}"
        echo "PKG_CONFIG_PATH+=${prepend_to_PKG_CONFIG_PATH}"
    fi
}



source "env/dependencies/_common.sh"
