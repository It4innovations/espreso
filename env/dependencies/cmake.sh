#!/usr/bin/env bash

prefix="${1}"
arch="${2}" # x86_64, aarch64

software_name="CMake"
version="3.30.5"
version_name="cmake-${version}-linux-${arch}"
software_dir_name="cmake-${arch}-${version}"



internal_download()
{
    cd "${dependencies_dir}"
    mkdir -p "${software_dir_name}"
    cd "${software_dir_name}"
    tarball_url="https://github.com/Kitware/CMake/releases/download/v${version}/${version_name}.tar.gz"
    "${espreso_root_dir}/env/dependencies/_download.sh" "${tarball_url}"
    tar -xf "${version_name}.tar.gz"
    rm "${version_name}.tar.gz"
}



internal_install()
{
    cd "${software_dir}"
    ln -s "${version_name}" "${install_dir}"
}



internal_source()
{
    prepend_to_PATH="${install_dir}/bin"
    export PATH="${prepend_to_PATH}:${PATH}"
    if [ "${ESPRESO_DEPENDENCIES_PRINT_VAR_UPDATE}" != "" ]
    then
        echo "           PATH+=${prepend_to_PATH}"
    fi
}



source "env/dependencies/_common.sh"
