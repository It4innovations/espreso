#!/usr/bin/env bash

suffix="${1}"

software_name="NVPL"
version="26.5"
software_dir_name="nvpl-${version}"



internal_download()
{
    cd "${dependencies_dir}"
    mkdir -p "${software_dir_name}"
    cd "${software_dir_name}"
    "${espreso_root_dir}/env/dependencies/_download.sh" "https://developer.download.nvidia.com/compute/nvpl/${version}/local_installers/nvpl-linux-sbsa-${version}.tar.gz"
    tar -xf "nvpl-linux-sbsa-${version}.tar.gz"
    rm "nvpl-linux-sbsa-${version}.tar.gz"
}



internal_install()
{
    ln -s "nvpl-linux-sbsa-${version}" "${install_dir}"
}



internal_source()
{
    prepend_to_CPATH="${install_dir}/include"
    prepend_to_LIBRARY_PATH="${install_dir}/lib"
    prepend_to_LD_LIBRARY_PATH="${install_dir}/lib"
    prepend_to_CMAKE_PREFIX_PATH="${install_dir}"
    export CPATH="${prepend_to_CPATH}:${CPATH}"
    export LIBRARY_PATH="${prepend_to_LIBRARY_PATH}:${LIBRARY_PATH}"
    export LD_LIBRARY_PATH="${prepend_to_LD_LIBRARY_PATH}:${LD_LIBRARY_PATH}"
    export CMAKE_PREFIX_PATH="${prepend_to_CMAKE_PREFIX_PATH}:${CMAKE_PREFIX_PATH}"
    if [ "${ESPRESO_DEPENDENCIES_PRINT_VAR_UPDATE}" != "" ]
    then
        echo "          CPATH+=${prepend_to_CPATH}"
        echo "   LIBRARY_PATH+=${prepend_to_LIBRARY_PATH}"
        echo "LD_LIBRARY_PATH+=${prepend_to_LD_LIBRARY_PATH}"
        echo "CMAKE_PREFIX_PATH+=${prepend_to_CMAKE_PREFIX_PATH}"
    fi
}



source "env/dependencies/_common.sh"
