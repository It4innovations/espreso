#!/usr/bin/env bash

suffix="${1}"
compiler_C="${2}"

software_name="preCICE"
version="3.2.0"
software_dir_name="precice-${version}"



internal_download()
{
    tarball_name="v${version}.tar.gz"
    downloaded_dir_name="precice-${version}"
    cd "${dependencies_dir}"
    "${espreso_root_dir}/env/dependencies/_download.sh" "https://github.com/precice/precice/archive/${tarball_name}"
    tar -xf "${tarball_name}"
    rm "${tarball_name}"
    if [ "${downloaded_dir_name}" != "${software_dir_name}" ]
    then
        mv "${downloaded_dir_name}" "${software_dir_name}"
    fi
}



internal_install()
{
    cd "${software_dir}"
    builddir_name="build_${suffix}"
    rm -rf "${builddir_name}"
    mkdir "${builddir_name}"
    cd "${builddir_name}"
    cmake .. -DPRECICE_FEATURE_PETSC_MAPPING=OFF -DCMAKE_INSTALL_PREFIX="${install_dir}" -DCMAKE_INSTALL_LIBDIR=lib -DCMAKE_BUILD_TYPE=Release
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
