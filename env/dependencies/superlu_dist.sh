#!/usr/bin/env bash

prefix="${1}"
compiler_CXX="${2}"
compiler_C="${3}"
my_superlu_blas_link="${4}"

software_name="SuperLU_DIST"
version="v9.1.0"
software_dir_name="superlu_dist-${version}"



internal_download()
{
    git clone -b "${version}" https://github.com/xiaoyeli/superlu_dist.git "${software_dir}"
    cd "${software_dir}"
    sed -i 's|#pragma omp|// #pragma omp|g' SRC/double/dSchCompUdt-gpu.c
}



internal_install()
{
    cd "${software_dir}"
    builddir_name="build_${prefix}"
    rm -rf "${builddir_name}"
    mkdir "${builddir_name}"
    cd "${builddir_name}"
    cmake -DCMAKE_BUILD_TYPE=RelWithDebInfo -DTPL_BLAS_LIBRARIES="${my_superlu_blas_link}" -DTPL_ENABLE_LAPACKLIB=ON -DTPL_ENABLE_CUDALIB=TRUE -DCMAKE_CUDA_ARCHITECTURES=native -DTPL_ENABLE_PARMETISLIB=ON -DTPL_PARMETIS_INCLUDE_DIRS="." -DTPL_PARMETIS_LIBRARIES="-lparmetis -lmetis" -DCMAKE_INSTALL_PREFIX="${install_dir}" -DCMAKE_INSTALL_LIBDIR=lib -DCMAKE_C_COMPILER="${compiler_C}" -DCMAKE_CXX_COMPILER="${compiler_CXX}" -DBUILD_SHARED_LIBS=ON ..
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
