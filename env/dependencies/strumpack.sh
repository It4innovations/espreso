#!/usr/bin/env bash

suffix="${1}"
compiler_CXX="${2}"
compiler_C="${3}"
compiler_F="${4}"
my_strumpack_blas_link="${5}"
my_strumpack_blas_linkNK="${6}"

software_name="STRUMPACK"
version="v8.0.0"
software_dir_name="strumpack-${version}"



internal_download()
{
    git clone -b "${version}" https://github.com/pghysels/STRUMPACK.git "${software_dir}"
    sed -i 's/DenseMW_t X(N, nrhs, x, N);/DenseMW_t X(N, nrhs, x, ldx);/g' "${software_dir}/src/SparseSolverBase.cpp"
}



internal_install()
{
    cd "${software_dir}"
    builddir_name="build_${suffix}"
    rm -rf "${builddir_name}"
    mkdir "${builddir_name}"
    cd "${builddir_name}"
    cmake -DTPL_BLAS_LIBRARIES="${my_strumpack_blas_link}" -DTPL_LAPACK_LIBRARIES="${my_strumpack_blas_linkNK}" -DBUILD_SHARED_LIBS=ON -DSTRUMPACK_USE_MPI=OFF -DSTRUMPACK_USE_OPENMP=OFF -DSTRUMPACK_USE_CUDA=OFF -DCMAKE_CXX_STANDARD_LIBRARIES="-lGKlib" -DCMAKE_BUILD_TYPE=RelWithDebInfo -DCMAKE_INSTALL_PREFIX="${install_dir}" -DCMAKE_INSTALL_LIBDIR=lib -DCMAKE_CXX_COMPILER="${compiler_CXX}" -DCMAKE_C_COMPILER="${compiler_C}" -DCMAKE_Fortran_COMPILER="${compiler_F}" ..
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
