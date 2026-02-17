#!/usr/bin/env bash

suffix="${1}"
compiler_CXX="${2}"
suffix="${1}"
complier_CXX="${2}"
compiler_C="${3}"
compiler_F="${4}"
bla_vendor="${5}"

software_name="PaStiX"
version="v6.4.0"
software_dir_name="pastix-${version}"



internal_download()
{
    git clone -b "${version}" https://gitlab.inria.fr/solverstack/pastix.git "${software_dir}"
    cd "${software_dir}"
    git submodule init
    git submodule update
    mv .git .git_ # so that git submodule update is not executed again in install cmake. good for offline compilation.
    sed -i 's|pastix_warning|//pastix_warning|'g common/isched_nohwloc.c
    sed -i 's/  morse_check_static_or_dynamic(CBLAS CBLAS_LIBRARIES)/  if (NOT "${CBLAS_LIBRARIES}" MATCHES "nvpl::")\n    morse_check_static_or_dynamic(CBLAS CBLAS_LIBRARIES)\n  endif()/'g cmake_modules/morse_cmake/modules/find/FindCBLAS.cmake
    sed -i 's/  morse_check_static_or_dynamic(LAPACKE LAPACKE_LIBRARIES)/  if (NOT "${LAPACKE_LIBRARIES}" MATCHES "nvpl::")\n    morse_check_static_or_dynamic(LAPACKE LAPACKE_LIBRARIES)\n  endif()/'g cmake_modules/morse_cmake/modules/find/FindLAPACKE.cmake
}



internal_install()
{
    cd "${software_dir}"
    builddir_name="build_${suffix}"
    rm -rf "${builddir_name}"
    mkdir "${builddir_name}"
    cd "${builddir_name}"
    cmake -DBLA_VENDOR="${bla_vendor}" -DBLA_THREAD=SEQ -DMETIS_LIBRARIES="-lmetis -lGKlib -lm" -DPASTIX_WITH_MPI=OFF -DPASTIX_WITH_FORTRAN=OFF -DPASTIX_INT64=OFF -DCMAKE_BUILD_TYPE=RelWithDebInfo -DCMAKE_INSTALL_PREFIX="${install_dir}" -DCMAKE_C_COMPILER="${compiler_C}" -DCMAKE_CXX_COMPILER="${compiler_CXX}" -DCMAKE_Fortran_COMPILER="${compiler_F}" -DPASTIX_WITH_CUDA=OFF -DPASTIX_WITH_PARSEC=OFF -DPASTIX_WITH_STARPU=OFF -DPASTIX_ORDERING_METIS=ON -DPASTIX_ORDERING_SCOTCH=OFF -DBUILD_SHARED_LIBS=ON ..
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
