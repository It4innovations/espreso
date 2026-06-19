#!/usr/bin/env bash

suffix="${1}"
version="${2}"
components="${3}" # just any list, I substring-search for: compiler,mkl,dpl,mpi

software_name="Intel oneAPI toolkit ${version}"
software_dir_name="oneAPI-${version}"



if [ "${version}" == "2026.0.0" ]; then
    my_installer_url="https://registrationcenter-download.intel.com/akdlm/IRC_NAS/71180075-e4e3-4c6f-bbbb-19017ed0cf7d/intel-oneapi-toolkit-2026.0.0.198_offline.sh"
else
    # use something invalid so it fails
    my_installer_url="https://registrationcenter-download.intel.com/akdlm/IRC_NAS/uuid/installer.sh"
fi
my_installer_name=$(echo "${my_installer_url}" | rev | cut -d/ -f1 | rev)

compose_components_for_installer()
{
    components_installer=""
    if [[  "${components}" == *"compiler"* ]]; then
        components_installer="${components_installer}:intel.oneapi.lin.dpcpp-cpp-compiler"
    fi
    if [[  "${components}" == *"mkl"* ]]; then
        components_installer="${components_installer}:intel.oneapi.lin.mkl.devel"
    fi
    if [[  "${components}" == *"dpl"* ]]; then
        components_installer="${components_installer}:intel.oneapi.lin.dpl"
    fi
    if [[  "${components}" == *"mpi"* ]]; then
        components_installer="${components_installer}:intel.oneapi.lin.mpi.devel"
    fi

    # components list, for 2026.0.0:
    # intel.oneapi.lin.dpcpp_dbg          2026.0.0+220   false     Intel® Distribution for GDB*                    
    # intel.oneapi.lin.dpl                2022.12.0+345  false     Intel® oneAPI DPC++ Library                     
    # intel.oneapi.lin.tbb.devel          2023.0.0+724   false     Intel® oneAPI Threading Building Blocks         
    # intel.oneapi.lin.ccl.devel          2022.0.0+49301 false     Intel® oneAPI Collective Communications Library 
    # intel.oneapi.lin.dpcpp-cpp-compiler 2026.0.0+947   false     Intel® oneAPI DPC++/C++ Compiler                
    #  └─intel.oneapi.lin.dpl             2022.12.0+345  false      └─Intel® oneAPI DPC++ Library                  
    # intel.oneapi.lin.ifort-compiler     2026.0.0+947   false     Intel® Fortran Compiler                         
    # intel.oneapi.lin.ipp.devel          2026.0.0+717   false     Intel® Integrated Performance Primitives        
    # intel.oneapi.lin.ippcp.devel        2026.0.0+471   false     Intel® Cryptography Primitives Library          
    # intel.oneapi.lin.mkl.devel          2026.0.0+908   false     Intel® oneAPI Math Kernel Library               
    # intel.oneapi.lin.vtune              2026.0.0+325   false     Intel® VTune(TM) Profiler                       
    # intel.oneapi.lin.dnnl               2026.0.0+688   false     Intel® oneAPI Deep Neural Network Library       
    #  └─intel.oneapi.lin.tbb.devel       2023.0.0+724   false      └─Intel® oneAPI Threading Building Blocks      
    # intel.oneapi.lin.mpi.devel          2021.18.0+745  false     Intel® MPI Library
}



internal_download()
{
    mkdir -p "${software_dir}"
    cd "${software_dir}"

    "${espreso_root_dir}/env/dependencies/_download.sh" "${my_installer_url}"
}



internal_install()
{
    cd "${software_dir}"

    compose_components_for_installer

    sh "${my_installer_name}" \
        --remove-extracted-files yes \
        -a \
        --action install \
        --silent \
        --eula accept \
        --components "${components_installer}" \
        --install-dir "${install_dir}"
}



internal_source()
{
    if [[  "${components}" == *"compiler"* ]]; then
        source "${install_dir}/compiler/latest/env/vars.sh"
    fi
    if [[  "${components}" == *"mkl"* ]]; then
        source "${install_dir}/mkl/latest/env/vars.sh"
    fi
    if [[  "${components}" == *"dpl"* ]]; then
        source "${install_dir}/dpl/latest/env/vars.sh"
    fi
    if [[  "${components}" == *"mpi"* ]]; then
        source "${install_dir}/mpi/latest/env/vars.sh"
    fi

}



source "env/dependencies/_common.sh"
