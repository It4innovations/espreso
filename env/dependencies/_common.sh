#!/usr/bin/env bash

if [ ! -f "env/dependencies/_common.sh" ]
then
    (
        echo
        echo "This script must be called from the ESPRESO root directory"
        echo
    ) >&2
    return
fi

stage="${ESPRESO_DEPENDENCIES_STAGE}"
if [ "${stage}" == "" ]
then
    stage="source"
fi

do_download=0
do_install=0
do_source=0
if [ "${stage}" == "all" ] || [[ ${stage} == *"download"* ]]; then do_download=1; fi
if [ "${stage}" == "all" ] || [[ ${stage} == *"install"*  ]]; then do_install=1;  fi
if [ "${stage}" == "all" ] || [[ ${stage} == *"source"*   ]]; then do_source=1;   fi

espreso_root_dir="${PWD}"
dependencies_dir="${espreso_root_dir}/dependencies"
software_dir="${dependencies_dir}/${software_dir_name}"
install_dir_name="install_${suffix}"
install_dir="${software_dir}/${install_dir_name}"

mkdir -p "${dependencies_dir}"



if [ "${do_download}" == 1 ]
then
    if [ ! -d "${software_dir}" ]
    then
        echo "Starting download of ${software_name}"
        (
            set -e
            internal_download
        ) || {
            echo "Download of ${software_name} failed" >&2
            export ESPRESO_DEPENDENCIES_FAIL+="Download ${software_name}:"
        }
        echo "Finished download of ${software_name}"
    fi
fi



if [ "${do_install}" == 1 ]
then
    if [ ! -d "${install_dir}" ]
    then
        echo "Starting installation of ${software_name}"
        (
            set -e
            if [ ! -d "${software_dir}" ]
            then
                echo "Cannot install ${software_name}:" >&2
                echo "  ${software_name} is not downloaded in '${software_dir}'" >&2
                echo "  Please download ${software_name} first" >&2
                false
            fi
            internal_install
        ) || {
            echo "Install of ${software_name} failed" >&2
            export ESPRESO_DEPENDENCIES_FAIL+="Install ${software_name}:"
        }
        echo "Finished installation of ${software_name}"
    fi
fi



if [ "${do_source}" == 1 ]
then
    {
        if [ ! -d "${install_dir}" ]
        then
            echo "Cannot source ${software_name}:" >&2
            echo "  ${software_name} is not installed in '${install_dir}'" >&2
            echo "  Please install ${software_name} first" >&2
            false
        else
            # echo "Sourcing ${software_name}"
            internal_source
        fi
    } || {
        echo "Source of ${software_name} failed" >&2
        export ESPRESO_DEPENDENCIES_FAIL+="Source ${software_name}:"
    }
fi



if [ "${do_download}" == 0 ] && [ "${do_install}" == 0 ] && [ "${do_source}" == 0 ]
then
    echo "Nothing happened for dependency ${software_name}. Make sure ESPRESO_DEPENDENCIES_STAGE is set correctly."
    export ESPRESO_DEPENDENCIES_FAIL+="Noop ${software_name}:"
fi
