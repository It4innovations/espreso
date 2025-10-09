#!/usr/bin/env bash

prefix="${1}"

software_name="nose2"
software_dir_name="nose2"



internal_download()
{
    # add '--python-version A.BC --platform XYZ' if downloading for a different machine
    pip download nose2 -d "${software_dir}"
}



internal_install()
{
    pip install --no-index --find-links "${software_dir}" nose2 --target "${install_dir}"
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
