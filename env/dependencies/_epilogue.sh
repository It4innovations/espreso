#!/usr/bin/env bash

if [ -n "${ESPRESO_DEPENDENCIES_FAIL}" ]
then
    (
        echo
        echo "Some dependencies failed:"
        IFS=':' read -ra dep_names <<< "${ESPRESO_DEPENDENCIES_FAIL}"
        for dep_name in "${dep_names[@]}"; do
            echo "    ${dep_name}"
        done
        echo "It is recommended to cleanup the environment before continuing"
        echo "To download and install dependencies, re-run with ESPRESO_DEPENDENCIES_STAGE=all"
        echo
    ) >&2
    return 1
fi
