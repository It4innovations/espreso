
Environment setup and installation of dependencies
==================================================



### Environment scripts

We allow for several concurrent instances/builds of ESPRESO. Each instance has its own waflock file (`.lock-waf_linux_${build_dir_name}`) and build directory (`${build_dir_name}`). Which instance is active is controlled by the `WAFLOCK` variable, which contains the waflock file name, and is typically set as the first thing in the env script.

Then the env script loads modules and sources dependencies (more on them later) and sets other environment variables used at compilation or runtime. Notable configure- and compile-time environment variables are:
- `CXX` - some MPI C++ compiler (`mpic++`, `mpiicpx`, ...)
- `ES_INT_WIDTH` - typically 32
- `ESPRESO_USE_WRAPPER_DNBLAS`
- `ESPRESO_USE_WRAPPER_DNSOLVER`
- `ESPRESO_USE_WRAPPER_LAPACK`
- `ESPRESO_USE_WRAPPER_SPBLAS`
- `ESPRESO_USE_WRAPPER_SPSOLVER`
- `ESPRESO_USE_WRAPPER_SCSOLVER`
- `ESPRESO_USE_WRAPPER_GPU`

And runtime-used variables:
- `OMP_PLACES`
- `OMP_PROC_BIND`
- `OMP_NUM_THREADS`
- `ESPRESO_MAP_LOCALRANK_TO_GPU`

See the existing environment scripts for examples.



### Dependency scripts

Sometimes pre-installed modules are not enough, or custom installation of a library is needed. We use relatively basic bash scripts for managing third-party dependencies.

The setup of a software dependency is split into 3 stages - download, install and source. Since this is common for all of our dependencies, we have a single boilerplate script `_common.sh`. Each dependency still has a separate script, which defines the three stages and sources `_common.sh`, which conditionally executes the stages.

The `ESPRESO_DEPENDENCIES_STAGE` environment variable controls which stages are performed. It can contain a list, in its complete form e.g. `download,install,source`. Only the listed stages are performed. The listed order is irrelevant, download is always executed first, then install and finally source. If a stage has been executed (i.e., the download or installation directory already exists), it will not be re-executed. The `ESPRESO_DEPENDENCIES_STAGE` variable does not really have to be a list, it is only checked if it contains the appropriate substring for the given stage. One can use `all`, which causes all three stages to be performed. If `ESPRESO_DEPENDENCIES_STAGE` is not set, `source` is the default value. Some environment scripts define `ESPRESO_DEPENDENCIES_STAGE=all` to always download and install the dependencies, and some leave this decision to the user.

Keep in mind, that there may be dependencies between the softwares, e.g., CMake needs to be sourced before SuiteSparse can be installed. Download stages should be independent of each other - one can download all dependencies, copy them to another machine and install+source them there.

There is the possibility of multiple installations/instances of ESPRESO on a single machine with different compilers, BLAS libraries, or even architectures (x86 and ARM). There is typically only a single directory where the software is located/downloaded, but inside, multiple `install_*` directories reside, one for each ESPRESO installation.

The `dependencies/<software>.sh` script shall:
- assign `suffix="${1}"`
    - this defines the ESPRESO installation/instance
- define `software_name` variable
    - only for printed messages, use official capitalization and spaces
    - e.g. `SuiteSparse`
- define `software_dir_name` variable
    - name of the directory inside `dependencies`, useful to include software version (so if the version is updated, it will not recognize the old version)
    - e.g. `suitesparse-7.6.0`
- define function `internal_download`
    - it shall download the software into the directory `${software_dir}`
- define function `internal_install`
    - it can assume that the software is already downloaded in `${software_dir}`
    - it shall (build and) install the software into `${install_dir}`
- define function `internal_source`
    - it can assume that the software is already installed in `${install_dir}`
    - it shall modify the environment (e.g., `PATH`) to make the software available
    - if `ESPRESO_DEPENDENCIES_PRINT_VAR_UPDATE` is non-empty, it shall print the updates to common `*PATH` environment variables
- `source "env/dependencies/_common.sh"`

Behavior of the `_common.sh` script:
- defines variables:
    - `espreso_root_dir` - the root ESPRESO directory
    - `dependencies_dir` - directory where dependencies are installed, typically `<esp_root>/dependencies`
    - `software_dir` - directory where the particular software dependency is located, e.g. `<esp_root>/dependencies/SuiteSparse-7.6.0`
    - `install_dir` - directory where the software dependency shall be installed, e.g. `<esp_root>/dependencies/SuiteSparse-7.6.0/install_karolina_gcc_mkl`
- based on the `ESPRESO_DEPENDENCIES_STAGE` variable, calls
    - `internal_download`, if `${software_dir}` does not exist
    - `internal_install`, if `${install_dir}` does not exist
    - `internal_source`
    - download and install stages are called in a sub-shell, feel free to cd or modify variables

Before sourcing the dependency scripts in the environment script, one should first source the `_prologue.sh` script. Then source the dependency scripts, and finally source `_epilogue.sh`. The dependency scripts (or, actually, `_common.sh`) modify the `ESPRESO_DEPENDENCIES_FAIL` variable, and these prologue and epilogue scripts set it up and conditionally print the failure message.
