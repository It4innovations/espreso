
Environment setup and installation of dependencies
==================================================



### Environment scripts

The scripts `env/*.sh` are made to set up the environment on a given system. They load software modules and setup environment variables used later at compilation and runtime of ESPRESO. Each environment script creates a separate build directory, `build` is a symlink to the currently-active one.

Source the appropriate environment script before compiling and/or running ESPRESO.

### Dependencies

Internally, most of the environment scripts source several third-party software dependencies scripts, located in the `env/dependencies` directory. By default, the dependency scripts only setup the environment variables (like `PATH`) to make the dependency visible - if the dependency is not installed, an error is printed. To also download and install the dependencies, set `ESPRESO_DEPENDENCIES_STAGE=all` before sourcing the environment script.

The source code and binaries of the dependencies will be downloaded and installed in the `dependencies` directory. It is allowed be a symlink to some other better-suited filesystem.
