
Knowledge base
==============

Random useful facts and bits of information about ESPRESO.

No particular order, just some random, notes, explanation of unintuitive design, edge cases, etc.

Might be useful as an input to AI.



Content
-------

metis can be set up with 32 or 64-bit integers.
parmetis does not have its own integer size, it takes the integer size from metis

metis provides option to select between 32 or 64-bit floating point type (float or double).
but this is only used in metis functions which we don't use, so we don't need to set the size of the floating point type

during the download phase, we modify GKlib source code to use GKrand instead of rand() and make the GKrand-related global variables thread-private. this is to avoid serialization when metis is called concurrently from multiple threads

the `rm -rf "${builddir_name}"` in dependencies install scripts where CMake is used, is there to clean all previous cmake and build files, mainly cached cmake variables, which could have persisted from previous failed cmake configuration, and now might be different

sometimes, CMake installs into lib/, sometimes into lib64/. This is influenced mainly by the system (Debian-like have lib/, other lib64) and also by the CMakeLists. We override the automatic system selection for some dependencies by setting -DCMAKE_INSTALL_LIBDIR=lib, so that we don't have to add both lib and lib64 into *PATH environment variables.
