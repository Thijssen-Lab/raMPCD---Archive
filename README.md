# (Archive) raMPCD - reactive active Multi-Particle Collision Dynamics

**Note, this repository is set up as an archive, providing a snapshot of the raMPCD solver as of October 2025. The repository is compilable with the instructions below, but does documentation or visualisation.**

raMPCD is a Multi-Particle Collision Dynamics (MPCD) fluid solver, designed for simulating active fluids with complex geometries and solutes.

## Requirements
raMPCD relies on C++17 and a C++ compiler that supports it.
It relies on Cmake for compilation, with a minimum version of 3.26 - It can be set lower with slight modifications to the root CMakeLists.txt file.

For CUDA builds there are additional requirements:
- A CUDA-capable Nvidia GPU is required
- The appropriate CUDA toolkit must be installed and available in your PATH (otherwise CMake will not find it)
  - Note that WSL support for CUDA requires a specific version of the Nvidia driver for WSL, rather than the distribution provided package - See [here](https://docs.nvidia.com/cuda/wsl-user-guide/index.html#getting-started-with-cuda-on-wsl-2) for more details.
- Due to the way raMPCD has been programmed, CUDA version 8 is required
  - This is needed for easier dereferencing of the `this` pointer within Kokkos kernels written as lambdas (see [here](https://github.com/ibaned/lambda_users_guide#lambdas-inside-classes-with-cuda) for more details).

## Build Instructions
raMPCD uses CMake for building, and will download and link all dependencies automatically during the build process.
To build raMPCD, follow these steps:
1. Clone the repository and `cd` to it
2. Make a build directory and `cd` into it.
3. Run `cmake .. -DEXECUTION_SPACE=<space> -DCMAKE_BUILD_TYPE=<build type>` to configure the build. 
   - The default `<space>` value is `serial`, but the following options are supported:
      - `serial`: Runs the simulation in serial mode.
      - `omp`: Runs the simulation with OpenMP (CPU parallelism).
      - `cuda`: Runs the simulation with CUDA (Nvidia GPU parallelism).
   - The default `<build type>` is `Release`, but standard CMake build types are supported, of which the most relevant are:
      - `Release`: Default. Enables optimisation, disables debug symbols. Use for production simulation runs using raMPCD.
      - `Debug`: Disables optimisation, enables debug symbols, extended warnings, and various debug features in raMPCD. Use for development of the raMPCD codebase. 
      - `RelWithDebInfo`: Enables optimisation and debug symbols. Use for benchmarking, profiling, and debugging optimisation-related bugs.
4. Execute `make` to build the project. 
   - Optionally, you can speed up compilation by specifying the number of parallel jobs with `make -j <num_jobs>`.

Note that each execution space you intend to compile requires its own build directory, or more specifically, the unique files configured by step 3 above.
As such, it is recommended to prepare multiple build directories and configure CMake for each of those.

### Debug specific testing features
When building in `Debug` mode, raMPCD will enable several internal testing features to help with development. 
These are denoted with `#ifdef DEBUG_BUILD` in the codebase, and include:
1. Extra checks for NaNs in various places in the codebase.
2. For boundaries:
    - Extra logging of the number of particles interacting with each boundary, under the DEBUG log level
    - Checks for negative cross times in boundary collisions
3. Checks that momentum is conserved by collision operations

## Running raMPCD
raMPCD can be ran from the command line with:
```bash
./raMPCD.out -i <input-file> -o <output-dir>
```
where `<input-file>` is a YAML configuration file describing the simulation to be run, and `<output-dir>` is the directory to which output files will be written.
The input file and output directory are both required.

Further command line options for raMPCD can be found by passing it the `-h` or `--help` flags.

## Credits
raMPCD is developed by the FLOCK (Thijssen Lab) at the Niels Bohr Institute, Copenhagen University.
Initial development was done by lead developer Timofey Kozhukhov, with help from the rest of the FLOCK team.
Particular thanks to:
- TODO: Add credits to the FLOCK team and other contributors

Much of the design of raMPCD was inspired by the [NIAMH MPCD](https://github.com/Shendruk-Lab/NIAMH-MPCD) codebase.

### Dependencies
The project makes use of several dependencies, all of which are automatically downloaded and linked by CMake during the build process.
These dependencies have fixed versions, and are:
- [Argparse](https://github.com/p-ranav/argparse) v3.2
- [yaml-cpp](https://github.com/jbeder/yaml-cpp) v0.8.0
- [Kokkos](https://github.com/kokkos/kokkos) v4.6.02
- [Cabana](https://github.com/ECP-copa/Cabana) v0.7.0
