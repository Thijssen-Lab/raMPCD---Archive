cmake_minimum_required(VERSION 3.26)  # This is somewhat flexible, but 3.24 is needed for FetchContent improvements
project(raMPCD)
set(CMAKE_CXX_STANDARD 17)

### Configure default build type ##########################################################################################
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  message(STATUS "No build type specified. Defaulting to Release.")
  set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Choose the build type." FORCE)
endif()

# Provide user options
set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "RelWithDebInfo" "MinSizeRel")


### Kokkos pre-include setup ###########################################################################################

### Set up execution space for Kokkos
# Define valid execution spaces and get which one user wants to use (serial is default)
set(VALID_EXECUTION_SPACES "serial" "omp" "cuda")
set(EXECUTION_SPACE "serial" CACHE STRING "Execution space for Kokkos (valid options: ${VALID_EXECUTION_SPACES})")
set_property(CACHE EXECUTION_SPACE PROPERTY STRINGS ${VALID_EXECUTION_SPACES})
if(NOT ${EXECUTION_SPACE} IN_LIST VALID_EXECUTION_SPACES)
	message(FATAL_ERROR "Invalid execution space '${EXECUTION_SPACE}' specified. Valid options are: ${VALID_EXECUTION_SPACES}")
endif()

# Clear all kokkos backend cache variables to prevent stale user settings
foreach(space SERIAL OPENMP CUDA THREADS HIP SYCL)
    unset(Kokkos_ENABLE_${space} CACHE)
endforeach()

# Prevent user from directly enabling Kokkos backends
foreach(space SERIAL OPENMP CUDA THREADS HIP SYCL)
	if (DEFINED Kokkos_ENABLE_${space} AND Kokkos_ENABLE_${space})
		message(FATAL_ERROR "Kokkos backend '${space}' cannot be enabled directly. Use EXECUTION_SPACE to select the execution space.")
	endif()
endforeach()

# Set the Kokkos execution space based on user input
if(EXECUTION_SPACE STREQUAL "serial")
	set(Kokkos_ENABLE_SERIAL ON CACHE BOOL "" FORCE)
elseif(EXECUTION_SPACE STREQUAL "omp")
	set(Kokkos_ENABLE_OPENMP ON CACHE BOOL "" FORCE)
elseif(EXECUTION_SPACE STREQUAL "cuda")
	set(Kokkos_ENABLE_CUDA ON CACHE BOOL "" FORCE)
	set(Kokkos_ENABLE_SERIAL ON CACHE BOOL "" FORCE)  # Need at least one host space
endif()

### Add some extra Kokkos options if doing a debug build
if(CMAKE_BUILD_TYPE STREQUAL "Debug")
	# Enable Kokkos debugging features
	set(Kokkos_ENABLE_DEBUG ON CACHE BOOL "" FORCE)
	# Enable bounds checking
	set(Kokkos_ENABLE_DEBUG_BOUNDS_CHECK ON CACHE BOOL "" FORCE)
	# Set debug flag for some extra custom debugging features
	add_compile_definitions(DEBUG_BUILD)

	# treats warnings as errors
    add_compile_options(-Wall -Wextra -Wpedantic)
endif()

### Package Downloading ################################################################################################
include(FetchContent)

# Argparse - https://github.com/p-ranav/argparse
FetchContent_Declare(
	argparse
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
	URL https://github.com/p-ranav/argparse/archive/refs/tags/v3.2.zip
)
FetchContent_MakeAvailable(argparse)

# Yaml-cpp - https://github.com/jbeder/yaml-cpp
FetchContent_Declare(
    yaml-cpp
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
	URL https://github.com/jbeder/yaml-cpp/archive/refs/tags/0.8.0.zip
)
FetchContent_MakeAvailable(yaml-cpp)

# Kokkos - https://github.com/kokkos/kokkos
FetchContent_Declare(
  	Kokkos
	DOWNLOAD_EXTRACT_TIMESTAMP TRUE
	URL https://github.com/kokkos/kokkos/archive/refs/tags/4.6.02.zip
)
FetchContent_MakeAvailable(Kokkos)

# Cabana - https://github.com/ECP-copa/Cabana
# Note: this is installed slightly differently - native cmake install assumes you install this discretely, but we don't want to do that
FetchContent_Declare(
	Cabana
	DOWNLOAD_EXTRACT_TIMESTAMP TRUE
	URL https://github.com/ECP-copa/Cabana/archive/refs/tags/0.7.0.zip
)
FetchContent_Populate(Cabana)  # do NOT MakeAvailable, we just want the source files since it's a header-only library

### Configure dependencies #####################################################################################################

### Kokkos generic setup

# Execution space specific setup
if(Kokkos_ENABLE_CUDA)
	# If Cuda is enabled, then we're in pure cuda mode
	# needed to enable lambda functionality for cuda compilation (Note kokkos_check doesn't work for inline builds)
	SET(Kokkos_ENABLE_Cuda_Lambda ON)  # redundant since Kokkos 4.0 but keeping this for safety
elseif(Kokkos_ENABLE_SERIAL)
	# if cuda is off, but serial is on, then we are in pure serial mode
	# disable atomics if so
	set(Kokkos_ENABLE_ATOMICS_BYPASS ON CACHE BOOL "" FORCE)
endif()


### Cabana setup
# Don't think this is kosher, but it works for me ¯\_(ツ)_/¯
add_library(Cabana INTERFACE)  # mark cabana as an interface library (virtual library)
configure_file(
	${cabana_SOURCE_DIR}/core/src/Cabana_Core_Config.hpp.cmakein
	${cabana_SOURCE_DIR}/core/src/Cabana_Core_Config.hpp
)
target_include_directories(Cabana INTERFACE
	${cabana_SOURCE_DIR}/core/src
)
target_link_libraries(Cabana INTERFACE Kokkos::kokkos)  # link Cabana to Kokkos

### Main ###############################################################################################################

add_subdirectory(raMPCD)

### Miscellaneous ######################################################################################################

