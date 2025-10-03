# Glob headers and sources
file(GLOB_RECURSE HEADERS "${PROJECT_SOURCE_DIR}/raMPCD/*.h")  # unnecessary, but here in case needed later
file(GLOB_RECURSE SOURCES "${PROJECT_SOURCE_DIR}/raMPCD/*.cpp")

# Git info header generation
set(GIT_INFO_HEADER "${CMAKE_BINARY_DIR}/Generated/git_info.h")
set(GIT_INFO_SCRIPT "${CMAKE_SOURCE_DIR}/Utils/CMake/get_git_info.cmake")
add_custom_command(  # register build step to generate git_info.h
    OUTPUT ${GIT_INFO_HEADER}
    COMMAND ${CMAKE_COMMAND} -Doutput_file=${GIT_INFO_HEADER} -P ${GIT_INFO_SCRIPT}
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    COMMENT "Generating git_info.h from Git metadata"
    VERBATIM
)
add_custom_target(generate_git_info DEPENDS ${GIT_INFO_HEADER})

# Prepare executable
add_executable(raMPCD.out
    ${PROJECT_SOURCE_DIR}/raMPCD/main.cpp
    ${SOURCES}
    ${GIT_INFO_HEADER}
)
add_dependencies(raMPCD.out generate_git_info)  # Ensure git info is generated before building the executable

target_include_directories(raMPCD.out
    PRIVATE
        ${PROJECT_SOURCE_DIR}/raMPCD
        ${CMAKE_BINARY_DIR}/Generated  # Include directory for any generated headers
)

target_link_libraries(
    raMPCD.out
    PRIVATE
        yaml-cpp
        argparse
        kokkos
        Cabana
)

# Move the executable to the root build directory at the end
set_target_properties(raMPCD.out PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}
)