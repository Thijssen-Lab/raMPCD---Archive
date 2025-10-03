# Usage: cmake -P get_git_info.cmake <output_file>

if(NOT DEFINED output_file)
    message(FATAL_ERROR "Output file not specified. Usage: cmake -Doutput_file=<path> -P get_git_info.cmake")
endif()

# Run Git commands and get results
execute_process(  # Get the current commit hash
    COMMAND git rev-parse HEAD
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    RESULT_VARIABLE GIT_COMMIT_RESULT
    OUTPUT_VARIABLE GIT_COMMIT_HASH
    OUTPUT_STRIP_TRAILING_WHITESPACE
)

execute_process(  # Get the current branch name
    COMMAND git rev-parse --abbrev-ref HEAD
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    RESULT_VARIABLE GIT_BRANCH_RESULT
    OUTPUT_VARIABLE GIT_BRANCH_NAME
    OUTPUT_STRIP_TRAILING_WHITESPACE
)

execute_process(  # Check if the working directory is dirty (has uncommitted changes)
    COMMAND git diff --quiet --ignore-submodules HEAD
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    RESULT_VARIABLE GIT_DIRTY_RESULT
)

# Open file for writing
file(WRITE "${output_file}" "/* Auto-generated Git info header */\n")
file(APPEND "${output_file}"
    "#ifndef GIT_INFO_GENERATED\n#define GIT_INFO_GENERATED\n\n"
)

# If both commands succeeded, write the commit hash and branch name
if(GIT_COMMIT_RESULT EQUAL 0 AND GIT_BRANCH_RESULT EQUAL 0)
    file(APPEND "${output_file}" "#define GIT_COMMIT_HASH \"${GIT_COMMIT_HASH}\"\n")
    file(APPEND "${output_file}" "#define GIT_BRANCH_NAME \"${GIT_BRANCH_NAME}\"\n")
    if(GIT_DIRTY_RESULT EQUAL 0)
        file(APPEND "${output_file}" "#define GIT_IS_DIRTY 0\n")
    else()
        file(APPEND "${output_file}" "#define GIT_IS_DIRTY 1\n")
    endif()
# else fallback and denote that git info is unavailable
else()
    file(APPEND "${output_file}" "#define GIT_INFO_UNAVAILABLE\n")
    file(APPEND "${output_file}" "#define GIT_COMMIT_HASH \"\"\n")
    file(APPEND "${output_file}" "#define GIT_BRANCH_NAME \"\"\n")
    file(APPEND "${output_file}" "#define GIT_IS_DIRTY 0\n")  # fallback default
endif()

file(APPEND "${output_file}" "\n#endif // GIT_INFO_GENERATED\n")