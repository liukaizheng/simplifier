cmake_minimum_required(VERSION 3.16)

if(CLANG_FORMAT_EXECUTABLE)
    set(clang_format "${CLANG_FORMAT_EXECUTABLE}")
else()
    find_program(clang_format NAMES clang-format)
endif()
if(NOT clang_format)
    message(FATAL_ERROR "clang-format not found. Add it to PATH or configure with -DCLANG_FORMAT_EXECUTABLE=<path>.")
endif()

get_filename_component(source_root "${CMAKE_CURRENT_LIST_DIR}/.." ABSOLUTE)
foreach(dir IN ITEMS include src bench tests)
    file(GLOB_RECURSE dir_sources "${source_root}/${dir}/*.cpp" "${source_root}/${dir}/*.hpp")
    list(APPEND sources ${dir_sources})
endforeach()

execute_process(
    COMMAND "${clang_format}" --style=file -i ${sources}
    RESULT_VARIABLE result)
if(NOT result STREQUAL "0")
    message(FATAL_ERROR "clang-format failed: ${result}")
endif()
