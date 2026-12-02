cmake_minimum_required(VERSION 3.16)
project(feature_mesh VERSION 1.0 LANGUAGES CXX)

# Keep the optional formatting target local to standalone builds.
if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
  set(CLANG_FORMAT_EXECUTABLE "" CACHE FILEPATH "Path to clang-format (defaults to searching PATH)")
  add_custom_target(format
    COMMAND "${CMAKE_COMMAND}" "-DCLANG_FORMAT_EXECUTABLE=${CLANG_FORMAT_EXECUTABLE}"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/Format.cmake"
    COMMENT "Formatting C++ sources with clang-format"
    VERBATIM)
endif()

add_library(feature_mesh src/simplify.cpp src/obj.cpp src/facet_paint.cpp)
target_include_directories(feature_mesh PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(feature_mesh PUBLIC cxx_std_17)
if(MSVC)
  target_compile_options(feature_mesh PRIVATE /W4 /permissive-)
else()
  target_compile_options(feature_mesh PRIVATE -Wall -Wextra -Wpedantic)
endif()
# The auto adapter is private to the CLI; the public feature_mesh API stays strict.
add_library(mesh_cli_pipeline STATIC src/topology.cpp src/collinear.cpp src/frozen_patch.cpp)
target_link_libraries(mesh_cli_pipeline PUBLIC feature_mesh)
if(MSVC)
  target_compile_options(mesh_cli_pipeline PRIVATE /W4 /permissive-)
else()
  target_compile_options(mesh_cli_pipeline PRIVATE -Wall -Wextra -Wpedantic)
endif()
add_executable(mesh_simplify src/main.cpp)
target_link_libraries(mesh_simplify PRIVATE mesh_cli_pipeline)

option(FM_BUILD_BENCHMARK "Build the folded surface benchmark and sampled error evaluator" ON)
if(FM_BUILD_BENCHMARK)
  add_executable(grid_bench bench/grid_bench.cpp)
  target_link_libraries(grid_bench PRIVATE feature_mesh)
  add_executable(surface_error bench/surface_error.cpp)
  target_include_directories(surface_error PRIVATE src)
  target_link_libraries(surface_error PRIVATE feature_mesh)
  if(WIN32)
    target_link_libraries(grid_bench PRIVATE psapi)
  endif()
endif()

include(CTest)
if(BUILD_TESTING)
  add_executable(mesh_tests tests/tests.cpp)
  target_link_libraries(mesh_tests PRIVATE feature_mesh)
  add_test(NAME mesh_invariants COMMAND mesh_tests)
  add_executable(topology_tests tests/topology_tests.cpp)
  target_include_directories(topology_tests PRIVATE src)
  target_link_libraries(topology_tests PRIVATE mesh_cli_pipeline)
  add_test(NAME topology_recovery COMMAND topology_tests)
  add_executable(paint_tests tests/paint_tests.cpp)
  target_include_directories(paint_tests PRIVATE src)
  target_link_libraries(paint_tests PRIVATE mesh_cli_pipeline)
  add_test(NAME paint_preservation COMMAND paint_tests ${CMAKE_CURRENT_BINARY_DIR}/paint-fixtures)
  add_test(NAME cli_contract COMMAND ${CMAKE_COMMAND} -DAPP=$<TARGET_FILE:mesh_simplify>
    -DWORK=${CMAKE_CURRENT_BINARY_DIR}/cli-fixtures -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/cli.cmake)
  if(FM_BUILD_BENCHMARK)
    add_test(NAME sampled_distance COMMAND ${CMAKE_COMMAND} -DAPP=$<TARGET_FILE:surface_error>
      -DWORK=${CMAKE_CURRENT_BINARY_DIR}/distance-fixtures -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/distance.cmake)
  endif()
endif()
