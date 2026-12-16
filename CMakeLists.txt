# This file is part of biomc2, Bayesian inference of recombination breakpoints.
# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT
# Build the CLI tools, their regression checker and the Curupixa dependency.

cmake_minimum_required(VERSION 3.16)
project(biomc2 VERSION 2.0.1 LANGUAGES C)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
include(CTest)
include(cmake/Curupixa.cmake)
biomc2_find_curupixa()
include(cmake/LibYAML.cmake)
biomc2_find_libyaml()

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
  set(biomc2_top_level ON)
else()
  set(biomc2_top_level OFF)
endif()
option(BIOMC2_INSTALL "Generate biomc2 installation rules" ${biomc2_top_level})

configure_file(cmake/config.h.in generated/biomc2_config.h @ONLY)

set(biomc2_common_sources
  src/bipartition.c
  src/biomc2.c
  src/biomc2_rng.c
  src/hashtable.c
  src/nexus.c
  src/nexus_alignment.c
  src/nexus_tree.c
  src/topology.c
  src/topology_distance.c)
set(biomc2_sampler_sources
  src/spr.c
  src/phylogeny.c
  src/likelihood.c
  src/linked_topol.c
  src/chain_data.c
  src/update_chain_params.c
  src/update_chain_topology.c
  src/convergence.c
  src/run_sampler.c)
list(APPEND biomc2_sampler_sources src/sampler_config.c)
set(biomc2_summary_sources
  src/summary.c
  src/empirical_frequency.c
  src/summary_profile.c
  src/summary_cluster.c)

# The embeddable library and Curupixa both follow BUILD_SHARED_LIBS. All CLI
# wrappers call the same implementation used by library clients.
add_library(biomc2_library
  ${biomc2_common_sources}
  ${biomc2_sampler_sources}
  ${biomc2_summary_sources}
  src/context.c
  src/curupixa_bridge.c
  src/main.c
  src/main_summary.c
  src/main_distance.c
  src/main_sprdist.c)
add_library(biomc2::biomc2 ALIAS biomc2_library)
set_target_properties(biomc2_library PROPERTIES
  OUTPUT_NAME biomc2 EXPORT_NAME biomc2
  VERSION ${PROJECT_VERSION} SOVERSION 2
  POSITION_INDEPENDENT_CODE ON)
target_compile_features(biomc2_library PUBLIC c_std_17)
target_compile_definitions(biomc2_library PRIVATE BIOMC2_MANAGED_RUNTIME)
target_include_directories(biomc2_library
  PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated"
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/biomc2>)
target_link_libraries(biomc2_library PUBLIC
  curupixa::core curupixa::runtime curupixa::phylogenetics)
target_link_libraries(biomc2_library PRIVATE LibYAML::LibYAML)

foreach(command sampler summarise distance sprdist)
  if(command STREQUAL "sampler")
    set(program biomc2)
    set(output_name biomc2)
  else()
    set(program biomc2_${command})
    set(output_name biomc2.${command})
  endif()
  if(command STREQUAL "summarise")
    set(command_id BIOMC2_SUMMARY)
  else()
    string(TOUPPER "BIOMC2_${command}" command_id)
  endif()
  add_executable(${program} src/cli.c)
  target_compile_definitions(${program} PRIVATE BIOMC2_CLI_COMMAND=${command_id})
  target_link_libraries(${program} PRIVATE biomc2::biomc2)
  set_target_properties(${program} PROPERTIES OUTPUT_NAME ${output_name})
endforeach()
set(biomc2_programs biomc2 biomc2_summarise biomc2_distance biomc2_sprdist)
foreach(program IN LISTS biomc2_programs)
  set_target_properties(${program} PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/src")
endforeach()

if(BIOMC2_INSTALL)
  # Resolve libraries relative to the installed executable and library itself,
  # including when the prefix is moved after installing bundled shared libraries.
  file(RELATIVE_PATH biomc2_bin_to_lib
    "${CMAKE_INSTALL_FULL_BINDIR}"
    "${CMAKE_INSTALL_FULL_LIBDIR}")
  if(APPLE)
    set(biomc2_loader_path "@loader_path")
  elseif(UNIX)
    set(biomc2_loader_path "$ORIGIN")
  endif()
  if(DEFINED biomc2_loader_path)
    set_target_properties(biomc2_library PROPERTIES
      INSTALL_RPATH "${biomc2_loader_path}"
      INSTALL_RPATH_USE_LINK_PATH TRUE)
    foreach(program IN LISTS biomc2_programs)
      set_target_properties(${program} PROPERTIES
        INSTALL_RPATH "${biomc2_loader_path}/${biomc2_bin_to_lib}"
        INSTALL_RPATH_USE_LINK_PATH TRUE)
    endforeach()
  endif()
  install(TARGETS biomc2_library EXPORT biomc2Targets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  install(TARGETS ${biomc2_programs} RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  install(FILES src/context.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/biomc2)
  install(PROGRAMS scripts/biomc2.plot DESTINATION ${CMAKE_INSTALL_BINDIR})
  install(FILES COPYING DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/biomc2)
  install(EXPORT biomc2Targets NAMESPACE biomc2::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/biomc2)
  configure_package_config_file(cmake/biomc2Config.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/biomc2Config.cmake"
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/biomc2)
  write_basic_package_version_file("${CMAKE_CURRENT_BINARY_DIR}/biomc2ConfigVersion.cmake"
    VERSION ${PROJECT_VERSION} COMPATIBILITY SameMajorVersion)
  install(FILES
    cmake/FindLibYAML.cmake
    "${CMAKE_CURRENT_BINARY_DIR}/biomc2Config.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/biomc2ConfigVersion.cmake"
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/biomc2)
endif()

if(BUILD_TESTING)
  find_package(Python3 3.10 REQUIRED COMPONENTS Interpreter)
  find_package(Threads REQUIRED)
  add_executable(biomc2_likelihood_check tests/likelihood_check.c)
  target_link_libraries(biomc2_likelihood_check PRIVATE biomc2::biomc2)
  target_include_directories(biomc2_likelihood_check PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/generated")
  set_target_properties(biomc2_likelihood_check PROPERTIES
    OUTPUT_NAME likelihood-check
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/src")
  add_test(NAME biomc2_regression
    COMMAND "${CMAKE_COMMAND}" -E env
      "BIOMC2_BINDIR=$<TARGET_FILE_DIR:biomc2>"
      "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/regression.py")
  set_tests_properties(biomc2_regression PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
  add_test(NAME biomc2_config_summary
    COMMAND "${CMAKE_COMMAND}" -E env
      "BIOMC2_BINDIR=$<TARGET_FILE_DIR:biomc2>"
      "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/config_summary.py")
  set_tests_properties(biomc2_config_summary PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
  add_executable(biomc2_context_check tests/context_check.c)
  target_link_libraries(biomc2_context_check PRIVATE biomc2::biomc2 Threads::Threads)
  if(NOT BUILD_SHARED_LIBS AND CMAKE_SYSTEM_NAME STREQUAL "Linux"
      AND CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_definitions(biomc2_context_check PRIVATE BIOMC2_TEST_WRAP_RECOVERY)
    target_link_options(biomc2_context_check PRIVATE
      -Wl,--wrap=crpx_likelihood_session_evaluate -Wl,--wrap=crpx_tree_proposal_apply)
  endif()
  add_test(NAME biomc2_context
    COMMAND biomc2_context_check
      "${CMAKE_CURRENT_SOURCE_DIR}/example/paup.tre"
      "${CMAKE_CURRENT_SOURCE_DIR}/example/paup.nexus")
  add_executable(biomc2_alignment_check tests/alignment_check.c)
  target_link_libraries(biomc2_alignment_check PRIVATE biomc2::biomc2)
  target_include_directories(biomc2_alignment_check PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/generated")
  add_test(NAME biomc2_alignment COMMAND biomc2_alignment_check)
  set_tests_properties(biomc2_alignment PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
endif()
