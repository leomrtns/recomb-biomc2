# This file is part of biomc2, Bayesian inference of recombination breakpoints.
# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: GPL-2.0-or-later
# Fetch current libyaml only when a usable development installation is absent.

include_guard(GLOBAL)
set(_biomc2_libyaml_module_dir "${CMAKE_CURRENT_LIST_DIR}")

function(biomc2_find_libyaml)
  list(PREPEND CMAKE_MODULE_PATH "${_biomc2_libyaml_module_dir}")
  find_package(LibYAML QUIET MODULE)
  if(LibYAML_FOUND)
    return()
  endif()

  include(FetchContent)
  # libyaml's tests and directory defaults belong to its own build directory.
  set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)
  set(BUILD_TESTING OFF)
  set(INSTALL_LIB_DIR "${CMAKE_INSTALL_LIBDIR}")
  set(INSTALL_BIN_DIR "${CMAKE_INSTALL_BINDIR}")
  set(INSTALL_INCLUDE_DIR "${CMAKE_INSTALL_INCLUDEDIR}")
  set(INSTALL_CMAKE_DIR "${CMAKE_INSTALL_LIBDIR}/cmake/yaml")
  FetchContent_Declare(libyaml
    GIT_REPOSITORY https://github.com/yaml/libyaml.git
    GIT_TAG master
    GIT_SHALLOW TRUE)
  FetchContent_MakeAvailable(libyaml)
  install(FILES "${libyaml_SOURCE_DIR}/License"
    DESTINATION "${CMAKE_INSTALL_DATADIR}/licenses/libyaml")
  # Static libyaml also participates in shared biomc2 builds and parent projects.
  set_target_properties(yaml PROPERTIES POSITION_INDEPENDENT_CODE ON)
  add_library(LibYAML::LibYAML INTERFACE IMPORTED)
  set_target_properties(LibYAML::LibYAML PROPERTIES INTERFACE_LINK_LIBRARIES yaml)
endfunction()
