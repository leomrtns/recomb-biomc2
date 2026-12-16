# This file is part of biomc2, Bayesian inference of recombination breakpoints.
# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: GPL-2.0-or-later
# Discover libyaml through parent targets, its CMake package or system metadata.

if(TARGET LibYAML::LibYAML)
  set(LibYAML_FOUND TRUE)
  return()
endif()

foreach(candidate yaml yaml::yaml libyaml::yaml)
  if(TARGET ${candidate})
    set(LibYAML_TARGET ${candidate})
    break()
  endif()
endforeach()

if(NOT LibYAML_TARGET)
  find_package(yaml CONFIG QUIET)
  if(TARGET yaml)
    set(LibYAML_TARGET yaml)
  endif()
endif()

if(NOT LibYAML_TARGET)
  find_package(PkgConfig QUIET)
  if(PkgConfig_FOUND)
    pkg_check_modules(PC_LibYAML QUIET IMPORTED_TARGET yaml-0.1)
    if(TARGET PkgConfig::PC_LibYAML)
      set(LibYAML_TARGET PkgConfig::PC_LibYAML)
      set(LibYAML_VERSION ${PC_LibYAML_VERSION})
    endif()
  endif()
endif()

if(NOT LibYAML_TARGET)
  find_path(LibYAML_INCLUDE_DIR NAMES yaml.h)
  find_library(LibYAML_LIBRARY NAMES yaml libyaml yaml-0)
  if(LibYAML_INCLUDE_DIR AND LibYAML_LIBRARY)
    set(LibYAML_TARGET ${LibYAML_LIBRARY})
  endif()
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(LibYAML
  REQUIRED_VARS LibYAML_TARGET VERSION_VAR LibYAML_VERSION)

if(LibYAML_FOUND)
  add_library(LibYAML::LibYAML INTERFACE IMPORTED)
  set_target_properties(LibYAML::LibYAML PROPERTIES
    INTERFACE_LINK_LIBRARIES "${LibYAML_TARGET}")
  if(LibYAML_INCLUDE_DIR)
    set_target_properties(LibYAML::LibYAML PROPERTIES
      INTERFACE_INCLUDE_DIRECTORIES "${LibYAML_INCLUDE_DIR}")
  endif()
endif()
mark_as_advanced(LibYAML_INCLUDE_DIR LibYAML_LIBRARY)
