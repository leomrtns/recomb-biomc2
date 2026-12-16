# This file is part of biomc2, Bayesian inference of recombination breakpoints.
# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: GPL-2.0-or-later
# Resolve Curupixa through parent targets, a package installation or FetchContent.

include_guard(GLOBAL)
option(CURUPIXA_USE_SYSTEM "Use an installed Curupixa CMake package" OFF)

function(biomc2_find_curupixa)
  set(required_components core runtime phylogenetics)
  set(existing_components)
  foreach(component IN LISTS required_components)
    if(TARGET curupixa::${component})
      list(APPEND existing_components "${component}")
    endif()
  endforeach()

  if("${existing_components}" STREQUAL "${required_components}")
    return()
  endif()
  if(existing_components)
    message(FATAL_ERROR
      "The parent project provides an incomplete Curupixa build. "
      "biomc2 requires curupixa::core, curupixa::runtime and curupixa::phylogenetics.")
  endif()

  if(CURUPIXA_USE_SYSTEM)
    find_package(curupixa CONFIG REQUIRED COMPONENTS ${required_components})
  else()
    include(FetchContent)
    # Function scope keeps these dependency defaults local to this integration.
    # Explicit options from the caller retain their values.
    if(NOT DEFINED CURUPIXA_BUILD_PHYLOGENETICS)
      set(CURUPIXA_BUILD_PHYLOGENETICS ON)
    endif()
    foreach(feature GENE_SPECIES INFERENCE TESTS)
      if(NOT DEFINED CURUPIXA_BUILD_${feature})
        set(CURUPIXA_BUILD_${feature} OFF)
      endif()
    endforeach()
    if(NOT DEFINED CURUPIXA_INSTALL)
      set(CURUPIXA_INSTALL ON)
    endif()
    FetchContent_Declare(curupixa
      GIT_REPOSITORY https://github.com/leomrtns/curupixa.git
      GIT_TAG main
      GIT_SHALLOW TRUE)
    FetchContent_MakeAvailable(curupixa)
  endif()

  foreach(component IN LISTS required_components)
    if(NOT TARGET curupixa::${component})
      message(FATAL_ERROR
        "The selected Curupixa build does not provide curupixa::${component}. "
        "Enable Curupixa's phylogenetics component.")
    endif()
  endforeach()
endfunction()
