# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: GPL-2.0-or-later
# Verify parent-owned Curupixa targets bypass biomc2 dependency discovery.

cmake_minimum_required(VERSION 3.16)
project(biomc2_parent_consumer LANGUAGES C)

if(NOT BIOMC2_TEST_CURUPIXA_SOURCE)
  message(FATAL_ERROR "Supply BIOMC2_TEST_CURUPIXA_SOURCE for the parent integration test")
endif()
set(BUILD_TESTING OFF CACHE BOOL "Disable dependency test suites" FORCE)
set(CURUPIXA_BUILD_PHYLOGENETICS ON)
set(CURUPIXA_BUILD_GENE_SPECIES OFF)
set(CURUPIXA_BUILD_INFERENCE OFF)
set(CURUPIXA_BUILD_TESTS OFF)
set(CURUPIXA_INSTALL OFF)
set(BIOMC2_INSTALL OFF)
add_subdirectory("${BIOMC2_TEST_CURUPIXA_SOURCE}" curupixa)
add_subdirectory(../../.. biomc2)
add_executable(biomc2_consumer ../consumer.c)
target_compile_definitions(biomc2_consumer PRIVATE BIOMC2_TEST_BUILD_TREE)
target_link_libraries(biomc2_consumer PRIVATE biomc2::biomc2)

enable_testing()
add_test(NAME parent_api
  COMMAND biomc2_consumer
    "${CMAKE_CURRENT_SOURCE_DIR}/../../../example/paup.tre"
    "${CMAKE_CURRENT_BINARY_DIR}")
