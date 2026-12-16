# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: GPL-2.0-or-later
# Verify package discovery, installed headers and transitive Curupixa linkage.

cmake_minimum_required(VERSION 3.16)
project(biomc2_installed_consumer LANGUAGES C)

find_package(biomc2 CONFIG REQUIRED)
add_executable(biomc2_consumer ../consumer.c)
target_link_libraries(biomc2_consumer PRIVATE biomc2::biomc2)

enable_testing()
add_test(NAME installed_api
  COMMAND biomc2_consumer
    "${CMAKE_CURRENT_SOURCE_DIR}/../../../example/paup.tre"
    "${CMAKE_CURRENT_BINARY_DIR}")
