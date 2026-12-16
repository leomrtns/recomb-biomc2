#!/bin/sh
# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: GPL-2.0-or-later
# Build and validate the CMake package with the current Curupixa main branch.
set -eu
export TMPDIR="$SRC_DIR/build-tmp"
mkdir -p "$TMPDIR"
biomc2_build_dir=$(mktemp -d "$SRC_DIR/conda-build.XXXXXX")
cmake -S "$SRC_DIR" -B "$biomc2_build_dir" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="$PREFIX" \
  -DCMAKE_INSTALL_LIBDIR=lib \
  -DCMAKE_PREFIX_PATH="$PREFIX" \
  -DBUILD_SHARED_LIBS=OFF
cmake --build "$biomc2_build_dir" --parallel "${CPU_COUNT:-1}"
ctest --test-dir "$biomc2_build_dir" --output-on-failure
cmake --install "$biomc2_build_dir"
