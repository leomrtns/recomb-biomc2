# Build and dependencies

Use CMake 3.16 or newer, a C17 compiler, Git and the system mathematics library on Linux or macOS. Python 3.10 or newer runs the regression tests. Base R enables the PDF plotting checks and the installed `biomc2.plot` command. Tests exercise the installed command interfaces, numerical likelihood checks and synthetic trees spanning multiple 64-bit words.

LibYAML supplies YAML parsing. CMake reuses a parent-provided YAML target or discovers an installed development package through its CMake package, `pkg-config` or standard library/header paths. When those are unavailable, it retrieves the current `yaml/libyaml` `master` branch with FetchContent. `FETCHCONTENT_SOURCE_DIR_LIBYAML` can supply the source for that fallback. Installed static API consumers discover LibYAML for their link requirements, while shared installations use the linked runtime library.

## Automatic dependency retrieval

From the biomc2 checkout, configure a separate build directory and run the existing regression suite.

```sh
cmake -S . -B build/cmake -DCMAKE_BUILD_TYPE=Release
cmake --build build/cmake --parallel 4
(cd build/cmake && ctest --output-on-failure)
cmake --install build/cmake --prefix "$PWD/build/install"
export PATH="$PWD/build/install/bin:$PATH"
```

The default uses CMake `FetchContent` to obtain Curupixa's current `main` branch. A fresh build retrieves the upstream branch tip. CMake can update the dependency on reconfiguration according to its normal FetchContent update policy. The checkout used for a particular build can be inspected in `build/cmake/_deps/curupixa-src` with `git rev-parse HEAD`. Record that commit with scientific results when reproducibility matters. Configuring a new empty build directory retrieves upstream independently of an existing dependency cache.

## Shared local checkout

Set CMake's standard FetchContent source override to an existing Curupixa checkout.

```sh
cmake -S . -B build/local \
  -DFETCHCONTENT_SOURCE_DIR_CURUPIXA=/absolute/path/to/curupixa \
  -DCMAKE_BUILD_TYPE=Release
cmake --build build/local --parallel 4
(cd build/local && ctest --output-on-failure)
```

CMake compiles this source in biomc2's build directory. Multiple projects can point to the same checkout while keeping their generated files and build options in separate build directories. The caller chooses when to update the checkout. An absolute path makes the source location independent of CMake's working directory.

## Installed library

Build and install the current Curupixa checkout using its own CMake project, then enable package discovery in biomc2.

```sh
cmake -S /path/to/curupixa -B /tmp/curupixa-build \
  -DCMAKE_BUILD_TYPE=Release \
  -DCURUPIXA_BUILD_TESTS=OFF \
  -DCMAKE_INSTALL_PREFIX=/path/to/curupixa-prefix
cmake --build /tmp/curupixa-build --parallel 4
cmake --install /tmp/curupixa-build

cmake -S . -B build/system \
  -DCURUPIXA_USE_SYSTEM=ON \
  -DCMAKE_PREFIX_PATH=/path/to/curupixa-prefix
cmake --build build/system --parallel 4
(cd build/system && ctest --output-on-failure)
```

The resolver calls `find_package(curupixa CONFIG REQUIRED COMPONENTS core runtime phylogenetics)`. Standard CMake mechanisms such as `CMAKE_PREFIX_PATH` and `curupixa_DIR` select the installation. Package discovery accepts the selected installation without a version constraint. Keeping that installation current is the package manager's or developer's responsibility.

## Parent CMake projects

A parent that already defines `curupixa::core`, `curupixa::runtime` and `curupixa::phylogenetics` can add biomc2 as a subdirectory. biomc2 uses those targets directly. An incomplete target set produces a diagnostic identifying the required component, allowing the parent to configure Curupixa consistently across its children.

```cmake
add_subdirectory(external/curupixa)
add_subdirectory(external/recomb-biomc2)
```

The numerical foundation, runtime and phylogenetics components are required. Gene/species reconciliation and Curupixa inference components are additional upstream features and are disabled by default for a fetched biomc2 dependency. A parent can provide its own component configuration. The dependency's build and installation controls stay scoped to its CMake project.

## Static and shared dependencies

`BUILD_SHARED_LIBS` controls the normal static/shared selection for the biomc2 library and Curupixa. The default is static. Use the same choice when building an installed Curupixa package.

```sh
cmake -S . -B build/shared -DBUILD_SHARED_LIBS=ON
cmake --build build/shared --parallel 4
(cd build/shared && ctest --output-on-failure)
```

Automatic and local dependency builds include Curupixa's installation rules by default. biomc2 installs relative library search paths so its commands can find the bundled shared libraries after moving the installation prefix. System mode uses the selected external Curupixa installation and its library locations. CMake's build tree records the dependency locations needed by the regression suite.

The static-library default still uses the platform's normal runtime linkage. A toolchain supporting fully static executables can request `-DCMAKE_EXE_LINKER_FLAGS=-static`. Set `-DCMAKE_C_FLAGS_RELEASE=-O3` to select the historical optimised compiler setting explicitly.

## Using the installed C API

The installation exports `biomc2::biomc2` and its Curupixa dependencies through a CMake package. Find it with the installation prefix or `biomc2_DIR`, then link a caller target to the exported target.

```cmake
find_package(biomc2 CONFIG REQUIRED)
add_executable(my_analysis main.c)
target_link_libraries(my_analysis PRIVATE biomc2::biomc2)
```

Include `biomc2/context.h` from the installation. The runtime guide describes ownership, logger callbacks, recoverable execution and concurrent independent calculations. [Runtime API](api.md)

## Development validation

The CTest regression invokes the same Python test implementation used by the historical `make check` workflow. It checks the sampler's three metrics, binary distance mode, summary weights, parser failures and topology sizes across word boundaries. The compiled likelihood checker compares cached and full scores with an independent reference. With R on `PATH`, the suite verifies PDF output.

The test suite writes transient working files under its build directory. Run application analyses in separate output directories because the programs use fixed relative names such as `post.tree`, `post.dist` and `breakpoint-profile.tsv`.

For GCC or Clang, a separate debug build can instrument memory access and undefined behaviour.

```sh
cmake -S . -B build/debug \
  -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_C_FLAGS="-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer" \
  -DCMAKE_EXE_LINKER_FLAGS="-fsanitize=address,undefined"
cmake --build build/debug --parallel 4
(cd build/debug && ctest --output-on-failure)
```

The likelihood rescales partials while retaining their log scales. Compiler options that discard IEEE floating-point semantics, including `-ffast-math`, require separate numerical validation. [Likelihood methods](methods.md)
