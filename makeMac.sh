#!/bin/bash
#
# Build OpenSees, OpenSeesPy (and OpenSeesSP/OpenSeesMP if MUMPS given) on MacOS.
#
# Usage: makeMac.sh [--arch arm64|x86_64] [--mumps <mumps dir>] [--no-deps]
#                   [--prefix <install dir>] [--jobs <n>] [--no-clean] [--no-parallel]
#
#   --arch     build for a specific architecture using conan profile
#              macos-arm64 or macos-x86_64-gcc (must exist in ~/.conan2/profiles).
#              Default: the native arch, using the conan "default" profile.
#   --mumps    parallel MUMPS build or install folder for OpenSeesSP & OpenSeesMP
#              (needs MPI). Default: the one makeMacDEPS.sh builds, if MPI found.
#   --no-deps  do not run makeMacDEPS.sh (sequential & parallel MUMPS).
#   --no-parallel  do not build OpenSeesSP & OpenSeesMP (nor the parallel MUMPS),
#              even if MPI is installed.
#   --prefix   install folder. Default: $HOME/bin/OpenSeesLatest[_<arch>]
#   --jobs     parallel compile jobs. Default: number of cores.
#   --no-clean keep the existing build folders (faster rebuilds).
#
# With the MUMPS from makeMacDEPS.sh, OpenSees & OpenSeesPy use the sequential
# MUMPS (no MPI needed to run them) and OpenSeesSP & OpenSeesMP, which use the
# parallel MUMPS, are built in a second build folder, <build folder>_mpi.
#
# Requires: conan >= 2, cmake, Xcode command line tools, gfortran (brew install gcc).
#
# NOTE if fails in nataf_gsa on Mac it is because clang still not working with omp,
# SOLN: you need a brew install of libomp, issue:
#           brew install libomp

usage() {
    sed -n '5,23p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
}

die() {
    echo "FAIL: $1"
    exit 1
}

# always run from the OpenSees source folder (where this script lives)
cd "$(dirname "$0")" || die "cannot cd to source folder"

# default compilers
export CC=clang
export CXX=clang++
export FC=gfortran

# some conan recipes (tcl, hdf5) have cmake_minimum_required < 3.5, which CMake 4 rejects
export CMAKE_ARGS=-DCMAKE_POLICY_VERSION_MINIMUM=3.5

CONAN_PROFILE="default"
BUILD_DIR="build"
OUTPUT_DIR=""
ARCH=""
MUMPS_DIR=""
DEPS=1
PARALLEL=1
JOBS="$(sysctl -n hw.ncpu 2>/dev/null || echo 4)"
CLEAN=1

while [[ $# -gt 0 ]]; do
    case "$1" in
        --arch|-a)
            ARCH="$2"
            case "$ARCH" in
                arm64)
                    CONAN_PROFILE="macos-arm64"
                    ;;
                x86_64)
                    # x86_64 build uses Intel homebrew gcc (under Rosetta) in /usr/local
                    CONAN_PROFILE="macos-x86_64-gcc"
                    export FC=/usr/local/bin/gfortran
                    export CC=/usr/local/bin/gcc-15
                    export CXX=/usr/local/bin/g++-15
                    ;;
                *)
                    die "invalid architecture '$ARCH' (use arm64 or x86_64)"
                    ;;
            esac
            BUILD_DIR="build_$ARCH"
            shift 2
            ;;
        --mumps|-m)
            [[ -d "$2" ]] || die "MUMPS folder '$2' does not exist"
            MUMPS_DIR="$(cd "$2" && pwd)"   # must be absolute
            shift 2
            ;;
        --no-deps)
            DEPS=0
            shift
            ;;
        --no-parallel)
            PARALLEL=0
            shift
            ;;
        --prefix|-p)
            OUTPUT_DIR="$2"
            shift 2
            ;;
        --jobs|-j)
            JOBS="$2"
            shift 2
            ;;
        --no-clean)
            CLEAN=0
            shift
            ;;
        -h|--help)
            usage
            ;;
        *)
            echo "Unknown argument: $1"
            usage
            ;;
    esac
done

if [[ -z "$OUTPUT_DIR" ]]; then
    OUTPUT_DIR="$HOME/bin/OpenSeesLatest${ARCH:+_$ARCH}"
fi

# check tools & conan profile
command -v conan >/dev/null || die "conan not found (pip install conan)"
command -v cmake >/dev/null || die "cmake not found (brew install cmake)"
command -v "$FC"  >/dev/null || die "fortran compiler '$FC' not found (brew install gcc)"

if [[ "$CONAN_PROFILE" == "default" ]]; then
    conan profile detect --exist-ok || die "conan profile detect failed"
else
    conan profile path "$CONAN_PROFILE" >/dev/null 2>&1 \
        || die "conan profile '$CONAN_PROFILE' not found in ~/.conan2/profiles"
fi

#
# solver libraries: sequential MUMPS and, if MPI found, parallel MUMPS
#

MUMPS_SEQ_DIR=""
SCALAPACK_LIBRARIES=""
AMGCL_DIR=""
SUPERLU_DIR=""
METIS_DIR=""
SUPERLU_DIST_DIR=""
PETSC_DIR=""
if [[ $DEPS -eq 1 ]]; then
    DEPS_ARGS=(--jobs "$JOBS")
    [[ -n "$ARCH" ]] && DEPS_ARGS+=(--arch "$ARCH")
    [[ $PARALLEL -eq 0 ]] && DEPS_ARGS+=(--no-parallel)
    ./makeMacDEPS.sh "${DEPS_ARGS[@]}" || die "makeMacDEPS.sh failed."
    MUMPS_PAR_DIR=""
    source "build_deps${ARCH:+_$ARCH}/deps.env" || die "no deps.env from makeMacDEPS.sh"
    # an explicit --mumps wins over the parallel MUMPS built by makeMacDEPS.sh
    [[ -z "$MUMPS_DIR" ]] && MUMPS_DIR="$MUMPS_PAR_DIR"
fi

# --no-parallel: no OpenSeesSP/MP (also ignores --mumps and an older parallel MUMPS)
[[ $PARALLEL -eq 0 ]] && MUMPS_DIR=""

# OpenSeesSP/MP share OpenSees' object libraries, so with the sequential MUMPS
# they get their own build folder
MPI_BUILD_DIR=""
[[ -n "$MUMPS_SEQ_DIR" && -n "$MUMPS_DIR" ]] && MPI_BUILD_DIR="${BUILD_DIR}_mpi"

echo "OpenSees build: arch=${ARCH:-native} profile=$CONAN_PROFILE build=$BUILD_DIR ${MPI_BUILD_DIR}"
echo "                install=$OUTPUT_DIR jobs=$JOBS"
echo "                mumps sequential=${MUMPS_SEQ_DIR:-none} parallel=${MUMPS_DIR:-none}"

if [[ $CLEAN -eq 1 ]]; then
    echo "Cleaning up old build directory..."
    rm -rf "${BUILD_DIR}" "${BUILD_DIR}_mpi"
fi

#
# run conan to install dependencies
#

conan install . --output-folder="${BUILD_DIR}" --build=missing -s build_type=Release \
    -pr "${CONAN_PROFILE}" || die "Conan install failed."

#
# run cmake to generate build files, then build & finally install
#

CMAKE_OPTS=(-DCMAKE_BUILD_TYPE=Release)
CMAKE_OPTS+=(-DCMAKE_TOOLCHAIN_FILE="${BUILD_DIR}/build/Release/generators/conan_toolchain.cmake")
[[ -n "$ARCH" ]]      && CMAKE_OPTS+=(-DCMAKE_OSX_ARCHITECTURES="${ARCH}")
[[ -n "$SCALAPACK_LIBRARIES" ]] && CMAKE_OPTS+=(-DSCALAPACK_LIBRARIES="${SCALAPACK_LIBRARIES}")
[[ -n "$AMGCL_DIR" ]] && CMAKE_OPTS+=(-DAMGCL_DIR="${AMGCL_DIR}")   # system AMG
[[ -n "$SUPERLU_DIR" ]] && CMAKE_OPTS+=(-DSUPERLU_DIR="${SUPERLU_DIR}")   # else OTHER/SuperLU_5.1.1
[[ -n "$METIS_DIR" ]] && CMAKE_OPTS+=(-DMETIS_DIR="${METIS_DIR}")   # OpenSeesSP/MP; else OTHER/METIS
[[ -n "$SUPERLU_DIST_DIR" ]] && CMAKE_OPTS+=(-DSUPERLU_DIST_DIR="${SUPERLU_DIST_DIR}")   # OpenSeesSP/MP; else OTHER/SuperLU_DIST_4.3
[[ -n "$PETSC_DIR" ]] && CMAKE_OPTS+=(-DPETSC_DIR="${PETSC_DIR}")   # system Petsc in OpenSeesSP/MP (makeMacDEPS.sh --petsc)
# threads for system AMG: Apple clang has no OpenMP library, use brew's libomp
# (static, so nothing extra at run time) if it is for the architecture built
LIBOMP="$(brew --prefix libomp 2>/dev/null)"
if [[ -n "$AMGCL_DIR" && -f "$LIBOMP/lib/libomp.a" ]] \
    && lipo -archs "$LIBOMP/lib/libomp.a" 2>/dev/null | grep -qw "${ARCH:-$(uname -m)}"; then
    CMAKE_OPTS+=(-DOpenMP_ROOT="$LIBOMP")
fi

MAIN_OPTS=("${CMAKE_OPTS[@]}")
if [[ -n "$MUMPS_SEQ_DIR" ]]; then
    MAIN_OPTS+=(-DMUMPS_SEQ_DIR="${MUMPS_SEQ_DIR}")
elif [[ -n "$MUMPS_DIR" ]]; then
    MAIN_OPTS+=(-DMUMPS_DIR="${MUMPS_DIR}")     # as before: OpenSeesSP/MP in this folder
fi

cmake -S . -B "${BUILD_DIR}" "${MAIN_OPTS[@]}" || die "CMake configure failed."

# OpenSees is EXCLUDE_FROM_ALL in CMakeLists.txt, so it must be named as a target
cmake --build "${BUILD_DIR}" --target OpenSees --parallel "${JOBS}" || die "OpenSees build failed."
cmake --build "${BUILD_DIR}" --target OpenSeesPy --parallel "${JOBS}" || die "OpenSeesPy build failed."

# --no-deps --mumps: OpenSeesSP & OpenSeesMP in this build folder, as before
if [[ -n "$MUMPS_DIR" && -z "$MPI_BUILD_DIR" ]]; then
    cmake --build "${BUILD_DIR}" --target OpenSeesSP OpenSeesMP --parallel "${JOBS}" \
        || die "OpenSeesSP/OpenSeesMP build failed."
fi

cmake --install "${BUILD_DIR}" --prefix "${OUTPUT_DIR}" || die "CMake install failed."

#
# OpenSeesSP & OpenSeesMP with the parallel MUMPS, in their own build folder
#

if [[ -n "$MPI_BUILD_DIR" ]]; then
    cmake -S . -B "${MPI_BUILD_DIR}" "${CMAKE_OPTS[@]}" -DMUMPS_DIR="${MUMPS_DIR}" \
        || die "CMake configure of ${MPI_BUILD_DIR} failed."
    cmake --build "${MPI_BUILD_DIR}" --target OpenSeesSP OpenSeesMP --parallel "${JOBS}" \
        || die "OpenSeesSP/OpenSeesMP build failed."
    cp "${MPI_BUILD_DIR}/OpenSeesSP" "${MPI_BUILD_DIR}/OpenSeesMP" "${OUTPUT_DIR}/bin/" \
        || die "copy of OpenSeesSP/OpenSeesMP failed."
fi

echo "Done. Installed to ${OUTPUT_DIR}/bin"
