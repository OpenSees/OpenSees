#!/bin/bash
#
# Build OpenSees, OpenSeesPy (and OpenSeesSP/OpenSeesMP if MUMPS given) on Ubuntu.
#
# Usage: makeUbuntu.sh [--mumps <mumps dir>] [--no-deps] [--prefix <install dir>]
#                      [--jobs <n>] [--no-clean] [--no-parallel]
#
#   --mumps    parallel MUMPS build or install folder for OpenSeesSP & OpenSeesMP
#              (needs MPI). Default: the one makeUbuntuDEPS.sh builds, if MPI found.
#   --no-deps  do not run makeUbuntuDEPS.sh (sequential & parallel MUMPS).
#   --no-parallel  do not build OpenSeesSP & OpenSeesMP (nor the parallel MUMPS),
#              even if MPI is installed.
#   --prefix   install folder. Default: $HOME/bin/OpenSees
#   --jobs     parallel compile jobs. Default: number of cores.
#   --no-clean keep the existing build folders (faster rebuilds).
#
# With the MUMPS from makeUbuntuDEPS.sh, OpenSees & OpenSeesPy use the sequential
# MUMPS (no MPI needed to run them) and OpenSeesSP & OpenSeesMP, which use the
# parallel MUMPS, are built in a second build folder, build_mpi.
#
# Requires: conan >= 2 (pip install conan) and the apt packages:
#   cmake git gcc g++ gfortran python3-pip liblapack-dev
#   (for OpenSeesSP/MP also: libopenmpi-dev)
# see OpenSeesAWS-Ubuntu22.04.sh for a full machine setup.

usage() {
    sed -n '5,20p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
}

die() {
    echo "FAIL: $1"
    exit 1
}

# always run from the OpenSees source folder (where this script lives)
cd "$(dirname "$0")" || die "cannot cd to source folder"

export CC=gcc
export CXX=g++
export FC=gfortran

# some conan recipes (tcl, hdf5) have cmake_minimum_required < 3.5, which CMake 4 rejects
export CMAKE_ARGS=-DCMAKE_POLICY_VERSION_MINIMUM=3.5

BUILD_DIR="build"
OUTPUT_DIR="$HOME/bin/OpenSees"
MUMPS_DIR=""
DEPS=1
PARALLEL=1
JOBS="$(nproc 2>/dev/null || echo 4)"
CLEAN=1

while [[ $# -gt 0 ]]; do
    case "$1" in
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

# check tools & conan profile
command -v conan >/dev/null || die "conan not found (pip install conan; may need \$HOME/.local/bin in PATH)"

# cmake >= 3.26 (MUMPS superbuild; OpenSeesPy stable ABI). If the one on PATH is missing
# or older (Ubuntu 22.04: 3.22), download Kitware's into build_deps/cmake once and put it
# first on PATH, so makeUbuntuDEPS.sh, conan and OpenSees all use it
CMAKE_MIN=3.26
CMAKE_GET=3.31.8
cmake_ok() {
    local v; v=$(cmake --version 2>/dev/null | head -1 | awk '{print $3}')
    [[ -n "$v" && "$(printf '%s\n' "$CMAKE_MIN" "$v" | sort -V | head -1)" == "$CMAKE_MIN" ]]
}
LOCAL_CMAKE="$(pwd)/build_deps/cmake"
[[ -x "$LOCAL_CMAKE/bin/cmake" ]] && ! cmake_ok && export PATH="$LOCAL_CMAKE/bin:$PATH"
if ! cmake_ok; then
    echo "cmake $(cmake --version 2>/dev/null | head -1 | awk '{print $3}') missing or older than $CMAKE_MIN: downloading cmake $CMAKE_GET into $LOCAL_CMAKE"
    url="https://github.com/Kitware/CMake/releases/download/v$CMAKE_GET/cmake-$CMAKE_GET-linux-$(uname -m).tar.gz"
    mkdir -p "$LOCAL_CMAKE"
    if command -v curl >/dev/null; then
        curl -fsSL "$url" | tar -xz -C "$LOCAL_CMAKE" --strip-components=1
    else
        wget -qO- "$url" | tar -xz -C "$LOCAL_CMAKE" --strip-components=1
    fi
    export PATH="$LOCAL_CMAKE/bin:$PATH"
    cmake_ok || die "could not get cmake >= $CMAKE_MIN from $url (pip install cmake)"
fi
hash -r
echo "cmake: $(command -v cmake) ($(cmake --version | head -1))"
command -v "$FC"  >/dev/null || die "fortran compiler '$FC' not found (sudo apt install gfortran)"

conan profile detect --exist-ok || die "conan profile detect failed"

#
# solver libraries: sequential MUMPS and, if MPI found, parallel MUMPS
#

MUMPS_SEQ_DIR=""
SCALAPACK_LIBRARIES=""
AMGCL_DIR=""
SUPERLU_DIR=""
METIS_DIR=""
SUPERLU_DIST_DIR=""
if [[ $DEPS -eq 1 ]]; then
    DEPS_ARGS=(--jobs "$JOBS")
    [[ $PARALLEL -eq 0 ]] && DEPS_ARGS+=(--no-parallel)
    ./makeUbuntuDEPS.sh "${DEPS_ARGS[@]}" || die "makeUbuntuDEPS.sh failed."
    MUMPS_PAR_DIR=""
    source build_deps/deps.env || die "no build_deps/deps.env from makeUbuntuDEPS.sh"
    # an explicit --mumps wins over the parallel MUMPS built by makeUbuntuDEPS.sh
    [[ -z "$MUMPS_DIR" ]] && MUMPS_DIR="$MUMPS_PAR_DIR"
fi

# --no-parallel: no OpenSeesSP/MP (also ignores --mumps and an older parallel MUMPS)
[[ $PARALLEL -eq 0 ]] && MUMPS_DIR=""

# OpenSeesSP/MP share OpenSees' object libraries, so with the sequential MUMPS
# they get their own build folder
MPI_BUILD_DIR=""
[[ -n "$MUMPS_SEQ_DIR" && -n "$MUMPS_DIR" ]] && MPI_BUILD_DIR="${BUILD_DIR}_mpi"

echo "OpenSees build: build=$BUILD_DIR ${MPI_BUILD_DIR} install=$OUTPUT_DIR jobs=$JOBS"
echo "                mumps sequential=${MUMPS_SEQ_DIR:-none} parallel=${MUMPS_DIR:-none}"

if [[ $CLEAN -eq 1 ]]; then
    echo "Cleaning up old build directory..."
    rm -rf "${BUILD_DIR}" "${BUILD_DIR}_mpi"
fi

#
# run conan to install dependencies
#

conan install . --output-folder="${BUILD_DIR}" --build=missing -s build_type=Release \
    || die "Conan install failed."

#
# run cmake to generate build files, then build & finally install
#

CMAKE_OPTS=(-DCMAKE_BUILD_TYPE=Release)
CMAKE_OPTS+=(-DCMAKE_TOOLCHAIN_FILE="$(pwd)/${BUILD_DIR}/build/Release/generators/conan_toolchain.cmake")
[[ -n "$SCALAPACK_LIBRARIES" ]] && CMAKE_OPTS+=(-DSCALAPACK_LIBRARIES="${SCALAPACK_LIBRARIES}")
[[ -n "$AMGCL_DIR" ]] && CMAKE_OPTS+=(-DAMGCL_DIR="${AMGCL_DIR}")   # system AMG
[[ -n "$SUPERLU_DIR" ]] && CMAKE_OPTS+=(-DSUPERLU_DIR="${SUPERLU_DIR}")   # else OTHER/SuperLU_5.1.1
[[ -n "$METIS_DIR" ]] && CMAKE_OPTS+=(-DMETIS_DIR="${METIS_DIR}")   # OpenSeesSP/MP; else OTHER/METIS
[[ -n "$SUPERLU_DIST_DIR" ]] && CMAKE_OPTS+=(-DSUPERLU_DIST_DIR="${SUPERLU_DIST_DIR}")   # OpenSeesSP/MP; else OTHER/SuperLU_DIST_4.3

# MKL (oneAPI setvars.sh sets MKLROOT): link it statically and sequential, as on Windows.
# MKL's default on Linux is shared + intel_thread, and then at run time MKL dlopens its
# CPU-specific kernels (libmkl_avx2.so, libmkl_def.so, ...), which fails with
# "MKL FATAL ERROR: cannot load libmkl_avx2.so" unless the MKL lib folder is on
# LD_LIBRARY_PATH; static MKL has the kernels built in and needs no libiomp5
if [[ -n "$MKLROOT" && -d "$MKLROOT" ]]; then
    CMAKE_OPTS+=(-DMKL_LINK=static -DMKL_INTERFACE_FULL=intel_lp64 -DMKL_THREADING=sequential)
    # find_package(LAPACK) also picks MKL when MKLROOT is set, shared + threaded by default
    CMAKE_OPTS+=(-DBLA_STATIC=ON -DBLA_VENDOR=Intel10_64lp_seq)
    # BLACS for the parallel build must match the MPI (MKL's default is Intel MPI)
    mpicc --showme:version >/dev/null 2>&1 && CMAKE_OPTS+=(-DMKL_MPI=openmpi)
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
