#!/bin/bash
#
# Build the solver libraries OpenSees uses on Ubuntu (Linux): MUMPS, sequential
# and, if MPI is available, parallel, each in its own folder.
#
# Usage: makeUbuntuDEPS.sh [--deps-dir <dir>] [--ref <tag>] [--jobs <n>]
#                          [--no-parallel] [--force]
#
#   --deps-dir    where sources, builds and installs go. Default: build_deps
#   --ref         mumps-superbuild git tag or commit. Default: v5.9.2.1
#   --jobs        parallel compile jobs. Default: number of cores.
#   --no-parallel only build the sequential MUMPS, even if MPI is found.
#   --force       rebuild MUMPS even if it is already installed.
#
# Result:
#   <deps-dir>/mumps-seq/install   sequential MUMPS (no MPI) for OpenSees, OpenSeesPy
#                                  -> cmake -DMUMPS_SEQ_DIR=
#   <deps-dir>/mumps-par/install   parallel MUMPS (MPI) for OpenSeesSP, OpenSeesMP
#                                  -> cmake -DMUMPS_DIR=     (only if MPI found)
#   <deps-dir>/deps.env            shell file setting MUMPS_SEQ_DIR, MUMPS_PAR_DIR and
#                                  SCALAPACK_LIBRARIES, for makeUbuntu.sh to source
#
# MUMPS comes from https://github.com/scivision/mumps-superbuild, which downloads
# the MUMPS source (CeCILL-C licence) and, for the sequential build, METIS 5.
# BLAS/LAPACK: Intel MKL if its environment is set (MKLROOT, e.g. from oneAPI
# setvars.sh), as OpenSees then uses MKL too; otherwise the system BLAS/LAPACK.
# All libraries are static and built with -fPIC, as OpenSeesPy is a shared library.
#
# Requires: cmake, git, gcc, g++, gfortran, liblapack-dev (or libopenblas-dev);
#   for the parallel build: libopenmpi-dev (ScaLAPACK is built if not found,
#   or install libscalapack-openmpi-dev).

usage() {
    sed -n '6,13p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
}

die() {
    echo "FAIL: $1"
    exit 1
}

# always run from the OpenSees source folder (where this script lives)
cd "$(dirname "$0")" || die "cannot cd to source folder"
SRC_DIR="$(pwd)"

# default compilers, unless set by the caller (makeUbuntu.sh exports them)
export CC="${CC:-gcc}"
export CXX="${CXX:-g++}"
export FC="${FC:-gfortran}"

DEPS_DIR=""
SUPERBUILD_REF="v5.9.2.1"
SUPERBUILD_URL="https://github.com/scivision/mumps-superbuild.git"
JOBS="$(nproc 2>/dev/null || echo 4)"
BUILD_PARALLEL=1
FORCE=0

while [[ $# -gt 0 ]]; do
    case "$1" in
        --deps-dir|-d)
            DEPS_DIR="$2"
            shift 2
            ;;
        --ref|-r)
            SUPERBUILD_REF="$2"
            shift 2
            ;;
        --jobs|-j)
            JOBS="$2"
            shift 2
            ;;
        --no-parallel)
            BUILD_PARALLEL=0
            shift
            ;;
        --force)
            FORCE=1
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

[[ -z "$DEPS_DIR" ]] && DEPS_DIR="$SRC_DIR/build_deps"
mkdir -p "$DEPS_DIR" || die "cannot create $DEPS_DIR"
DEPS_DIR="$(cd "$DEPS_DIR" && pwd)"   # must be absolute

# the MUMPS superbuild needs CMake >= 3.26 (Ubuntu 22.04's apt cmake is 3.22): if the
# cmake on PATH is missing or older, use Kitware's prebuilt cmake, downloaded once into
# $DEPS_DIR/cmake (OpenSees itself only needs 3.16, so makeUbuntu.sh keeps the system one)
CMAKE_MIN=3.26
CMAKE_GET=3.31.8
CMAKE=cmake
ver_ok() { [[ "$(printf '%s\n' "$CMAKE_MIN" "$1" | sort -V | head -1)" == "$CMAKE_MIN" ]]; }
have_ver=$(cmake --version 2>/dev/null | head -1 | awk '{print $3}')
if [[ -z "$have_ver" ]] || ! ver_ok "$have_ver"; then
    CMAKE="$DEPS_DIR/cmake/bin/cmake"
    if [[ ! -x "$CMAKE" ]]; then
        echo "cmake ${have_ver:-not found} is older than $CMAKE_MIN: downloading cmake $CMAKE_GET into $DEPS_DIR/cmake"
        url="https://github.com/Kitware/CMake/releases/download/v$CMAKE_GET/cmake-$CMAKE_GET-linux-$(uname -m).tar.gz"
        mkdir -p "$DEPS_DIR/cmake"
        if command -v curl >/dev/null; then
            curl -fsSL "$url" | tar -xz -C "$DEPS_DIR/cmake" --strip-components=1
        else
            wget -qO- "$url" | tar -xz -C "$DEPS_DIR/cmake" --strip-components=1
        fi
        [[ -x "$CMAKE" ]] || die "could not download cmake from $url (or: pip install cmake)"
    fi
    echo "using $CMAKE ($("$CMAKE" --version | head -1))"
fi
command -v git   >/dev/null || die "git not found (sudo apt install git)"
command -v "$CC" >/dev/null || die "C compiler '$CC' not found (sudo apt install gcc)"
command -v "$FC" >/dev/null || die "fortran compiler '$FC' not found (sudo apt install gfortran)"

# BLAS/LAPACK: MKL if its environment is set up, else whatever the system has
LAPACK_OPTS=()
LAPACK_TEXT="system"
if [[ -n "$MKLROOT" && -d "$MKLROOT" ]]; then
    LAPACK_OPTS=(-DLAPACK_VENDOR=MKL -DMUMPS_find_static=on)
    LAPACK_TEXT="MKL"
fi

# MPI for the parallel build: needs C and Fortran wrappers
MPI_OK=0
if [[ $BUILD_PARALLEL -eq 1 ]]; then
    MPICC="$(command -v mpicc)"
    MPIFC="$(command -v mpifort || command -v mpif90)"
    if [[ -x "$MPICC" && -x "$MPIFC" ]]; then
        MPI_OK=1
    else
        echo "MPI (mpicc and mpifort) not found: building sequential MUMPS only (sudo apt install libopenmpi-dev)"
    fi
fi

SB_SRC="$DEPS_DIR/src/mumps-superbuild"

echo "OpenSees deps: deps=$DEPS_DIR mumps-superbuild=$SUPERBUILD_REF lapack=$LAPACK_TEXT"
echo "               jobs=$JOBS parallel=$([[ $MPI_OK -eq 1 ]] && echo yes || echo no)"

#
# get mumps-superbuild
#

if [[ ! -d "$SB_SRC/.git" ]]; then
    git clone --quiet "$SUPERBUILD_URL" "$SB_SRC" || die "git clone of mumps-superbuild failed"
fi
(
    cd "$SB_SRC" || exit 1
    if [[ "$(git rev-parse HEAD)" != "$(git rev-parse --verify --quiet "$SUPERBUILD_REF^{commit}")" ]]; then
        git fetch --quiet --tags origin || exit 1
        git checkout --quiet "$SUPERBUILD_REF" || exit 1
    fi
) || die "cannot check out mumps-superbuild $SUPERBUILD_REF"

# libdir of an install: lib, or lib64 on some distributions
libdir_of() {
    if [[ -d "$1/lib64" && ! -d "$1/lib" ]]; then echo "$1/lib64"; else echo "$1/lib"; fi
}

#
# build_mumps <name> <extra cmake args ...>
#   configures, builds and installs MUMPS into $DEPS_DIR/<name>/install
#

build_mumps() {
    local name="$1"
    shift
    local build="$DEPS_DIR/$name/build"
    local install="$DEPS_DIR/$name/install"

    # what an install was built with; a change rebuilds it
    local stamp="superbuild=$SUPERBUILD_REF lapack=$LAPACK_TEXT CC=$CC FC=$FC $*"
    if [[ $FORCE -eq 0 && -f "$install/include/dmumps_c.h" && -f "$(libdir_of "$install")/libdmumps.a" \
          && "$(cat "$install/opensees_deps.txt" 2>/dev/null)" == "$stamp" ]]; then
        echo "$name: already installed in $install (use --force to rebuild)"
        return 0
    fi
    rm -rf "$build" "$install"

    local opts=(
        -DCMAKE_BUILD_TYPE=Release
        -DCMAKE_INSTALL_PREFIX="$install"
        -DBUILD_SHARED_LIBS=off
        # static libraries linked into the shared OpenSeesPy module
        -DCMAKE_POSITION_INDEPENDENT_CODE=ON
        # build METIS, ScaLAPACK, ... here rather than use system (shared) copies,
        # so the install is self-contained
        -DFETCHCONTENT_TRY_FIND_PACKAGE_MODE=NEVER
        -DMUMPS_BUILD_SINGLE=off
        -DMUMPS_BUILD_DOUBLE=on
        -DMUMPS_BUILD_TESTING=off
        -DMUMPS_openmp=off
        -DMUMPS_pord=on
        "${LAPACK_OPTS[@]}"
        # the LAPACK version probe is not needed (and fails with MKL on Windows)
        -DLAPACK_DETERMINE_LIBRARY_VERSION=off
        -DCMAKE_C_COMPILER="$CC"
        -DCMAKE_Fortran_COMPILER="$FC"
        # mumps-superbuild sets this licence label for CMake >= 4.3 only but uses it
        # from CMake 4.1, which then fails to configure; harmless otherwise
        "-D_mumps_cecill=SPDX_LICENSE;CECILL-C"
    )

    echo "$name: configuring"
    "$CMAKE" -S "$SB_SRC" -B "$build" "${opts[@]}" "$@" > "$DEPS_DIR/$name.log" 2>&1 \
        || die "$name: configure failed, see $DEPS_DIR/$name.log"
    echo "$name: building"
    "$CMAKE" --build "$build" --parallel "$JOBS" >> "$DEPS_DIR/$name.log" 2>&1 \
        || die "$name: build failed, see $DEPS_DIR/$name.log"
    "$CMAKE" --install "$build" >> "$DEPS_DIR/$name.log" 2>&1 \
        || die "$name: install failed, see $DEPS_DIR/$name.log"
    echo "$stamp" > "$install/opensees_deps.txt"
    echo "$name: installed in $install"
}

#
# sequential MUMPS: no MPI (libseq stubs), METIS 5 + PORD orderings
#

build_mumps mumps-seq -DMUMPS_parallel=off -DMUMPS_metis=on
MUMPS_SEQ_DIR="$DEPS_DIR/mumps-seq/install"
[[ -f "$MUMPS_SEQ_DIR/include/mumps_seq/mpi.h" ]] \
    || die "mumps-seq: $MUMPS_SEQ_DIR is not a sequential install (no include/mumps_seq/mpi.h)"

#
# parallel MUMPS: MPI + ScaLAPACK (MKL's, or built by the superbuild).
# METIS off: OpenSeesSP/MP link OpenSees' METIS 4, whose functions have the
# same names as METIS 5; PORD (and the ScaLAPACK/MPI parts) only.
#

MUMPS_PAR_DIR=""
SCALAPACK_LIBRARIES=""
if [[ $MPI_OK -eq 1 ]]; then
    build_mumps mumps-par -DMUMPS_parallel=on -DMUMPS_scalapack=on \
        -DMUMPS_metis=off -DMUMPS_parmetis=off \
        -DMPI_C_COMPILER="$MPICC" -DMPI_Fortran_COMPILER="$MPIFC"
    MUMPS_PAR_DIR="$DEPS_DIR/mumps-par/install"

    # ScaLAPACK: with MKL, OpenSees' CMake uses MKL's; else the one the
    # superbuild built and installed, or found (from its CMake cache)
    if [[ "$LAPACK_TEXT" != "MKL" ]]; then
        PAR_LIB="$(libdir_of "$MUMPS_PAR_DIR")"
        if [[ -f "$PAR_LIB/libscalapack.a" ]]; then
            SCALAPACK_LIBRARIES="$PAR_LIB/libscalapack.a"
        else
            SCALAPACK_LIBRARIES="$(sed -n 's/^SCALAPACK_LIBRARY:FILEPATH=//p' \
                                   "$DEPS_DIR/mumps-par/build/CMakeCache.txt" 2>/dev/null | head -1)"
            [[ -n "$SCALAPACK_LIBRARIES" ]] \
                || echo "WARNING mumps-par: ScaLAPACK library not found, pass SCALAPACK_LIBRARIES to cmake yourself"
        fi
    fi
fi

#
# record the results for makeUbuntu.sh
#

cat > "$DEPS_DIR/deps.env" <<EOF
# written by makeUbuntuDEPS.sh, sourced by makeUbuntu.sh
MUMPS_SEQ_DIR="$MUMPS_SEQ_DIR"
MUMPS_PAR_DIR="$MUMPS_PAR_DIR"
SCALAPACK_LIBRARIES="$SCALAPACK_LIBRARIES"
EOF

echo "Done. MUMPS_SEQ_DIR=$MUMPS_SEQ_DIR"
[[ -n "$MUMPS_PAR_DIR" ]] && echo "      MUMPS_PAR_DIR=$MUMPS_PAR_DIR"
echo "      (also in $DEPS_DIR/deps.env)"
exit 0
