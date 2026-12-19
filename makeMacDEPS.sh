#!/bin/bash
#
# Build the solver libraries OpenSees uses on MacOS: MUMPS, sequential and,
# if MPI is available, parallel, each in its own folder.
#
# Usage: makeMacDEPS.sh [--arch arm64|x86_64] [--deps-dir <dir>] [--ref <tag>]
#                       [--jobs <n>] [--no-parallel] [--force]
#
#   --arch        build for a specific architecture (as makeMac.sh). Default: native.
#   --deps-dir    where sources, builds and installs go.
#                 Default: build_deps[_<arch>] in this folder.
#   --ref         mumps-superbuild git tag or commit. Default: v5.9.2.1
#   --jobs        parallel compile jobs. Default: number of cores.
#   --no-parallel only build the sequential MUMPS, even if MPI is found.
#   --force       rebuild MUMPS even if it is already installed.
#   --macos <ver> oldest macOS the libraries must run on. Default: 13.0, as
#                 OpenSees (CMakeLists.txt) and its conan profiles.
#
# Result:
#   <deps-dir>/mumps-seq/install   sequential MUMPS (no MPI) for OpenSees, OpenSeesPy
#                                  -> cmake -DMUMPS_SEQ_DIR=
#   <deps-dir>/mumps-par/install   parallel MUMPS (MPI) for OpenSeesSP, OpenSeesMP
#                                  -> cmake -DMUMPS_DIR=     (only if MPI found)
#   <deps-dir>/src/amgcl           AMGCL headers (release 1.5.1) for system AMG
#                                  -> cmake -DAMGCL_DIR=
#   <deps-dir>/deps.env            shell file setting MUMPS_SEQ_DIR, MUMPS_PAR_DIR and AMGCL_DIR,
#                                  for makeMac.sh to source
#
# MUMPS comes from https://github.com/scivision/mumps-superbuild, which downloads
# the MUMPS source (CeCILL-C licence) and, for the sequential build, METIS 5.
# BLAS/LAPACK is Apple Accelerate, as for OpenSees.
#
# Requires: cmake, git, gfortran (brew install gcc); for the parallel build an MPI
# with Fortran support (brew install open-mpi).

usage() {
    sed -n '6,17p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
}

die() {
    echo "FAIL: $1"
    exit 1
}

# always run from the OpenSees source folder (where this script lives)
cd "$(dirname "$0")" || die "cannot cd to source folder"
SRC_DIR="$(pwd)"

# default compilers, unless set by the caller (makeMac.sh exports them)
export CC="${CC:-clang}"
export CXX="${CXX:-clang++}"
export FC="${FC:-gfortran}"

ARCH=""
DEPS_DIR=""
SUPERBUILD_REF="v5.9.2.1"
SUPERBUILD_URL="https://github.com/scivision/mumps-superbuild.git"
JOBS="$(sysctl -n hw.ncpu 2>/dev/null || echo 4)"
BUILD_PARALLEL=1
FORCE=0
MACOS_TARGET="${MACOSX_DEPLOYMENT_TARGET:-13.0}"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --arch|-a)
            ARCH="$2"
            case "$ARCH" in
                arm64)
                    ;;
                x86_64)
                    # as makeMac.sh: Intel homebrew gcc (under Rosetta) in /usr/local
                    export FC=/usr/local/bin/gfortran
                    export CC=/usr/local/bin/gcc-15
                    export CXX=/usr/local/bin/g++-15
                    ;;
                *)
                    die "invalid architecture '$ARCH' (use arm64 or x86_64)"
                    ;;
            esac
            shift 2
            ;;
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
        --macos)
            MACOS_TARGET="$2"
            shift 2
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

[[ -z "$DEPS_DIR" ]] && DEPS_DIR="$SRC_DIR/build_deps${ARCH:+_$ARCH}"
mkdir -p "$DEPS_DIR" || die "cannot create $DEPS_DIR"
DEPS_DIR="$(cd "$DEPS_DIR" && pwd)"   # must be absolute

command -v cmake >/dev/null || die "cmake not found (brew install cmake)"
command -v git   >/dev/null || die "git not found"
command -v "$FC" >/dev/null || die "fortran compiler '$FC' not found (brew install gcc)"

# MPI for the parallel build: needs C and Fortran wrappers of the right architecture
MPI_OK=0
if [[ $BUILD_PARALLEL -eq 1 ]]; then
    if [[ "$ARCH" == "x86_64" ]]; then
        MPICC=/usr/local/bin/mpicc
        MPIFC=/usr/local/bin/mpifort
    else
        MPICC="$(command -v mpicc)"
        MPIFC="$(command -v mpifort || command -v mpif90)"
    fi
    if [[ -x "$MPICC" && -x "$MPIFC" ]]; then
        MPI_OK=1
    else
        echo "MPI (mpicc and mpifort) not found${ARCH:+ for $ARCH}: building sequential MUMPS only"
    fi
fi

SB_SRC="$DEPS_DIR/src/mumps-superbuild"

echo "OpenSees deps: arch=${ARCH:-native} deps=$DEPS_DIR mumps-superbuild=$SUPERBUILD_REF"
echo "               macos>=$MACOS_TARGET jobs=$JOBS parallel=$([[ $MPI_OK -eq 1 ]] && echo yes || echo no)"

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

#
# AMGCL (header only, MIT licence) for system AMG: the release tag, cloned once
#

AMGCL_REF="1.5.1"
AMGCL_DIR="$DEPS_DIR/src/amgcl"
if [[ "$(cat "$AMGCL_DIR/.opensees_ref" 2>/dev/null)" != "$AMGCL_REF" ]]; then
    rm -rf "${AMGCL_DIR:?}"
    if git -c advice.detachedHead=false clone --quiet --depth 1 --branch "$AMGCL_REF" https://github.com/ddemidov/amgcl.git "$AMGCL_DIR" \
        && [[ -f "$AMGCL_DIR/amgcl/amg.hpp" ]]; then
        echo "$AMGCL_REF" > "$AMGCL_DIR/.opensees_ref"
    else
        echo "WARNING could not get AMGCL $AMGCL_REF: system AMG will not be built"
        AMGCL_DIR=""
    fi
fi

#
# build_mumps <name> <extra cmake args ...>
#   configures, builds and installs MUMPS into $DEPS_DIR/<name>/install
#

build_mumps() {
    local name="$1"
    shift
    local build="$DEPS_DIR/$name/build"
    local install="$DEPS_DIR/$name/install"

    # what an install was built with; a change (e.g. --macos) rebuilds it
    local stamp="superbuild=$SUPERBUILD_REF arch=${ARCH:-native} macos=$MACOS_TARGET FC=$FC $*"
    if [[ $FORCE -eq 0 && -f "$install/include/dmumps_c.h" && -f "$install/lib/libdmumps.a" \
          && "$(cat "$install/opensees_deps.txt" 2>/dev/null)" == "$stamp" ]]; then
        echo "$name: already installed in $install (use --force to rebuild)"
        return 0
    fi
    rm -rf "$build" "$install"

    local opts=(
        -DCMAKE_BUILD_TYPE=Release
        -DCMAKE_INSTALL_PREFIX="$install"
        -DBUILD_SHARED_LIBS=off
        -DMUMPS_BUILD_SINGLE=off
        -DMUMPS_BUILD_DOUBLE=on
        -DMUMPS_BUILD_TESTING=off
        -DMUMPS_openmp=off
        -DMUMPS_pord=on
        -DLAPACK_VENDOR=Accelerate
        -DCMAKE_Fortran_COMPILER="$FC"
        -DCMAKE_OSX_DEPLOYMENT_TARGET="$MACOS_TARGET"
        # mumps-superbuild sets this licence label for CMake >= 4.3 only but uses it
        # from CMake 4.1, which then fails to configure; harmless otherwise
        "-D_mumps_cecill=SPDX_LICENSE;CECILL-C"
    )
    [[ -n "$ARCH" ]] && opts+=(-DCMAKE_OSX_ARCHITECTURES="$ARCH")

    echo "$name: configuring"
    cmake -S "$SB_SRC" -B "$build" "${opts[@]}" "$@" > "$DEPS_DIR/$name.log" 2>&1 \
        || die "$name: configure failed, see $DEPS_DIR/$name.log"
    echo "$name: building"
    cmake --build "$build" --parallel "$JOBS" >> "$DEPS_DIR/$name.log" 2>&1 \
        || die "$name: build failed, see $DEPS_DIR/$name.log"
    cmake --install "$build" >> "$DEPS_DIR/$name.log" 2>&1 \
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
# parallel MUMPS: MPI + ScaLAPACK (found, or built by the superbuild).
# METIS off: OpenSeesSP/MP link OpenSees' METIS 4, whose functions have the
# same names as METIS 5; PORD (and the ScaLAPACK/MPI parts) only.
#

MUMPS_PAR_DIR=""
SCALAPACK_LIBRARIES=""
if [[ $MPI_OK -eq 1 ]]; then
    build_mumps mumps-par -DMUMPS_parallel=on -DMUMPS_metis=off -DMUMPS_parmetis=off \
        -DMPI_C_COMPILER="$MPICC" -DMPI_Fortran_COMPILER="$MPIFC"
    MUMPS_PAR_DIR="$DEPS_DIR/mumps-par/install"

    # ScaLAPACK: built and installed by the superbuild if none was found, else the
    # one it found (from its CMake cache)
    if [[ -f "$MUMPS_PAR_DIR/lib/libscalapack.a" ]]; then
        SCALAPACK_LIBRARIES="$MUMPS_PAR_DIR/lib/libscalapack.a"
    else
        SCALAPACK_LIBRARIES="$(sed -n 's/^SCALAPACK_LIBRARY:FILEPATH=//p' \
                               "$DEPS_DIR/mumps-par/build/CMakeCache.txt" 2>/dev/null | head -1)"
        [[ -n "$SCALAPACK_LIBRARIES" ]] \
            || echo "WARNING mumps-par: ScaLAPACK library not found, pass SCALAPACK_LIBRARIES to cmake yourself"
    fi
fi

#
# record the results for makeMac.sh
#

cat > "$DEPS_DIR/deps.env" <<EOF
# written by makeMacDEPS.sh, sourced by makeMac.sh
MUMPS_SEQ_DIR="$MUMPS_SEQ_DIR"
MUMPS_PAR_DIR="$MUMPS_PAR_DIR"
SCALAPACK_LIBRARIES="$SCALAPACK_LIBRARIES"
AMGCL_DIR="$AMGCL_DIR"
EOF

echo "Done. MUMPS_SEQ_DIR=$MUMPS_SEQ_DIR"
[[ -n "$MUMPS_PAR_DIR" ]] && echo "      MUMPS_PAR_DIR=$MUMPS_PAR_DIR"
echo "      (also in $DEPS_DIR/deps.env)"
exit 0
