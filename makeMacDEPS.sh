#!/bin/bash
#
# Build the solver libraries OpenSees uses on MacOS: MUMPS, sequential and,
# if MPI is available, parallel, each in its own folder.
#
# Usage: makeMacDEPS.sh [--arch arm64|x86_64] [--deps-dir <dir>] [--ref <tag>]
#                       [--jobs <n>] [--no-parallel] [--force] [--petsc]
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
#   --petsc       also build PETSc (with hypre) for system Petsc in OpenSeesSP/MP
#                 (needs MPI; about 15-20 minutes).
#
# Result:
#   <deps-dir>/mumps-seq/install   sequential MUMPS (no MPI) for OpenSees, OpenSeesPy
#                                  -> cmake -DMUMPS_SEQ_DIR=
#   <deps-dir>/mumps-par/install   parallel MUMPS (MPI) for OpenSeesSP, OpenSeesMP
#                                  -> cmake -DMUMPS_DIR=     (only if MPI found)
#   <deps-dir>/src/amgcl           AMGCL headers (release 1.5.1) for system AMG
#                                  -> cmake -DAMGCL_DIR=
#   <deps-dir>/superlu/install     SuperLU (release 7.0.1) for system SuperLU
#                                  -> cmake -DSUPERLU_DIR=
#   <deps-dir>/metis               METIS 5 (from the sequential MUMPS build) for OpenSeesSP/MP
#                                  -> cmake -DMETIS_DIR=
#   <deps-dir>/superlu_dist/install SuperLU_DIST (release 9.4.0) for OpenSeesSP/MP
#                                  -> cmake -DSUPERLU_DIST_DIR= (only if MPI found)
#   <deps-dir>/petsc/install       PETSc (release 3.26.2, with hypre) for OpenSeesSP/MP
#                                  -> cmake -DPETSC_DIR=   (only with --petsc, if MPI found)
#   <deps-dir>/deps.env            shell file setting MUMPS_SEQ_DIR, MUMPS_PAR_DIR, AMGCL_DIR,
#                                  SUPERLU_DIR, METIS_DIR, SUPERLU_DIST_DIR and PETSC_DIR,
#                                  for makeMac.sh to source
#
# MUMPS comes from https://github.com/scivision/mumps-superbuild, which downloads
# the MUMPS source (CeCILL-C licence) and, for the sequential build, METIS 5.
# BLAS/LAPACK is Apple Accelerate, as for OpenSees.
#
# Requires: cmake, git, gfortran (brew install gcc); for the parallel build an MPI
# with Fortran support (brew install open-mpi).

usage() {
    sed -n '6,19p' "$0" | sed 's/^# \{0,1\}//'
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
BUILD_PETSC=0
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
        --petsc)
            BUILD_PETSC=1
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
# SuperLU (BSD licence) for system SuperLU: the release tag, double precision
# only, a static library using Accelerate's BLAS. If it cannot be built, OpenSees
# uses its copy in OTHER (SuperLU 5.1.1).
#

SUPERLU_REF="v7.0.1"
build_superlu() {
    local src="$DEPS_DIR/src/superlu"
    local build="$DEPS_DIR/superlu/build"
    local install="$DEPS_DIR/superlu/install"
    local stamp="superlu=$SUPERLU_REF arch=${ARCH:-native} macos=$MACOS_TARGET"
    if [[ $FORCE -eq 0 && -f "$install/include/slu_ddefs.h" && -f "$install/lib/libsuperlu.a" \
          && "$(cat "$install/opensees_deps.txt" 2>/dev/null)" == "$stamp" ]]; then
        echo "superlu: already installed in $install (use --force to rebuild)"
        return 0
    fi
    if [[ "$(cat "$src/.opensees_ref" 2>/dev/null)" != "$SUPERLU_REF" ]]; then
        rm -rf "${src:?}"
        git -c advice.detachedHead=false clone --quiet --depth 1 --branch "$SUPERLU_REF" \
            https://github.com/xiaoyeli/superlu.git "$src" || return 1
        echo "$SUPERLU_REF" > "$src/.opensees_ref"
    fi
    rm -rf "$build" "$install"
    local opts=(
        -DCMAKE_BUILD_TYPE=Release
        -DCMAKE_INSTALL_PREFIX="$install"
        -DBUILD_SHARED_LIBS=OFF
        -DCMAKE_POSITION_INDEPENDENT_CODE=ON
        -Denable_single=OFF -Denable_double=ON -Denable_complex=OFF -Denable_complex16=OFF
        -Denable_examples=OFF -Denable_tests=OFF -Denable_fortran=OFF -Denable_doc=OFF
        -Denable_matlabmex=OFF
        # the vendor BLAS OpenSees links, not SuperLU's own copy (same function names)
        -Denable_internal_blaslib=OFF -DBLA_VENDOR=Apple
        -DCMAKE_OSX_DEPLOYMENT_TARGET="$MACOS_TARGET"
    )
    [[ -n "$ARCH" ]] && opts+=(-DCMAKE_OSX_ARCHITECTURES="$ARCH")
    echo "superlu: configuring, building"
    cmake -S "$src" -B "$build" "${opts[@]}" > "$DEPS_DIR/superlu.log" 2>&1 || return 1
    grep -q "Using TPL_BLAS_LIBRARIES" "$DEPS_DIR/superlu.log" || return 1
    cmake --build "$build" --parallel "$JOBS" >> "$DEPS_DIR/superlu.log" 2>&1 || return 1
    cmake --install "$build" >> "$DEPS_DIR/superlu.log" 2>&1 || return 1
    echo "$stamp" > "$install/opensees_deps.txt"
    echo "superlu: installed in $install"
}
SUPERLU_DIR="$DEPS_DIR/superlu/install"
if ! build_superlu; then
    echo "WARNING could not build SuperLU $SUPERLU_REF (see $DEPS_DIR/superlu.log): OpenSees will use OTHER/SuperLU_5.1.1"
    SUPERLU_DIR=""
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
# METIS 5 (Apache licence) for OpenSeesSP/MP's partitioner: the METIS that the
# sequential MUMPS build made, copied alone to its own folder (not the MUMPS
# headers, whose stub mpi.h must not be seen by the MPI build)
#

METIS_DIR="$DEPS_DIR/metis"
rm -rf "$METIS_DIR"
mkdir -p "$METIS_DIR/include" "$METIS_DIR/lib"
cp "$MUMPS_SEQ_DIR/include/metis.h" "$METIS_DIR/include/"
for _lib in metis GKlib; do
    for _f in "$MUMPS_SEQ_DIR"/lib*/lib${_lib}.a; do
        [[ -f "$_f" ]] && cp "$_f" "$METIS_DIR/lib/"
    done
done
if [[ ! -f "$METIS_DIR/lib/libmetis.a" ]]; then
    echo "WARNING no METIS in $MUMPS_SEQ_DIR: OpenSeesSP/MP will use OTHER/METIS (METIS 4)"
    METIS_DIR=""
fi

#
# SuperLU_DIST (BSD licence), for system SuperLU -npRow -npCol in OpenSeesSP/MP:
# MPI, the METIS above for its ordering, no ParMETIS, OpenMP or GPU
#

SUPERLU_DIST_REF="v9.4.0"
build_superlu_dist() {
    local src="$DEPS_DIR/src/superlu_dist"
    local build="$DEPS_DIR/superlu_dist/build"
    local install="$DEPS_DIR/superlu_dist/install"
    local stamp="superlu_dist=$SUPERLU_DIST_REF arch=${ARCH:-native} macos=$MACOS_TARGET"
    if [[ $FORCE -eq 0 && -f "$install/include/superlu_ddefs.h" && -f "$install/lib/libsuperlu_dist.a" \
          && "$(cat "$install/opensees_deps.txt" 2>/dev/null)" == "$stamp" ]]; then
        echo "superlu_dist: already installed in $install (use --force to rebuild)"
        return 0
    fi
    if [[ "$(cat "$src/.opensees_ref" 2>/dev/null)" != "$SUPERLU_DIST_REF" ]]; then
        rm -rf "${src:?}"
        git -c advice.detachedHead=false clone --quiet --depth 1 --branch "$SUPERLU_DIST_REF" \
            https://github.com/xiaoyeli/superlu_dist.git "$src" || return 1
        echo "$SUPERLU_DIST_REF" > "$src/.opensees_ref"
    fi
    rm -rf "$build" "$install"
    local opts=(
        -DCMAKE_BUILD_TYPE=Release
        -DCMAKE_INSTALL_PREFIX="$install"
        -DCMAKE_INSTALL_LIBDIR=lib
        -DBUILD_SHARED_LIBS=OFF
        -DCMAKE_POSITION_INDEPENDENT_CODE=ON
        -DCMAKE_C_COMPILER="$MPICC"
        -DCMAKE_CXX_COMPILER="${MPICC%mpicc}mpicxx"
        -Denable_single=OFF -Denable_double=ON -Denable_complex16=OFF
        -Denable_examples=OFF -Denable_tests=OFF -Denable_doc=OFF -Denable_python=OFF
        -DXSDK_ENABLE_Fortran=OFF -Denable_openmp=OFF
        -DTPL_ENABLE_PARMETISLIB=OFF -DTPL_ENABLE_METISLIB=ON
        -DTPL_METIS_LIBRARIES="$METIS_DIR/lib/libmetis.a;$METIS_DIR/lib/libGKlib.a"
        -DTPL_METIS_INCLUDE_DIRS="$METIS_DIR/include"
        -DTPL_ENABLE_LAPACKLIB=OFF
        # the vendor BLAS OpenSees links, not SuperLU_DIST's own copy (same function names)
        -DTPL_ENABLE_INTERNAL_BLASLIB=OFF
        -DBLA_VENDOR=Apple
        -DCMAKE_OSX_DEPLOYMENT_TARGET="$MACOS_TARGET"
    )
    [[ -n "$ARCH" ]] && opts+=(-DCMAKE_OSX_ARCHITECTURES="$ARCH")
    echo "superlu_dist: configuring, building"
    cmake -S "$src" -B "$build" "${opts[@]}" > "$DEPS_DIR/superlu_dist.log" 2>&1 || return 1
    grep -q "Using TPL_BLAS_LIBRARIES" "$DEPS_DIR/superlu_dist.log" || return 1
    grep -q "Enabled support for METIS" "$DEPS_DIR/superlu_dist.log" || return 1
    cmake --build "$build" --parallel "$JOBS" >> "$DEPS_DIR/superlu_dist.log" 2>&1 || return 1
    cmake --install "$build" >> "$DEPS_DIR/superlu_dist.log" 2>&1 || return 1
    echo "$stamp" > "$install/opensees_deps.txt"
    echo "superlu_dist: installed in $install"
}
SUPERLU_DIST_DIR=""
if [[ $MPI_OK -eq 1 && -n "$METIS_DIR" ]]; then
    SUPERLU_DIST_DIR="$DEPS_DIR/superlu_dist/install"
    if ! build_superlu_dist; then
        echo "WARNING could not build SuperLU_DIST $SUPERLU_DIST_REF (see $DEPS_DIR/superlu_dist.log): OpenSeesSP/MP will use OTHER/SuperLU_DIST_4.3"
        SUPERLU_DIST_DIR=""
    fi
fi

#
# PETSc (BSD licence), only with --petsc, for system Petsc in OpenSeesSP/MP: the
# release tag, static, optimized, MPI, Accelerate, and hypre (Apache/MIT licence)
# downloaded and built by PETSc's configure
#

PETSC_REF="v3.26.2"
build_petsc() {
    local src="$DEPS_DIR/src/petsc"
    local install="$DEPS_DIR/petsc/install"
    local stamp="petsc=$PETSC_REF arch=${ARCH:-native} macos=$MACOS_TARGET mpicc=$MPICC"
    if [[ $FORCE -eq 0 && -f "$install/lib/libpetsc.a" && -f "$install/lib/pkgconfig/PETSc.pc" \
          && "$(cat "$install/opensees_deps.txt" 2>/dev/null)" == "$stamp" ]]; then
        echo "petsc: already installed in $install (use --force to rebuild)"
        return 0
    fi
    if [[ "$(cat "$src/.opensees_ref" 2>/dev/null)" != "$PETSC_REF" ]]; then
        rm -rf "${src:?}"
        git -c advice.detachedHead=false clone --quiet --depth 1 --branch "$PETSC_REF" \
            https://gitlab.com/petsc/petsc.git "$src" || return 1
        echo "$PETSC_REF" > "$src/.opensees_ref"
    fi
    rm -rf "$install" "$src/arch-opensees"
    echo "petsc: configuring, building (with hypre; this takes a while)"
    (
        cd "$src" || exit 1
        # clang and gfortran take the oldest macOS to support from this variable
        export MACOSX_DEPLOYMENT_TARGET="$MACOS_TARGET"
        python3 ./configure PETSC_ARCH=arch-opensees --prefix="$install" \
            --with-cc="$MPICC" --with-cxx="${MPICC%mpicc}mpicxx" --with-fc="$MPIFC" \
            --with-debugging=0 COPTFLAGS=-O2 CXXOPTFLAGS=-O2 FOPTFLAGS=-O2 \
            --with-shared-libraries=0 --with-blaslapack-lib="-framework Accelerate" \
            --download-hypre --with-x=0 --with-fortran-bindings=0 || exit 1
        make PETSC_DIR="$src" PETSC_ARCH=arch-opensees all || exit 1
        make PETSC_DIR="$src" PETSC_ARCH=arch-opensees install || exit 1
    ) > "$DEPS_DIR/petsc.log" 2>&1 || return 1
    echo "$stamp" > "$install/opensees_deps.txt"
    echo "petsc: installed in $install"
}
PETSC_DIR=""
if [[ $BUILD_PETSC -eq 1 ]]; then
    if [[ $MPI_OK -eq 1 ]]; then
        PETSC_DIR="$DEPS_DIR/petsc/install"
        if ! build_petsc; then
            echo "WARNING could not build PETSc $PETSC_REF (see $DEPS_DIR/petsc.log): OpenSeesSP/MP without system Petsc"
            PETSC_DIR=""
        fi
    else
        echo "WARNING --petsc needs MPI: PETSc not built"
    fi
fi

#
# parallel MUMPS: MPI + ScaLAPACK (found, or built by the superbuild).
# METIS off: OpenSeesSP/MP link the METIS above (or OTHER/METIS) themselves;
# PORD (and the ScaLAPACK/MPI parts) only.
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
SUPERLU_DIR="$SUPERLU_DIR"
METIS_DIR="$METIS_DIR"
SUPERLU_DIST_DIR="$SUPERLU_DIST_DIR"
PETSC_DIR="$PETSC_DIR"
EOF

echo "Done. MUMPS_SEQ_DIR=$MUMPS_SEQ_DIR"
[[ -n "$MUMPS_PAR_DIR" ]] && echo "      MUMPS_PAR_DIR=$MUMPS_PAR_DIR"
echo "      (also in $DEPS_DIR/deps.env)"
exit 0
