# Toolchain for building MUMPS (github.com/OpenSees/mumps) so it matches OpenSees' Windows ABI:
#   MSVC cl for C, Intel ifx for Fortran, static CRT (/MT) and static Intel Fortran runtime,
#   MKL static LP64 sequential, Intel MPI. Used by cmake/windows/build_win_mpi.py.
#
# Setting CMAKE_SYSTEM_NAME explicitly makes CMake treat the build as cross-compiling.
# MUMPS' cmake/compilers.cmake only adds /QxHost when NOT CMAKE_CROSSCOMPILING; /QxHost
# targets the build machine's CPU, so a /QxHost MUMPS can fault with an illegal instruction
# on an older CPU. Nothing in MUMPS uses try_run, so cross-compiling has no other effect here.
set(CMAKE_SYSTEM_NAME Windows)
set(CMAKE_SYSTEM_PROCESSOR AMD64)

set(CMAKE_C_COMPILER cl)
set(CMAKE_Fortran_COMPILER ifx)

# /MT for C, /libs:static /threads for ifx (CMake maps this for IntelLLVM Fortran too).
# OpenSees' CMakeLists.txt forces MultiThreaded for MSVC, and conan builds Tcl/HDF5/zlib
# with compiler.runtime=static, so MUMPS has to match.
set(CMAKE_MSVC_RUNTIME_LIBRARY MultiThreaded CACHE STRING "" FORCE)
