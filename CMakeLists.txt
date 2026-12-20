#==============================================================================
#
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#     (c) Copyright 1999-2021 The Regents of the University of California
#                             All Rights Reserved
# (Copyright and Disclaimer @ http://www.berkeley.edu/OpenSees/copyright.html)
#
#------------------------------------------------------------------------------
#
# Major sections:
# - General Setup
# - External Libreries (Conan or User supplied paths)
# - Libraries
# - Executables
# - Option Application
#
#==============================================================================

cmake_minimum_required(VERSION 3.16)
project(OpenSeesFramework LANGUAGES C CXX Fortran)


set(CMAKE_DISABLE_IN_SOURCE_BUILD ON)
set(OPS_EXTERN_SOURCE_DIR "${PROJECT_SOURCE_DIR}/OTHER/")
set(OPS_EXTERNALS_DIR "${PROJECT_SOURCE_DIR}/OTHER/")
set(OPS_BUNDLED_DIR "${PROJECT_SOURCE_DIR}/OTHER/")
set(OPS_SRC_DIR "${PROJECT_SOURCE_DIR}/SRC/")

set(CMAKE_MODULE_PATH "${CMAKE_MODULE_PATH}" "${PROJECT_SOURCE_DIR}/cmake/cmake")
include(OpenSeesFunctions)

# include user config
include(${PROJECT_SOURCE_DIR}/Conf.cmake)

#
# for ubuntu this has to be before the Compiler SPECIFIC stuff below .. go figure!
#

find_package(MPI)



#cmake -DCMAKE_RULE_MESSAGES:BOOL=OFF -DCMAKE_VERBOSE_MAKEFILE:BOOL=ON .

#
# Compiler SPECIFIC
#



if ("${CMAKE_CXX_COMPILER_ID}" MATCHES "Clang")
 MESSAGE("STATUS" "COMPILER: Clang (macOS Configuration)")

 set(CMAKE_OSX_DEPLOYMENT_TARGET "13.0")
 set(BUILD_SHARED_LIBS OFF)

 # 1. Ask gfortran for the absolute path to the static (.a) files
 execute_process(COMMAND ${CMAKE_Fortran_COMPILER} --print-file-name=libgfortran.a OUTPUT_VARIABLE GF_STATIC OUTPUT_STRIP_TRAILING_WHITESPACE)
 execute_process(COMMAND ${CMAKE_Fortran_COMPILER} --print-file-name=libquadmath.a OUTPUT_VARIABLE QM_STATIC OUTPUT_STRIP_TRAILING_WHITESPACE)
 execute_process(COMMAND ${CMAKE_Fortran_COMPILER} --print-file-name=libgcc.a OUTPUT_VARIABLE GCC_STATIC OUTPUT_STRIP_TRAILING_WHITESPACE)

 # 2. CLEAR THE IMPLICIT DYNAMIC FLAGS
 # This prevents CMake from adding '-lgfortran -lquadmath' to the end of the command
 set(CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES "")

 # 3. Force the linker to use these specific archive files
 # link_libraries applies to all targets created after this line
 link_libraries("${GF_STATIC}" "${QM_STATIC}" "${GCC_STATIC}")
    
 # Optional: ensure we search for static libs first for other dependencies
 set(CMAKE_FIND_LIBRARY_SUFFIXES ".a;.dylib")
 # set(CMAKE_FIND_LIBRARY_SUFFIXES ".a")
 set(BUILD_SHARED_LIBS OFF)
 # set(CMAKE_EXE_LINKER_FLAGS "-static")

elseif ("${CMAKE_CXX_COMPILER_ID}" MATCHES "GNU")

 # set(CMAKE_FIND_LIBRARY_SUFFIXES ".so")
 set(BUILD_SHARED_LIBS OFF)
 # set(CMAKE_EXE_LINKER_FLAGS "-static")
 add_compile_options(-fPIC)
 set(CMAKE_POSITION_INDEPENDENT_CODE ON)
 set(CMAKE_EXE_LINKER_FLAGS "-static-libgcc -static-libstdc++")
 set(CMAKE_SHARED_LINKER_FLAGS "-static-libgcc -static-libstdc++")

 # Executables: link the Fortran runtime statically (as on macOS) so users don't need libgfortran5.
 # libgfortran.a from gcc-toolset is not -fPIC, so it can't go into OpenSeesPy.so; shared libs keep
 # the dynamic runtime. Trick: GNU ld resolves -lgfortran from the first -L dir holding a match, so
 # executables get an -L dir containing only the .a archives (the implicit -lgfortran stays at the
 # end of the link line, where static archive order needs it).
 execute_process(COMMAND ${CMAKE_Fortran_COMPILER} -print-file-name=libgfortran.a OUTPUT_VARIABLE GF_STATIC OUTPUT_STRIP_TRAILING_WHITESPACE)
 execute_process(COMMAND ${CMAKE_Fortran_COMPILER} -print-file-name=libquadmath.a OUTPUT_VARIABLE QM_STATIC OUTPUT_STRIP_TRAILING_WHITESPACE)
 if (IS_ABSOLUTE "${GF_STATIC}" AND EXISTS "${GF_STATIC}")
   set(OPS_STATIC_FORTRAN_DIR "${CMAKE_BINARY_DIR}/static_fortran")
   file(MAKE_DIRECTORY "${OPS_STATIC_FORTRAN_DIR}")
   file(COPY "${GF_STATIC}" DESTINATION "${OPS_STATIC_FORTRAN_DIR}")
   if (IS_ABSOLUTE "${QM_STATIC}" AND EXISTS "${QM_STATIC}")
     file(COPY "${QM_STATIC}" DESTINATION "${OPS_STATIC_FORTRAN_DIR}")
   endif()
   string(APPEND CMAKE_EXE_LINKER_FLAGS " -L${OPS_STATIC_FORTRAN_DIR}")
   message(STATUS "Fortran runtime linked statically into executables: ${GF_STATIC}")
 endif()
 MESSAGE("COMPILER: GNU")

elseif ("${CMAKE_CXX_COMPILER_ID}" MATCHES "Intel")
 MESSAGE("COMPILER: Intel")
 add_compile_options(-fPIC)

elseif ("${CMAKE_CXX_COMPILER_ID}" MATCHES "MSVC")
 MESSAGE("COMPILER: MSVC")
 set(CMAKE_FIND_LIBRARY_SUFFIXES ".lib")
 set(BUILD_SHARED_LIBS OFF)
 set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded")
else()
  MESSAGE("COMPILER: UKNOWN COMPILER ${CMAKE_CXX_COMPILER_ID}")
endif()


#
# external packages
#

add_library(OPS_External_packages INTERFACE)
add_library(OPS_OS_Specific_libs INTERFACE)

#
# Conan (manages external dependencies for a typical build)
#

MESSAGE("${CMAKE_BINARY_DIR}")


if(CONAN_EXPORTED)
    message(STATUS "USING CONAN (via Transparent Integration)")
    set(USING_CONAN TRUE)
else()
    message(STATUS "NOT USING CONAN (System Search)")
    include(OpenSeesFunctions) # Your custom logic
endif()

find_package(ZLIB REQUIRED)
find_package(HDF5 REQUIRED)
find_package(TCL REQUIRED)

if(TARGET tcl::tcl)
	  
    message(STATUS "Found tcl::tcl target")
    include_directories(${TCL_INCLUDE_DIR})
    if (TCL_INCLUDE_DIR)
        find_file(TCL_INIT_FILE init.tcl
    	    PATHS 
            "${TCL_INCLUDE_DIR}/../lib"
            "${TCL_INCLUDE_DIR}/../lib/tcl8.6"
            NO_DEFAULT_PATH
    	)
     endif()

    if(TCL_INIT_FILE)
        message(STATUS "Confirmed TCL_INIT_FILE at: ${TCL_INIT_FILE}")
    else()
        message(WARNING "init.tcl not found automatically. Check your Tcl installation structure.")
    endif()

  else()
  
    # This is where Stampede3 usually lands. 
    # We manually create the lowercase target so the linker is happy.
    if(TCL_FOUND AND NOT TARGET tcl::tcl)
        add_library(tcl::tcl UNKNOWN IMPORTED)
        set_target_properties(tcl::tcl PROPERTIES
            IMPORTED_LOCATION "${TCL_LIBRARY}"
            INTERFACE_INCLUDE_DIRECTORIES "${TCL_INCLUDE_PATH}"
        )
    endif()

    set(TCL_LIBRARIES tcl::tcl)
    include_directories(${TCL_INCLUDE_PATH})
    
    # Use the actual library path found to find init.tcl
    get_filename_component(TCL_LIB_DIR "${TCL_LIBRARY}" DIRECTORY)
    get_filename_component(TCL_INIT_FILE "${TCL_LIB_DIR}/tcl8.6/init.tcl" ABSOLUTE)

    message(STATUS "2 TCL_INIT_FILE at ${TCL_INIT_FILE}")
endif()

message(STATUS "3 TCL_INIT_FILE at ${TCL_INIT_FILE}")


find_package(Eigen3 REQUIRED)

if(TARGET Eigen3::Eigen)
    # This pulls the include directory directly from the target object
    get_target_property(EIGEN_INC Eigen3::Eigen INTERFACE_INCLUDE_DIRECTORIES)
    include_directories(${EIGEN_INC})
endif()
 
#if(Eigen3_FOUND)
#$   message(STATUS "OPS >>> FOUND EIGEN at ${Eigen3_INCLUDE_DIR}")  
#   include_directories(${Eigen3_INCLUDE_DIR})
#   add_compile_definitions(_EIGEN3)
#else()
#   message(STATUS "OPS >>> Could not find Eigen3")
#endif()


#
# add git log tag
#

find_package(Git QUIET)

if(GIT_FOUND)
    execute_process(
        COMMAND ${GIT_EXECUTABLE} log -1 --format=%H
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        OUTPUT_VARIABLE GIT_VERSION
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
else()
    set(GIT_VERSION "unknown")
endif()

# Pass this to your code as a preprocessor definition
add_definitions(-DOPENSEES_VERSION="${GIT_VERSION}")


#
# define user-selectable options for end target
#

set_property(CACHE OPS_FINAL_TARGET PROPERTY STRINGS
    G3 OpenSees OpenSeesMP OpenSeesSP OpenSeesPy)

#
# OS Configuration:
#  defines: compile flags & user supplied paths and includes if not using conan
#

if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fPIC")
  add_compile_definitions(_LINUX _UNIX _TCL85)
  if (NOT_USING_CONAN)
    include(OpenSeesDependenciesUnix)
  endif()
endif()

if(CMAKE_SYSTEM_NAME STREQUAL "Darwin")
  set(OPS_Use_Graphics_Option None)
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fPIC")
  add_compile_definitions(_LINUX _UNIX _TCL85)
  if (NOT_USING_CONAN)
    include(OpenSeesDependenciesUnix)
  endif()
endif()

if(CMAKE_SYSTEM_NAME STREQUAL "Windows")
    target_link_libraries(OPS_OS_Specific_libs INTERFACE wsock32 ws2_32)
    add_compile_definitions(_WIN32 _TCL85)
  if (NOT_USING_CONAN)
    include(OpenSeesDependenciesWin)
  endif()
endif()

#==============================================================================
#                            General Setup
#
#==============================================================================
#----------------------------------------------------------------
# Compilers
#----------------------------------------------------------------

# Fortran
#--------------------------------------
enable_language(Fortran)

# C++
#--------------------------------------

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_C_STANDARD 11)
set(CMAKE_FORTRAN_STANDARD 08)

set(CMAKE_CXX_ARCHIVE_CREATE "<CMAKE_AR> cqls <TARGET> <LINK_FLAGS> <OBJECTS>")
#add_compile_options(-g)

# Warnings
#opensees_add_cxx_flag(
#    GNU  -Wall
#    MSVC /W0
#)

# Floating-point
#opensees_add_cxx_flag(
#    GNU  -ffloat-store
#    MSVC /fp:precise
#)

#----------------------------------------------------------------
# Global Includes
#----------------------------------------------------------------
# include paths to main abstract classes

# NOTE BeamIntegration and MatrixUtil need to be removed from element/forceBEamColumn

include_directories(
  ${OPS_SRC_DIR}
  ${OPS_SRC_DIR}/matrix
  ${OPS_SRC_DIR}/handler
  ${OPS_SRC_DIR}/database
  ${OPS_SRC_DIR}/element
  ${OPS_SRC_DIR}/element/forceBeamColumn
  ${OPS_SRC_DIR}/element/nonlinearBeamColumn/matrixutil
  ${OPS_SRC_DIR}/coordTransformation
  ${OPS_SRC_DIR}/damping
  ${OPS_SRC_DIR}/tagged
  ${OPS_SRC_DIR}/tagged/storage
  ${OPS_SRC_DIR}/recorder
  ${OPS_SRC_DIR}/renderer
  ${OPS_SRC_DIR}/damage
  ${OPS_SRC_DIR}/recorder/response
  ${OPS_SRC_DIR}/material
  ${OPS_SRC_DIR}/material/section
  ${OPS_SRC_DIR}/material/uniaxial
  ${OPS_SRC_DIR}/material/nD
  ${OPS_SRC_DIR}/graph/graph
  ${OPS_SRC_DIR}/graph/numberer
  ${OPS_SRC_DIR}/graph/partitioner
  ${OPS_SRC_DIR}/domain/component
  ${OPS_SRC_DIR}/domain/domain
  ${OPS_SRC_DIR}/domain/subdomain
  ${OPS_SRC_DIR}/domain/load
  ${OPS_SRC_DIR}/domain/loadBalancer
  ${OPS_SRC_DIR}/domain/pattern
  ${OPS_SRC_DIR}/domain/groundMotion
  ${OPS_SRC_DIR}/domain/node
  ${OPS_SRC_DIR}/domain/constraints
  ${OPS_SRC_DIR}/domain/region
  ${OPS_SRC_DIR}/analysis/algorithm
  ${OPS_SRC_DIR}/analysis/dof_grp
  ${OPS_SRC_DIR}/analysis/fe_ele
  ${OPS_SRC_DIR}/analysis/algorithm/equiSolnAlgo
  ${OPS_SRC_DIR}/analysis/algorithm/eigenAlgo
  ${OPS_SRC_DIR}/analysis/algorithm/domainDecompAlgo
  ${OPS_SRC_DIR}/analysis/analysis
  ${OPS_SRC_DIR}/analysis/integrator
  ${OPS_SRC_DIR}/analysis/handler
  ${OPS_SRC_DIR}/analysis/numberer
  ${OPS_SRC_DIR}/analysis/model
  ${OPS_SRC_DIR}/convergenceTest
  ${OPS_SRC_DIR}/modelbuilder
  ${OPS_SRC_DIR}/system_of_eqn
  ${OPS_SRC_DIR}/system_of_eqn/linearSOE
  ${OPS_SRC_DIR}/system_of_eqn/eigenSOE
  ${OPS_SRC_DIR}/actor/actor
  ${OPS_SRC_DIR}/actor/channel
  ${OPS_SRC_DIR}/actor/objectBroker
  ${OPS_SRC_DIR}/actor/message
  ${OPS_BUNDLED_DIR}/eigenAPI
)

# TODO: Temporary fix; include all directories with .h files through glob
file(GLOB_RECURSE ops_include_files CONFIGURE_DEPENDS
    ${OPS_SRC_DIR}/*.h
    ${OPS_BUNDLED_DIR}/*.h
)
set(OPS_INCLUDE_DIRS "")
foreach(filepath ${ops_include_files})
    get_filename_component(dir_path ${filepath} PATH)
    set(OPS_INCLUDE_DIRS ${OPS_INCLUDE_DIRS} ${dir_path})
endforeach()
list(REMOVE_DUPLICATES OPS_INCLUDE_DIRS)
# SuperLU from make*DEPS (-DSUPERLU_DIR, below): not the headers of OTHER/SuperLU_5.1.1
if(DEFINED SUPERLU_DIR AND EXISTS "${SUPERLU_DIR}/include/slu_ddefs.h")
  list(FILTER OPS_INCLUDE_DIRS EXCLUDE REGEX "/OTHER/SuperLU_5\\.1\\.1")
endif()
# METIS 5 from make*DEPS (-DMETIS_DIR, below): not the metis.h of OTHER/METIS (METIS 4)
if(DEFINED METIS_DIR AND EXISTS "${METIS_DIR}/include/metis.h")
  list(FILTER OPS_INCLUDE_DIRS EXCLUDE REGEX "/OTHER/METIS$")
endif()
# SuperLU_DIST from make*DEPS (-DSUPERLU_DIST_DIR, below): not the headers of OTHER/SuperLU_DIST_4.3
if(DEFINED SUPERLU_DIST_DIR AND EXISTS "${SUPERLU_DIST_DIR}/include/superlu_ddefs.h")
  list(FILTER OPS_INCLUDE_DIRS EXCLUDE REGEX "/OTHER/SuperLU_DIST_4\\.3")
endif()

include_directories(${OPS_INCLUDE_DIRS})
# end TODO

# ##############################################################
#
# NUMERICAL and OpenSees LIBRARIES
#
# ##############################################################

#
# NUMERICAL LIBRARIES
#

# SuperLU: the release built by make*DEPS (-DSUPERLU_DIR=<install>), else the
# copy in OTHER (5.1.1)
if(DEFINED SUPERLU_DIR AND EXISTS "${SUPERLU_DIR}/include/slu_ddefs.h")
  unset(SUPERLU_LIBRARY CACHE)   # look again if SUPERLU_DIR changed
  find_library(SUPERLU_LIBRARY NAMES superlu libsuperlu
               PATHS "${SUPERLU_DIR}/lib" "${SUPERLU_DIR}/lib64" NO_DEFAULT_PATH)
  if(NOT SUPERLU_LIBRARY)
    message(FATAL_ERROR "SUPERLU_DIR=${SUPERLU_DIR}: libsuperlu not found")
  endif()
  set (SUPERLU_LIBRARIES ${SUPERLU_LIBRARY})
  include_directories(BEFORE "${SUPERLU_DIR}/include")
  message(STATUS "SuperLU: ${SUPERLU_LIBRARY}")
else()
  if(DEFINED SUPERLU_DIR)
    message(WARNING "SUPERLU_DIR=${SUPERLU_DIR}: include/slu_ddefs.h not found, using OTHER/SuperLU_5.1.1")
  endif()
  add_subdirectory("${PROJECT_SOURCE_DIR}/OTHER/SuperLU_5.1.1")
  set (SUPERLU_LIBRARIES SUPERLU)
endif()
add_subdirectory("${PROJECT_SOURCE_DIR}/OTHER/UMFPACK")
set (UMFPACK_LIBRARIES UMFPACK)
add_subdirectory("${PROJECT_SOURCE_DIR}/OTHER/AMD")
set (AMD_LIBRARIES AMD)
add_subdirectory("${PROJECT_SOURCE_DIR}/OTHER/ARPACK")
set (ARPACK_LIBRARIES ARPACK)
add_subdirectory("${PROJECT_SOURCE_DIR}/OTHER/CSPARSE")
set (CSPARSE_LIBRARIES CSPARSE)
add_subdirectory("${PROJECT_SOURCE_DIR}/OTHER/ITPACK")
set (ITPACK_LIBRARIES ITPACK)
add_subdirectory("${PROJECT_SOURCE_DIR}/OTHER/tetgen1.4.3")
set (TETGEN_LIBRARIES tet)
add_subdirectory("${PROJECT_SOURCE_DIR}/OTHER/Triangle")
set (TRIANGLE_LIBRARIES triangle)
# add_subdirectory("${PROJECT_SOURCE_DIR}/OTHER/eigenAPI")
# set (EIGENAPI_LIBRARIES EIGENAPI)


if (NOT DEFINED LAPACK_LIBRARIES)
   find_package(LAPACK)
else()
   set (LAPACK_FOUND TRUE CACHE BOOL "providing own lapack lib")
endif()

# OpenSeesPy stable ABI (abi3): one opensees module works with every Python >= 3.11
# (compiled against the limited C API, not linked to a specific libpython)
option(OPS_PYTHON_STABLE_ABI "Build OpenSeesPy against the Python stable ABI (abi3, Python >= 3.11)" ON)
if (OPS_PYTHON_STABLE_ABI AND CMAKE_VERSION VERSION_LESS 3.26)
   message(WARNING "OPS_PYTHON_STABLE_ABI needs CMake >= 3.26; building version-specific OpenSeesPy")
   set(OPS_PYTHON_STABLE_ABI OFF)
endif()

if (NOT DEFINED Python_LIBRARIES)
   if (OPS_PYTHON_STABLE_ABI)
      find_package(Python 3.11 COMPONENTS Interpreter Development.Module Development.SABIModule)
   else()
      find_package(Python COMPONENTS Interpreter Development)
   endif()
else()
   set(OPS_PYTHON_STABLE_ABI OFF)   # user supplied their own python lib
   set (PYTHON_FOUND TRUE CACHE BOOL "providing own python lib")
endif()

# OpenSeesPy reliability: functionEvaluator Python, PythonRV 
if(Python_FOUND)
  add_compile_definitions(_PYTHON3)
  include_directories(${Python_INCLUDE_DIRS})
  if (OPS_PYTHON_STABLE_ABI)
    # applies to every file including Python.h (OpenSeesPy, SysOfEqnPython, PythonRV, ...)
    add_compile_definitions(Py_LIMITED_API=0x030B0000)
    message(STATUS "OpenSeesPy: building for Python stable ABI (abi3, >= 3.11)")
  endif()
endif()


find_package(MPI)
find_package(MKL)

#set (LAPACK_FOUND FALSE)
#set (BLAS_FOUND FALSE)

if(LAPACK_FOUND)
  message(STATUS "LAPACK was found.")
  message(STATUS "LAPACK_LINKER_FLAGS = ${LAPACK_LINKER_FLAGS}")
  message(STATUS "LAPACK_LIBRARIES = ${LAPACK_LIBRARIES}" )
else()
  add_subdirectory("${PROJECT_SOURCE_DIR}/OTHER/BLAS")
  add_subdirectory("${PROJECT_SOURCE_DIR}/OTHER/LAPACK")
  set(LAPACK_LIBRARIES LAPACK)
endif()

if(PYTHON_FOUND)
  message("Python_FOUND:${Python_FOUND}")
  #message("Python_VERSION:${Python_VERSION}")
  #message("Python_Development_FOUND:${Python_Development_FOUND}")
  message("Python_LIBRARIES:${Python_LIBRARIES}")
  message("Python_INCLUDES:${Python_INCLUDE_DIRS}")
else()
  message(STATUS "PYTHON NOT FOUND")
endif()


if(MPI_FOUND)
  message(STATUS "MPI was found.")
  message(STATUS "MPI was found .. path added ${MPI_C_INCLUDE_DIRS} ${MPI_FOUND}")
  if(WIN32)
    set(_mpi_incdirs "")
    foreach(_d ${MPI_C_INCLUDE_DIRS})
      string(REPLACE "Program Files (x86)" "PROGRA~2" _d "${_d}")
      string(REPLACE "Program Files" "PROGRA~1" _d "${_d}")
      list(APPEND _mpi_incdirs "${_d}")
    endforeach()
    include_directories(SYSTEM ${_mpi_incdirs})
    unset(_mpi_incdirs)
    unset(_d)
  else()
    include_directories(SYSTEM ${MPI_C_INCLUDE_DIRS})
  endif()
  #add_subdirectory("${PROJECT_SOURCE_DIR}/OTHER/MUMPS_5.4.1")
  #if(NOT CMAKE_SYSTEM_NAME STREQUAL "Windows")
  if (NOT DEFINED MUMPS_DIR)
  #    include(ExternalProject)
  #    ExternalProject_Add(mumps
  #       GIT_REPOSITORY    https://github.com/scivision/mumps.git
  #       GIT_TAG           v5.5.1.5
  #       SOURCE_DIR        "${CMAKE_BINARY_DIR}/mumps-src"
  #       BINARY_DIR        "${CMAKE_BINARY_DIR}"
  #       INSTALL_COMMAND   ""
  #     )
  #
  #    set (MUMPS_LIBRARIES "${CMAKE_BINARY_DIR}/libdmumps.lib;${CMAKE_BINARY_DIR}/libmumps_common.lib;${CMAKE_BINARY_DIR}/libpord.lib")
     set (MUMPS_FLAG -D_NOMUMPS)
     set (MUMPS_LIBRARIES "")
  else()
     set (MUMPS_FLAG -D_MUMPS)

     # MUMPS_DIR is either an install prefix (cmake --install: include/, lib/) or,
     # as before, the build directory of the scivision MUMPS CMake build, with the
     # libraries at its top and the headers in _deps/mumps-src (older builds) or
     # _deps/mumps_upstream-src (mumps-superbuild)
     set (MUMPS_INCLUDE_DIR "")
     foreach(_dir "${MUMPS_DIR}/include" "${MUMPS_DIR}/_deps/mumps-src/include" "${MUMPS_DIR}/_deps/mumps_upstream-src/include")
       if(NOT MUMPS_INCLUDE_DIR AND EXISTS "${_dir}/dmumps_c.h")
         set (MUMPS_INCLUDE_DIR "${_dir}")
       endif()
     endforeach()
     if(NOT MUMPS_INCLUDE_DIR)
       message(WARNING "MUMPS_DIR=${MUMPS_DIR}: dmumps_c.h not found in include/ or _deps/mumps-src/include")
       set (MUMPS_INCLUDE_DIR "${MUMPS_DIR}/_deps/mumps-src/include")
     endif()

     set (MUMPS_LIBRARIES "")
     foreach(_lib dmumps mumps_common pord)
       find_library(MUMPS_${_lib}_LIBRARY NAMES ${_lib} lib${_lib}
                    PATHS "${MUMPS_DIR}/lib" "${MUMPS_DIR}/lib64" "${MUMPS_DIR}" NO_DEFAULT_PATH)
       if(MUMPS_${_lib}_LIBRARY)
         list(APPEND MUMPS_LIBRARIES ${MUMPS_${_lib}_LIBRARY})
       elseif(CMAKE_SYSTEM_NAME STREQUAL "Windows")
         list(APPEND MUMPS_LIBRARIES "${MUMPS_DIR}/${_lib}.lib")
       else()
         list(APPEND MUMPS_LIBRARIES "${MUMPS_DIR}/lib${_lib}.a")
       endif()
     endforeach()
     message(STATUS "MUMPS (parallel) include: ${MUMPS_INCLUDE_DIR}")
     message(STATUS "MUMPS (parallel) libraries: ${MUMPS_LIBRARIES}")

  endif()

  # METIS, for partitioning the model in OpenSeesSP/MP: METIS 5 from make*DEPS
  # (-DMETIS_DIR=<dir with include/metis.h and lib/libmetis>), else the copy of
  # METIS 4 in OTHER
  if(DEFINED METIS_DIR AND EXISTS "${METIS_DIR}/include/metis.h")
    add_library(METIS INTERFACE)
    foreach(_lib metis GKlib GKlib_vendor)
      unset(METIS_${_lib}_LIBRARY CACHE)
      find_library(METIS_${_lib}_LIBRARY NAMES ${_lib} lib${_lib}
                   PATHS "${METIS_DIR}/lib" "${METIS_DIR}/lib64" NO_DEFAULT_PATH)
      if(METIS_${_lib}_LIBRARY)
        target_link_libraries(METIS INTERFACE ${METIS_${_lib}_LIBRARY})
      elseif(_lib STREQUAL "metis")
        message(FATAL_ERROR "METIS_DIR=${METIS_DIR}: libmetis not found")
      endif()
    endforeach()
    set(OPS_METIS5_INCLUDE_DIR "${METIS_DIR}/include")
    message(STATUS "METIS 5: ${METIS_DIR}")
  else()
    add_subdirectory("${PROJECT_SOURCE_DIR}/OTHER/METIS")
  endif()

  # SuperLU_DIST, for system SuperLU -npRow -npCol in OpenSeesSP/MP: the one
  # make*DEPS builds (-DSUPERLU_DIST_DIR), else the copy of 4.3 in OTHER
  if(DEFINED SUPERLU_DIST_DIR AND EXISTS "${SUPERLU_DIST_DIR}/include/superlu_ddefs.h")
    unset(SUPERLU_DIST_LIBRARY CACHE)
    find_library(SUPERLU_DIST_LIBRARY NAMES superlu_dist libsuperlu_dist
                 PATHS "${SUPERLU_DIST_DIR}/lib" "${SUPERLU_DIST_DIR}/lib64" NO_DEFAULT_PATH)
    if(NOT SUPERLU_DIST_LIBRARY)
      message(FATAL_ERROR "SUPERLU_DIST_DIR=${SUPERLU_DIST_DIR}: libsuperlu_dist not found")
    endif()
    add_library(SUPERLU_DIST INTERFACE)
    target_link_libraries(SUPERLU_DIST INTERFACE ${SUPERLU_DIST_LIBRARY} METIS)
    target_include_directories(SUPERLU_DIST INTERFACE "${SUPERLU_DIST_DIR}/include")
    message(STATUS "SuperLU_DIST: ${SUPERLU_DIST_LIBRARY}")
  else()
    if(DEFINED SUPERLU_DIST_DIR)
      message(WARNING "SUPERLU_DIST_DIR=${SUPERLU_DIST_DIR} has no include/superlu_ddefs.h: using OTHER/SuperLU_DIST_4.3")
    endif()
    add_subdirectory("${PROJECT_SOURCE_DIR}/OTHER/SuperLU_DIST_4.3/SRC")
  endif()
else()
  message(STATUS "MPI was NOT found.")
endif()

# OpenSeesSP & OpenSeesMP need MPI and a MUMPS install (-DMUMPS_DIR=)
if(MPI_FOUND AND DEFINED MUMPS_DIR)
  set(OPS_BUILD_PARALLEL TRUE)
else()
  set(OPS_BUILD_PARALLEL FALSE)
  message(STATUS "MPI or MUMPS_DIR missing .. OpenSeesSP and OpenSeesMP will not be built")
endif()

#
# Sequential MUMPS (no MPI) for OpenSees and OpenSeesPy:
#   -DMUMPS_SEQ_DIR=<install prefix of a MUMPS build with MUMPS_parallel=off>
#   (e.g. github.com/scivision/mumps-superbuild, cmake --install)
# OpenSeesSP/MP link the same OpenSees object libraries against MPI and the
# parallel MUMPS (-DMUMPS_DIR), so they are built in a separate build directory.
#

set(OPS_MUMPS_SEQ FALSE)
if(DEFINED MUMPS_SEQ_DIR)
  if(OPS_BUILD_PARALLEL)
    message(WARNING "MUMPS_SEQ_DIR is set: OpenSeesSP and OpenSeesMP are not built in this build directory, configure another one with -DMUMPS_DIR for them")
    set(OPS_BUILD_PARALLEL FALSE)
  endif()

  set(MUMPS_SEQ_LIBRARIES "")
  # link order matters for static libraries; GKlib_vendor (MSVC only) has the
  # regex functions GKlib uses
  foreach(_lib dmumps mumps_common pord metis GKlib GKlib_vendor mpiseq_fortran mpiseq_c)
    find_library(MUMPS_SEQ_${_lib}_LIBRARY NAMES ${_lib} lib${_lib}
                 PATHS "${MUMPS_SEQ_DIR}/lib" "${MUMPS_SEQ_DIR}/lib64" NO_DEFAULT_PATH)
    if(MUMPS_SEQ_${_lib}_LIBRARY)
      list(APPEND MUMPS_SEQ_LIBRARIES ${MUMPS_SEQ_${_lib}_LIBRARY})
    elseif(_lib MATCHES "^(dmumps|mumps_common|mpiseq_c|mpiseq_fortran)$")
      message(FATAL_ERROR "MUMPS_SEQ_DIR=${MUMPS_SEQ_DIR}: lib${_lib} not found, is this a sequential (MUMPS_parallel=off) install?")
    endif()
  endforeach()

  if(NOT EXISTS "${MUMPS_SEQ_DIR}/include/dmumps_c.h" OR NOT EXISTS "${MUMPS_SEQ_DIR}/include/mumps_seq/mpi.h")
    message(FATAL_ERROR "MUMPS_SEQ_DIR=${MUMPS_SEQ_DIR}: include/dmumps_c.h or include/mumps_seq/mpi.h not found")
  endif()

  # usage requirements for the code that calls MUMPS; kept off the global include
  # path as the MUMPS include dir also holds METIS 5 headers and a stub mpi.h
  add_library(OPS_MumpsSeq INTERFACE)
  target_include_directories(OPS_MumpsSeq INTERFACE
    "${MUMPS_SEQ_DIR}/include" "${MUMPS_SEQ_DIR}/include/mumps_seq")
  target_compile_definitions(OPS_MumpsSeq INTERFACE _MUMPS _MUMPS_SEQ)

  set(OPS_MUMPS_SEQ TRUE)
  message(STATUS "Sequential MUMPS: ${MUMPS_SEQ_DIR}")
endif()


if(MKL_FOUND)
  message(STATUS "MKL was found.")
  if (NOT DEFINED SCALAPACK_LIBRARIES)
     set (SCALAPACK_LIBRARIES ${MKL_LIBRARIES})
  endif()
  if(CMAKE_SYSTEM_NAME STREQUAL "Windows")
     if(EXISTS "${MKL_ROOT}/lib/mkl_core.lib")
      set(MKL_LPATH "${MKL_ROOT}/lib")
    elseif(EXISTS "${MKL_ROOT}/lib/intel64/mkl_core.lib")
      set(MKL_LPATH "${MKL_ROOT}/lib/intel64")
    else()
      message(FATAL_ERROR "MKL libraries not found in expected locations")
    endif()

    # lp64 (32-bit ints) to match MKL_INTERFACE_FULL=intel_lp64 and a default MUMPS build;
    # ilp64 here makes MUMPS's BLAS/ScaLAPACK calls read garbage arguments and crash
    set (SCALAPACK_LIBRARIES "${MKL_LPATH}/mkl_scalapack_lp64.lib;${MKL_LPATH}/mkl_intel_lp64.lib;${MKL_LPATH}/mkl_sequential.lib;${MKL_LPATH}/mkl_core.lib;${MKL_LPATH}/mkl_blacs_intelmpi_lp64.lib")
  endif()

else()
  message(STATUS "MKL NOT found .. user to provide -DSCALAPACK_LIBRARIES=")

endif()

message(STATUS "SCALAPACK_LIBRARIES=${SCALAPACK_LIBRARIES}")

#
# Platform sparse direct solvers used by "system SparseDirect"
#   macOS          : Apple Accelerate (on by default)
#   x86-64 with MKL: Intel oneMKL PARDISO (on if MKL was found above)
# with neither, system SparseDirect falls back to SuperLU
#

set(OPS_SPARSE_DIRECT_LIBRARIES "")
set(OPS_SPARSE_DIRECT_DEFINITIONS "")

if(APPLE)
  option(OPS_USE_ACCELERATE "Use Apple Accelerate sparse solvers for system SparseDirect" ON)
  # Apple's Sparse solver headers declare their API only for clang (they need its
  # overloadable attribute): with gcc (e.g. makeMac.sh --arch x86_64) SparseDirect
  # uses MUMPS or SuperLU instead
  if(OPS_USE_ACCELERATE AND NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    message(STATUS "SparseDirect: Apple Accelerate needs clang, not ${CMAKE_CXX_COMPILER_ID}: not used")
  elseif(OPS_USE_ACCELERATE)
    find_library(ACCELERATE_FRAMEWORK Accelerate)
    if(ACCELERATE_FRAMEWORK)
      list(APPEND OPS_SPARSE_DIRECT_LIBRARIES ${ACCELERATE_FRAMEWORK})
      list(APPEND OPS_SPARSE_DIRECT_DEFINITIONS _ACCELERATE_SPARSE)
      message(STATUS "SparseDirect: Apple Accelerate enabled")
    endif()
  endif()
endif()

option(OPS_USE_PARDISO "Use Intel oneMKL PARDISO for system SparseDirect when MKL is found" ON)
if(OPS_USE_PARDISO AND MKL_FOUND AND TARGET MKL::MKL)
  list(APPEND OPS_SPARSE_DIRECT_LIBRARIES MKL::MKL)
  list(APPEND OPS_SPARSE_DIRECT_DEFINITIONS _PARDISO)
  message(STATUS "SparseDirect: Intel oneMKL PARDISO enabled")
endif()

if(NOT OPS_SPARSE_DIRECT_DEFINITIONS)
  message(STATUS "SparseDirect: no Accelerate or PARDISO, system SparseDirect will use SuperLU")
endif()

#get_cmake_property(_variableNames VARIABLES)
#list (SORT _variableNames)
#foreach (_variableName ${_variableNames})
#  message(STATUS "${_variableName}=${${_variableName}}")
#endforeach()



add_library(OPS_Numerics INTERFACE)

target_link_libraries(OPS_Numerics INTERFACE
       ${ARPACK_LIBRARIES}
       ${CSPARSE_LIBRARIES}
       ${SUPERLU_LIBRARIES}
       ${UMFPACK_LIBRARIES}
       ${TETGEN_LIBRARIES}
       ${TRIANGLE_LIBRARIES}
       ${AMD_LIBRARIES}
       ${ITPACK_LIBRARIES}
       ${MUMPS_SEQ_LIBRARIES}
       ${LAPACK_LIBRARIES}
       ${EIGENAPI_LIBRARIES}
       ${OPS_SPARSE_DIRECT_LIBRARIES}
)

set(TCL_LIBRARIES ${TCL_LIBRARY})


#
# OpenSees OBJECT LIBRARIES
#

add_library(OPS_Matrix             OBJECT)
add_library(OPS_Actor              OBJECT)
add_library(OPS_ObjectBroker       OBJECT)
add_library(OPS_Handler            OBJECT)
add_library(OPS_Recorder           OBJECT)
add_library(OPS_Reliability        OBJECT)
add_library(OPS_Tagged             OBJECT)
add_library(OPS_Utilities          OBJECT)
add_library(OPS_ModelBuilder       OBJECT)
add_library(OPS_Domain             OBJECT)
add_library(OPS_SysOfEqn           OBJECT)
target_compile_definitions(OPS_SysOfEqn PRIVATE ${OPS_SPARSE_DIRECT_DEFINITIONS})
if(TARGET MKL::MKL AND "_PARDISO" IN_LIST OPS_SPARSE_DIRECT_DEFINITIONS)
  target_link_libraries(OPS_SysOfEqn PRIVATE MKL::MKL)   # mkl.h and MKL_INT definitions
endif()
add_library(OPS_SysOfEqnPython     OBJECT)
#add_library(OPS_SysOfEqnSP        OBJECT)
add_library(OPS_Analysis           OBJECT)
add_library(OPS_ConvergenceTest    OBJECT)
add_library(OPS_Thermal            OBJECT)
add_library(OPS_Element            OBJECT)
add_library(OPS_ElementFortran     OBJECT)
#add_library(OPS_ElementSP         OBJECT)
add_library(OPS_Material           OBJECT)
add_library(OPS_MaterialFortran    OBJECT)
add_library(OPS_Damage             OBJECT)
add_library(OPS_Database           OBJECT)
add_library(OPS_INTERPRETER        OBJECT)



#
# Optional Extensions
#

add_library(OPS_Paraview           OBJECT EXCLUDE_FROM_ALL)
add_library(OPS_Renderer           OBJECT EXCLUDE_FROM_ALL)
add_library(OPS_Graphics           OBJECT EXCLUDE_FROM_ALL)
add_library(OPS_Graphics_Default   OBJECT EXCLUDE_FROM_ALL)
add_library(OPS_Graphics_GL        OBJECT EXCLUDE_FROM_ALL)
add_library(OPS_PFEM               OBJECT EXCLUDE_FROM_ALL)

#
# Tcl Interpreter Library & special include and link directives
#

add_library(OPS_InterpTcl          STATIC)

target_compile_definitions(OPS_InterpTcl PUBLIC _TCL85)
if(NOT EXISTS "${CMAKE_BINARY_DIR}/conanbuildinfo.cmake")
  target_include_directories(OPS_InterpTcl PUBLIC ${TCL_INCLUDE_PATH})
  target_link_libraries(OPS_InterpTcl PRIVATE ${TCL_LIBRARIES})
endif()

#
# OpenSees G3 Library - a slimmed down OpenSees
#

add_library(G3)

target_link_libraries(G3
    coordTransformation
    damping
    OPS_Matrix
    OPS_Analysis
    OPS_ModelBuilder
    OPS_Domain
    OPS_ConvergenceTest
    OPS_Element
    OPS_Material
    OPS_Recorder
    OPS_Handler
    OPS_SysOfEqn
    OPS_Tagged
    OPS_Utilities
    graph
    OPS_Actor
    OPS_ObjectBroker
    OPS_Numerics
    OPS_INTERPRETER
)

#
# OpenSees Libray
#

add_library(OpenSeesLIB  EXCLUDE_FROM_ALL)

#
# For UMFPACK long int DLONG version -- Gustavo, Michael
#
target_compile_definitions(OpenSeesLIB PUBLIC _UMFPACK_DLONG)

target_link_libraries(OpenSeesLIB
    ${OPS_Extension_List}
    OPS_Actor
    OPS_Analysis
    OPS_ConvergenceTest
    OPS_Damage
    OPS_Database
    OPS_Domain
    graph
    OPS_Element
    OPS_ElementFortran
    OPS_Handler
    OPS_INTERPRETER
    OPS_Material
    OPS_MaterialFortran
    OPS_Material_YieldSurface
    OPS_Matrix
    OPS_ModelBuilder
    OPS_ObjectBroker
    OPS_PFEM
    OPS_Recorder
    coordTransformation
    damping
    OPS_Renderer
    OPS_Section_Repres
    OPS_Section_YieldSurface
    OPS_SysOfEqn
    OPS_Thermal
    OPS_OS_Specific_libs
    OPS_Tagged
    OPS_Utilities
)


# ########################################################################
#
# EXECUTABLES
#
# ########################################################################

# Adding EXCLUDE_FROM_ALL prevents these from being made by default.

#
# OpenSees Tcl Interpreter
#



add_executable(OpenSees EXCLUDE_FROM_ALL
  ${OPS_SRC_DIR}/tcl/tclAppInit.cpp
  ${OPS_SRC_DIR}/tcl/tclMain.cpp
  ${OPS_SRC_DIR}/tcl/commands.cpp
  ${OPS_SRC_DIR}/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp
)

if(TARGET TCL::TCL)
    # --- CONAN 2 LOGIC ---
    message(STATUS "Conan TCL found at: ${tcl_PACKAGE_FOLDER}")
    
    # In Conan 2, the library files are typically in the 'lib' subfolder of the package
    set(CONAN_TCL_LIB_DIR "${tcl_PACKAGE_FOLDER}/lib")

    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/lib/tcl8.6)
    
    add_custom_command(
        TARGET OpenSees POST_BUILD
        COMMENT "Copying init.tcl from Conan TCL to binary directory"
        COMMAND ${CMAKE_COMMAND} -E copy
        "${CONAN_TCL_LIB_DIR}/tcl8.6/init.tcl"
        "${CMAKE_CURRENT_BINARY_DIR}/lib/tcl8.6"
    )
    
    # Note: You don't usually need target_include_directories here 
    # because target_link_libraries(OpenSees PRIVATE TCL::TCL) handles it.

else()
    # --- SYSTEM / NON-CONAN LOGIC ---
    message(STATUS "Using System TCL")
    
    target_include_directories(OpenSees PUBLIC ${TCL_INCLUDE_PATH})

    file(COPY ${TCL_INCLUDE_PATH}/../lib/tcl8.6  # Adjust path based on your system layout
         DESTINATION ${PROJECT_BINARY_DIR}/lib/tcl8.6
         FILES_MATCHING PATTERN "*.tcl")
endif()


target_link_libraries(OpenSees
  OPS_InterpTcl
  coordTransformation
  OpenSeesLIB
  OPS_Reliability
  OPS_ReliabilityTcl
  OPS_Numerics
  OPS_Recorder
  ${CMAKE_DL_LIBS}
  HDF5::HDF5
  tcl::tcl
  ZLIB::ZLIB
  Eigen3::Eigen
)

# OPS_INTERPRETER may reference PythonEvaluator when _PYTHON3 is set; that object
# is only linked into OpenSeesPy (macOS extension modules resolve at load time).
if(CMAKE_SYSTEM_NAME STREQUAL "Darwin" AND Python_FOUND)
  set_target_properties(OpenSees PROPERTIES LINK_FLAGS "-undefined dynamic_lookup")
endif()


#
# OpenSeesSP Tcl Parallel Interpreter
#


if(OPS_BUILD_PARALLEL)

    add_executable(OpenSeesSP EXCLUDE_FROM_ALL
      ${OPS_SRC_DIR}/tcl/mpiMain.cpp
      ${OPS_SRC_DIR}/tcl/tclMain.cpp
      ${OPS_SRC_DIR}/tcl/commands.cpp
      ${OPS_SRC_DIR}/domain/domain/partitioned/PartitionedDomain.cpp
      ${OPS_SRC_DIR}/domain/domain/partitioned/PartitionedDomainEleIter.cpp
      ${OPS_SRC_DIR}/domain/domain/partitioned/PartitionedDomainSubIter.cpp
      ${OPS_SRC_DIR}/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp
      ${OPS_SRC_DIR}/actor/machineBroker/MPI_MachineBroker.cpp
      ${OPS_SRC_DIR}/system_of_eqn/linearSOE/diagonal/MPIDiagonalSOE.cpp
      ${OPS_SRC_DIR}/system_of_eqn/linearSOE/diagonal/MPIDiagonalSolver.cpp
      ${OPS_SRC_DIR}/system_of_eqn/linearSOE/mumps/MumpsSOE.cpp
      ${OPS_SRC_DIR}/system_of_eqn/linearSOE/mumps/MumpsSolver.cpp
      ${OPS_SRC_DIR}/system_of_eqn/linearSOE/mumps/MumpsParallelSOE.cpp
      ${OPS_SRC_DIR}/system_of_eqn/linearSOE/mumps/MumpsParallelSolver.cpp
      ${OPS_SRC_DIR}/system_of_eqn/linearSOE/sparseGEN/DistributedSuperLU.cpp
      ${OPS_SRC_DIR}/system_of_eqn/linearSOE/sparseGEN/DistributedSparseGenColLinSOE.cpp
      ${OPS_SRC_DIR}/system_of_eqn/linearSOE/sparseGEN/DistributedSparseGenRowLinSOE.cpp
      ${OPS_SRC_DIR}/domain/subdomain/ActorSubdomain.cpp
      ${OPS_SRC_DIR}/domain/subdomain/ShadowSubdomain.cpp
    )


    target_include_directories(OpenSeesSP PRIVATE ${MUMPS_INCLUDE_DIR} ${MPI_CXX_INCLUDE_DIRS})
    target_compile_options(OpenSeesSP PRIVATE ${MPI_CXX_COMPILE_FLAGS})

    if (DEFINED OPENMPI)
        target_compile_definitions(OpenSeesSP
        PUBLIC _PARALLEL_PROCESSING ${MUMPS_FLAG} _OPENMPI)
    else()
        target_compile_definitions(OpenSeesSP
        PUBLIC _PARALLEL_PROCESSING ${MUMPS_FLAG})
    endif()

    target_link_libraries(OpenSeesSP
       OPS_InterpTcl
       OpenSeesLIB
       OPS_Reliability
       OPS_ReliabilityTcl
       OPS_Recorder
       METIS
       SUPERLU_DIST
       OPS_Numerics
       ${MUMPS_LIBRARIES}
       ${CMAKE_DL_LIBS}
       HDF5::HDF5
       tcl::tcl
       ZLIB::ZLIB
       Eigen3::Eigen
       ${MPI_CXX_LIBRARIES}
       ${SCALAPACK_LIBRARIES}
       ${MPI_Fortran_LIBRARIES}
       ${MPI_CXX_LINK_FLAGS}
    )

endif()


#
# OpenSeesMP Tcl MPI Interpreter
#

if(OPS_BUILD_PARALLEL)

    add_executable(OpenSeesMP EXCLUDE_FROM_ALL
      ${OPS_SRC_DIR}/tcl/mpiParameterMain.cpp
      ${OPS_SRC_DIR}/tcl/tclMain.cpp
      ${OPS_SRC_DIR}/tcl/commands.cpp
      ${OPS_SRC_DIR}/domain/domain/partitioned/PartitionedDomain.cpp
      ${OPS_SRC_DIR}/domain/domain/partitioned/PartitionedDomainEleIter.cpp
      ${OPS_SRC_DIR}/domain/domain/partitioned/PartitionedDomainSubIter.cpp
      ${OPS_SRC_DIR}/actor/machineBroker/MPI_MachineBroker.cpp
      ${OPS_SRC_DIR}/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp
      ${OPS_SRC_DIR}/system_of_eqn/linearSOE/diagonal/MPIDiagonalSOE.cpp
      ${OPS_SRC_DIR}/system_of_eqn/linearSOE/diagonal/MPIDiagonalSolver.cpp
      ${OPS_SRC_DIR}/system_of_eqn/linearSOE/mumps/MumpsSOE.cpp
      ${OPS_SRC_DIR}/system_of_eqn/linearSOE/mumps/MumpsSolver.cpp
      ${OPS_SRC_DIR}/system_of_eqn/linearSOE/mumps/MumpsParallelSOE.cpp
      ${OPS_SRC_DIR}/system_of_eqn/linearSOE/mumps/MumpsParallelSolver.cpp
      ${OPS_SRC_DIR}/domain/subdomain/ActorSubdomain.cpp
      ${OPS_SRC_DIR}/domain/subdomain/ShadowSubdomain.cpp
    )

    target_include_directories(OpenSeesMP PRIVATE ${MUMPS_INCLUDE_DIR} ${MPI_CXX_INCLUDE_DIRS})

    target_compile_options(OpenSeesMP PRIVATE ${MPI_CXX_COMPILE_FLAGS})


    if (DEFINED OPENMPI)
        target_compile_definitions(OpenSeesMP
        PUBLIC _PARALLEL_INTERPRETERS ${MUMPS_FLAG} _OPENMPI)
    else()
        target_compile_definitions(OpenSeesMP
        PUBLIC _PARALLEL_INTERPRETERS ${MUMPS_FLAG})
    endif()

    target_link_libraries(OpenSeesMP
       OPS_InterpTcl
       OpenSeesLIB
       OPS_Reliability
       OPS_ReliabilityTcl
       OPS_Recorder
       METIS
       SUPERLU_DIST
       OPS_Numerics
       ${MUMPS_LIBRARIES}
       ${CMAKE_DL_LIBS}
       HDF5::HDF5
       tcl::tcl	
       ZLIB::ZLIB		
       Eigen3::Eigen
       ${MPI_CXX_LIBRARIES}
       ${SCALAPACK_LIBRARIES}
       ${MPI_Fortran_LIBRARIES}
       ${MPI_CXX_LINK_FLAGS}
    )

    # PETSc, for system Petsc in OpenSeesSP/MP: -DPETSC_DIR= (and -DPETSC_ARCH= if
    # PETSc was built in place, not installed with --prefix), e.g. at TACC after
    # module load petsc:  -DPETSC_DIR=$PETSC_DIR -DPETSC_ARCH=$PETSC_ARCH
    if(DEFINED PETSC_DIR)
      set(_petsc_pc "${PETSC_DIR}/${PETSC_ARCH}/lib/pkgconfig")
      if(NOT EXISTS "${_petsc_pc}/PETSc.pc" AND NOT EXISTS "${_petsc_pc}/petsc.pc")
        message(FATAL_ERROR "PETSC_DIR=${PETSC_DIR} PETSC_ARCH=${PETSC_ARCH}: no ${_petsc_pc}/PETSc.pc")
      endif()
      find_package(PkgConfig REQUIRED)
      set(ENV{PKG_CONFIG_PATH} "${_petsc_pc}:$ENV{PKG_CONFIG_PATH}")
      unset(__pkg_config_checked_PETSC CACHE)   # look again if PETSC_DIR changed
      pkg_search_module(PETSC REQUIRED IMPORTED_TARGET PETSc petsc)
      message(STATUS "PETSc ${PETSC_VERSION}: ${_petsc_pc}")
      foreach(_t OpenSeesSP OpenSeesMP)
        target_sources(${_t} PRIVATE
          ${OPS_SRC_DIR}/system_of_eqn/linearSOE/petsc/PetscSOE.cpp
          ${OPS_SRC_DIR}/system_of_eqn/linearSOE/petsc/PetscSolver.cpp)
        target_compile_definitions(${_t} PRIVATE _PETSC)
        if(EXISTS "${PETSC_DIR}/${PETSC_ARCH}/lib/libpetsc.a" AND NOT EXISTS "${PETSC_DIR}/${PETSC_ARCH}/lib/libpetsc${CMAKE_SHARED_LIBRARY_SUFFIX}")
          # static PETSc (makeMacDEPS.sh --petsc): also its own libraries (hypre, BLAS, ...)
          # "-framework X" (macOS) comes as two items: link the framework itself
          set(_petsc_libs "")
          set(_petsc_fw FALSE)
          foreach(_f ${PETSC_STATIC_LDFLAGS})
            if(_petsc_fw)
              find_library(PETSC_FW_${_f} ${_f})
              list(APPEND _petsc_libs ${PETSC_FW_${_f}})
              set(_petsc_fw FALSE)
            elseif(_f STREQUAL "-framework")
              set(_petsc_fw TRUE)
            else()
              list(APPEND _petsc_libs ${_f})
            endif()
          endforeach()
          target_include_directories(${_t} PRIVATE ${PETSC_STATIC_INCLUDE_DIRS})
          target_link_libraries(${_t} ${_petsc_libs})
        else()
          target_link_libraries(${_t} PkgConfig::PETSC)
        endif()
      endforeach()
    endif()

endif()


#
# OpenSeesPy Module
#

add_library(OpenSeesPy SHARED EXCLUDE_FROM_ALL
    ${OPS_SRC_DIR}/interpreter/PythonModule.cpp
    ${OPS_SRC_DIR}/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp
)

set_target_properties(OpenSeesPy PROPERTIES PREFIX "")

target_include_directories(OpenSeesPy PUBLIC ${Python_INCLUDE_DIRS})

target_link_libraries(OpenSeesPy
   OpenSeesLIB
   OPS_SysOfEqnPython   
   OPS_Reliability
   OPS_Recorder
   OPS_Numerics
   HDF5::HDF5	
   ZLIB::ZLIB	
   Eigen3::Eigen	
)
if (OPS_PYTHON_STABLE_ABI)
  # links python3.lib on Windows; no libpython on Linux/macOS (symbols come from the
  # interpreter that loads the module; macOS gets -undefined dynamic_lookup)
  target_link_libraries(OpenSeesPy Python::SABIModule)
else()
  target_link_libraries(OpenSeesPy ${Python_LIBRARIES})
endif()

# sequential MUMPS headers and _MUMPS for the code calling it (libraries come via OPS_Numerics)
if(OPS_MUMPS_SEQ)
  foreach(_target OPS_SysOfEqn OPS_PFEM OPS_INTERPRETER OPS_InterpTcl)
    target_link_libraries(${_target} PRIVATE OPS_MumpsSeq)
  endforeach()
  target_link_libraries(OpenSees OPS_MumpsSeq)
  target_link_libraries(OpenSeesPy OPS_MumpsSeq)
endif()


#
# INSTALL
#

install (TARGETS OpenSees DESTINATION bin)
if (TCL_INIT_FILE)
   install(FILES "${TCL_INIT_FILE}"
       DESTINATION library
   )
endif()

# python module must be named opensees.pyd on Windows, opensees.so elsewhere
if (WIN32)
  set(OPS_PYTHON_MODULE_NAME opensees.pyd)
else()
  set(OPS_PYTHON_MODULE_NAME opensees.so)
endif()
install(PROGRAMS $<TARGET_FILE:OpenSeesPy>
        DESTINATION bin
        RENAME ${OPS_PYTHON_MODULE_NAME})

if (OPS_BUILD_PARALLEL)
    install(TARGETS OpenSeesSP DESTINATION bin OPTIONAL)
    install(TARGETS OpenSeesMP DESTINATION bin OPTIONAL)
endif()


# Set selected executable to be built by default
set_target_properties(${OPS_FINAL_TARGET} PROPERTIES EXCLUDE_FROM_ALL OFF)

# Add sources to targets
add_subdirectory(${OPS_SRC_DIR})

# METIS 5 (-DMETIS_DIR, above) for the partitioner (graph/partitioner/MetisWrapper.cpp)
if(DEFINED OPS_METIS5_INCLUDE_DIR)
  target_compile_definitions(graph PRIVATE _USE_METIS_5p1)
  target_include_directories(graph BEFORE PRIVATE "${OPS_METIS5_INCLUDE_DIR}")
endif()

include(CTest)
if(BUILD_TESTING)
  add_subdirectory(${PROJECT_SOURCE_DIR}/tests)
endif()




#==============================================================================
#                            Configure targets
#
#==============================================================================

#target_link_libraries(OPS_Numerics     INTERFACE ${OPS_Numlib_List})
#message("Numlibs: ${OPS_Numlib_List}")
#target_link_libraries(OPS_Element      PRIVATE ${OPS_Element_List})
#target_link_libraries(OPS_ObjectBroker PRIVATE ${OPS_Element_List})
#target_link_libraries(OPS_InterpTcl    PRIVATE ${OPS_Element_List})



#==============================================================================
#                            Apply Options
#
#==============================================================================
#----------------------------
# FMK
#----------------------------
if(FMK)
    add_compile_definitions(
        _HAVE_Damage2p
        _HAVE_PSUMAT
        _HAVE_PML
        _FILIP_LHNMYS
    )
endif()

#----------------------------
# Extensions
#----------------------------
message("OPS >>> Configuring OpenSees extensions")
foreach(extension IN LISTS OPS_SysOfEqn_List OPS_Element_List OPS_Extension_List)
    string(TOUPPER "${extension}" ext_flag)
    string(REGEX REPLACE "^OPS_" "OPSDEF_" ext_flag "${ext_flag}")
    add_compile_definitions(${ext_flag})
endforeach()
foreach(extension IN LISTS OPS_Exclude_List)
    string(TOUPPER "${extension}" ext_flag)
    string(REGEX REPLACE "^OPS_" "OPS_EXCLUDE_" ext_flag "${ext_flag}")
    message("    Adding macro definition '${ext_flag}'")
    add_compile_definitions(${ext_flag})
endforeach()


# Renderer
#----------------------------
if (${OPS_Use_Graphics_Option} STREQUAL "Base")
  target_link_libraries(${OPS_FINAL_TARGET} OPS_Graphics_Default OPS_Graphics)

elseif (${OPS_Use_Graphics_Option} STREQUAL "OpenGL")
  message("OPS >>> Including OpenGL graphics option")
  set_source_files_properties(
      "${OPS_SRC_DIR}/recorder/AlgorithmIncrements.cpp"
      "${OPS_SRC_DIR}/recorder/FilePlotter.cpp"
      "${OPS_SRC_DIR}/renderer/main.cpp"
      "${OPS_SRC_DIR}/renderer/OpenGlDevice.cpp"
      "${OPS_SRC_DIR}/renderer/OpenGlRenderer.cpp"
      "${OPS_SRC_DIR}/tcl/TclFeViewer.cpp"
      "${OPS_SRC_DIR}/tcl/TclVideoPlayer.cpp"

    PROPERTIES COMPILE_DEFINITIONS _AGL
  )
  target_link_libraries(${OPS_FINAL_TARGET} OPS_Graphics_GL OPS_Graphics)
else()
  add_compile_definitions(_NOGRAPHICS)
endif()


# Reliability
#----------------------------
#if ("OPS_Reliability" IN_LIST OPS_Extension_List)
    add_compile_definitions(_RELIABILITY)
    #target_link_libraries(${OPS_FINAL_TARGET} OPS_Reliability)
#endif()


#----------------------------
# HDF5
#----------------------------

if(HDF5_FOUND)
   include_directories(${HDF5_INCLUDE_DIR})
   set(_hdf5_libs hdf5 hdf5_cpp)
   if (HDF5_VERSION VERSION_GREATER_EQUAL 1.12.0)
         add_compile_definitions(_H5DRM)
         add_compile_definitions(_HDF5)
         message(STATUS "OPS >>> Have HDF5 and VERSION >= 1.12.0")
   endif()
else()
   message(STATUS "OPS >>> Could not find HDF5")
endif()

#----------------------------
# Eigen3
#----------------------------
if(Eigen3_FOUND)
   include_directories(${Eigen3_INCLUDE_DIR})
   add_compile_definitions(_EIGEN3)
else()
   message(STATUS "OPS >>> Could not find Eigen3")
endif()

if (OPS_Use_Dev_Directories)
  add_subdirectory("${PROJECT_SOURCE_DIR}/DEVELOPER/")
endif()
