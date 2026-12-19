#==============================================================================
# 
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================

# system AMG: needs the AMGCL headers (header only, MIT licence,
# https://github.com/ddemidov/amgcl), downloaded by makeMacDEPS.sh,
# makeUbuntuDEPS.sh and makeWINDEPS.bat:  -DAMGCL_DIR=<folder with amgcl/amg.hpp>
# Without it, system AMG reports that it is not in the build.
target_sources(OPS_SysOfEqn
    PRIVATE
        AMGSolver.cpp
    PUBLIC
        AMGSolver.h
)

target_include_directories(OPS_SysOfEqn PUBLIC ${CMAKE_CURRENT_LIST_DIR})

if(DEFINED AMGCL_DIR AND EXISTS "${AMGCL_DIR}/amgcl/amg.hpp")
  target_include_directories(OPS_SysOfEqn PRIVATE "${AMGCL_DIR}")
  # not _AMGCL, which turns on the PFEM code for OTHER/AMGCL
  target_compile_definitions(OPS_SysOfEqn PRIVATE _AMGCL_SOLVER AMGCL_NO_BOOST)
  # threads (OpenMP) in AMGCL. macOS: Apple clang
  # needs libomp (brew install libomp; makeMac.sh passes -DOpenMP_ROOT).
  # Off by default on Windows: MSVC OpenMP needs vcomp140.dll at run time
  if(WIN32)
    option(AMG_OPENMP "system AMG: use OpenMP threads" OFF)
  else()
    option(AMG_OPENMP "system AMG: use OpenMP threads" ON)
  endif()
  if(AMG_OPENMP)
    find_package(OpenMP COMPONENTS CXX)
  endif()
  if(AMG_OPENMP AND OpenMP_CXX_FOUND)
    target_link_libraries(OPS_SysOfEqn PRIVATE OpenMP::OpenMP_CXX)
    message(STATUS "system AMG: AMGCL ${AMGCL_DIR}, OpenMP ${OpenMP_CXX_VERSION}")
  else()
    message(STATUS "system AMG: AMGCL ${AMGCL_DIR}, no OpenMP (one thread)")
  endif()
else()
  if(DEFINED AMGCL_DIR)
    message(WARNING "AMGCL_DIR=${AMGCL_DIR} has no amgcl/amg.hpp: system AMG not built")
  else()
    message(STATUS "system AMG: not built (no -DAMGCL_DIR)")
  endif()
endif()
