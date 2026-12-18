#==============================================================================
# 
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================

# sequential MUMPS (-DMUMPS_SEQ_DIR) for OpenSees and OpenSeesPy; the MPI builds
# OpenSeesSP/MP compile these files themselves against the parallel MUMPS

if(OPS_MUMPS_SEQ)
  target_sources(OPS_SysOfEqn
      PRIVATE
          MumpsSOE.cpp
          MumpsSolver.cpp
      PUBLIC
          MumpsSOE.h
          MumpsSolver.h
  )
endif()

target_include_directories(OPS_SysOfEqn PUBLIC ${CMAKE_CURRENT_LIST_DIR})
