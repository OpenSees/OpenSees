#==============================================================================
# 
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================

target_sources(OPS_SysOfEqn
    PRIVATE
        SparseDirectSolver.cpp
        AccelerateSparseBackend.cpp
        PardisoSparseBackend.cpp
        MumpsSparseBackend.cpp
    PUBLIC
        SparseDirectSolver.h
        SparseDirectBackend.h
)

target_include_directories(OPS_SysOfEqn PUBLIC ${CMAKE_CURRENT_LIST_DIR})
