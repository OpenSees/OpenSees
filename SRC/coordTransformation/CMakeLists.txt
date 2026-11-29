#==============================================================================
# 
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================
add_library(coordTransformation "")

target_sources(coordTransformation
    PRIVATE
    CrdTransf.cpp
    LinearCrdTransf2d.cpp
    LinearCrdTransf3d.cpp
    PDeltaCrdTransf2d.cpp
    PDeltaCrdTransf3d.cpp
    CorotCrdTransf2d.cpp
    CorotCrdTransf3d.cpp
    CorotCrdTransfWarping2d.cpp
    CorotCrdTransfWarping3d.cpp    
    Corot3DBattini.cpp
    XaraWrapperCrdTransf.cpp
    PUBLIC
    CrdTransf.h
    LinearCrdTransf2d.h
    LinearCrdTransf3d.h
    PDeltaCrdTransf2d.h
    PDeltaCrdTransf3d.h
    CorotCrdTransf2d.h
    CorotCrdTransf3d.h
    CorotCrdTransfWarping2d.h
    CorotCrdTransfWarping3d.h        
    Corot3DBattini.h
    XaraWrapperCrdTransf.h
)

target_include_directories(coordTransformation PUBLIC ${CMAKE_CURRENT_LIST_DIR})

# xara frame transformations (./Frame) used by XaraWrapperCrdTransf include
# <Logging.h>; use the stub in ./compat, ahead of the global include path
# (which contains SRC/runtime/logging/Logging.h, see compat/Logging.h)
target_include_directories(coordTransformation BEFORE PRIVATE
    ${CMAKE_CURRENT_LIST_DIR}/compat
    ${CMAKE_CURRENT_LIST_DIR}/Frame
)
