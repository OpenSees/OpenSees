#==============================================================================
# 
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================
#add_library(matrix OBJECT)

target_sources(OPS_Matrix
    PRIVATE
      Matrix.cpp
      Vector.cpp
      ID.cpp
      # small-matrix inverses used by MatrixND::invert (xara routines)
      routines/invGL2.c
      routines/invGL3.c
      routines/invGL4.c
      routines/invGL5.c
      routines/invGL6.c
    PUBLIC
      Matrix.h
      Vector.h
      ID.h
)


target_include_directories(OPS_Matrix PUBLIC ${CMAKE_CURRENT_LIST_DIR})
