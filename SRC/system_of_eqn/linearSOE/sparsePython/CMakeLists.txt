target_sources(OPS_SysOfEqnPython
  PRIVATE
    SparsePythonCompressedLinSOE.cpp
    SparsePythonCompressedLinSolver.cpp
    SparsePythonCOOLinSOE.cpp
    SparsePythonCOOLinSolver.cpp
    SparsePythonFactory.cpp
    SparsePythonCommon.cpp
  PUBLIC
    SparsePythonCompressedLinSOE.h
    SparsePythonCompressedLinSolver.h
    SparsePythonCOOLinSOE.h
    SparsePythonCOOLinSolver.h
    SparsePythonCommon.h
    SparsePythonFactory.h
)

if (OPS_PYTHON_STABLE_ABI)
  # stable ABI: don't link a specific libpython (see top-level CMakeLists.txt)
  target_link_libraries(OPS_SysOfEqnPython PRIVATE Python::SABIModule)
else()
  find_package(Python3 COMPONENTS Development REQUIRED)
  target_link_libraries(OPS_SysOfEqnPython PRIVATE Python3::Python)
endif()

