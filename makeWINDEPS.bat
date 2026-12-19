@echo off
REM
REM Build the solver libraries OpenSees uses on Windows: MUMPS, sequential and,
REM if Intel MPI is available, parallel, each in its own folder.
REM
REM Usage: makeWINDEPS.bat [--deps-dir <dir>] [--ref <tag>] [--jobs <n>]
REM                        [--no-parallel] [--force]
REM
REM   --deps-dir    where sources, builds and installs go. Default: build_deps
REM   --ref         mumps-superbuild git tag or commit. Default: v5.9.2.1
REM   --jobs        parallel compile jobs. Default: number of cores.
REM   --no-parallel only build the sequential MUMPS, even if MPI is found.
REM   --force       rebuild MUMPS even if it is already installed.
REM
REM Result:
REM   <deps-dir>\mumps-seq\install  sequential MUMPS (no MPI) for OpenSees, OpenSeesPy
REM                                 -^> cmake -DMUMPS_SEQ_DIR=
REM   <deps-dir>\mumps-par\install  parallel MUMPS (Intel MPI) for OpenSeesSP, OpenSeesMP
REM                                 -^> cmake -DMUMPS_DIR=     (only if MPI found)
REM   <deps-dir>\src\amgcl         AMGCL headers (release 1.5.1) for system AMG -^> cmake -DAMGCL_DIR=
REM   <deps-dir>\deps.bat           sets MUMPS_SEQ_DIR, MUMPS_PAR_DIR and AMGCL_DIR; makeWIN.bat calls it
REM
REM MUMPS comes from https://github.com/scivision/mumps-superbuild, which downloads
REM the MUMPS source (CeCILL-C licence) and, for the sequential build, METIS 5.
REM BLAS/LAPACK (and ScaLAPACK for the parallel build) is MKL, as for OpenSees.
REM
REM Requires: as makeWIN.bat - Visual Studio (C++), Intel oneAPI Base & HPC toolkits
REM   (MKL, MPI, ifx), git, cmake, ninja. Run from a Command Prompt (not PowerShell).

setlocal EnableDelayedExpansion

REM always run from the OpenSees source folder (where this script lives)
cd /d "%~dp0"
set "SRC_DIR=%CD%"

set "DEPS_DIR=%SRC_DIR%\build_deps"
set "SUPERBUILD_REF=v5.9.2.1"
set "SUPERBUILD_URL=https://github.com/scivision/mumps-superbuild.git"
set "JOBS=%NUMBER_OF_PROCESSORS%"
set "BUILD_PARALLEL=1"
set "FORCE=0"

:parse
if "%~1"=="" goto endparse
if /i "%~1"=="--deps-dir" (
    set "DEPS_DIR=%~f2"
    shift & shift & goto parse
)
if /i "%~1"=="--ref" (
    set "SUPERBUILD_REF=%~2"
    shift & shift & goto parse
)
if /i "%~1"=="--jobs" (
    set "JOBS=%~2"
    shift & shift & goto parse
)
if /i "%~1"=="--no-parallel" (
    set "BUILD_PARALLEL=0"
    shift & goto parse
)
if /i "%~1"=="--force" (
    set "FORCE=1"
    shift & goto parse
)
if /i "%~1"=="-h" goto usage
if /i "%~1"=="--help" goto usage
echo Unknown argument: %~1
goto usage
:endparse

REM set up the oneAPI (and Visual Studio) environment, once per Command Prompt
if not defined SETVARS_COMPLETED (
    if not defined ONEAPI_ROOT set "ONEAPI_ROOT=%ProgramFiles(x86)%\Intel\oneAPI"
    call "!ONEAPI_ROOT!\setvars.bat" intel64
    if errorlevel 1 ( echo FAIL: oneAPI setvars.bat failed & exit /b 1 )
)

REM check tools
where git   >nul 2>&1 || ( echo FAIL: git not found & exit /b 1 )
where cmake >nul 2>&1 || ( echo FAIL: cmake not found & exit /b 1 )
where ninja >nul 2>&1 || ( echo FAIL: ninja not found - install VS "C++ CMake tools for Windows" & exit /b 1 )
where ifx   >nul 2>&1 || ( echo FAIL: Intel Fortran compiler ifx not found & exit /b 1 )
where cl    >nul 2>&1 || ( echo FAIL: Visual Studio cl not found & exit /b 1 )
if not defined MKLROOT ( echo FAIL: MKLROOT not set - is the oneAPI MKL installed? & exit /b 1 )

REM MPI for the parallel build: Intel MPI from the oneAPI HPC toolkit
set "MPI_OK=0"
if "%BUILD_PARALLEL%"=="1" (
    where mpiexec >nul 2>&1
    if not errorlevel 1 if defined I_MPI_ROOT set "MPI_OK=1"
    if "!MPI_OK!"=="0" echo Intel MPI not found: building sequential MUMPS only
)

if not exist "%DEPS_DIR%" mkdir "%DEPS_DIR%"
if errorlevel 1 ( echo FAIL: cannot create %DEPS_DIR% & exit /b 1 )
set "SB_SRC=%DEPS_DIR%\src\mumps-superbuild"

set "PAR_TEXT=no"
if "%MPI_OK%"=="1" set "PAR_TEXT=yes"
echo OpenSees deps: deps=%DEPS_DIR% mumps-superbuild=%SUPERBUILD_REF%
echo                jobs=%JOBS% parallel=%PAR_TEXT%

REM
REM get mumps-superbuild
REM

if not exist "%SB_SRC%\.git" (
    git clone --quiet "%SUPERBUILD_URL%" "%SB_SRC%"
    if errorlevel 1 ( echo FAIL: git clone of mumps-superbuild failed & exit /b 1 )
)
pushd "%SB_SRC%"
git fetch --quiet --tags origin
git checkout --quiet "%SUPERBUILD_REF%"
if errorlevel 1 ( popd & echo FAIL: cannot check out mumps-superbuild %SUPERBUILD_REF% & exit /b 1 )
popd

REM
REM AMGCL (header only, MIT licence) for system AMG: the release tag, cloned once
REM

set "AMGCL_REF=1.5.1"
set "AMGCL_DIR=%DEPS_DIR%\src\amgcl"
set "AMGCL_HAVE="
if exist "%AMGCL_DIR%\.opensees_ref" set /p AMGCL_HAVE=<"%AMGCL_DIR%\.opensees_ref"
if not "%AMGCL_HAVE%"=="%AMGCL_REF%" (
    if exist "%AMGCL_DIR%" rmdir /s /q "%AMGCL_DIR%"
    git -c advice.detachedHead=false clone --quiet --depth 1 --branch %AMGCL_REF% https://github.com/ddemidov/amgcl.git "%AMGCL_DIR%"
    if exist "%AMGCL_DIR%\amgcl\amg.hpp" (
        >"%AMGCL_DIR%\.opensees_ref" echo %AMGCL_REF%
    ) else (
        echo WARNING could not get AMGCL %AMGCL_REF%: system AMG will not be built
        set "AMGCL_DIR="
    )
)

REM options common to both builds. Static libraries and the static C runtime
REM (/MT) to match OpenSees (conan compiler.runtime=static); MKL lp64 sequential.
REM _mumps_cecill: mumps-superbuild sets this licence label for CMake >= 4.3 only
REM but uses it from CMake 4.1, which then fails to configure; harmless otherwise
set "COMMON_OPTS=-G Ninja -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=off"
set "COMMON_OPTS=%COMMON_OPTS% -DCMAKE_C_COMPILER=cl -DCMAKE_CXX_COMPILER=cl -DCMAKE_Fortran_COMPILER=ifx"
set "COMMON_OPTS=%COMMON_OPTS% -DCMAKE_MSVC_RUNTIME_LIBRARY=MultiThreaded"
set "COMMON_OPTS=%COMMON_OPTS% -DMUMPS_BUILD_SINGLE=off -DMUMPS_BUILD_DOUBLE=on -DMUMPS_BUILD_TESTING=off"
set "COMMON_OPTS=%COMMON_OPTS% -DMUMPS_openmp=off -DMUMPS_pord=on"
set "COMMON_OPTS=%COMMON_OPTS% -DLAPACK_VENDOR=MKL -DMUMPS_find_static=on"
REM the superbuild's LAPACK version probe links $<LINK_ONLY:MKL::MKL>, a target
REM try_run cannot see, so the configure fails on Windows; the version is not needed
set "COMMON_OPTS=%COMMON_OPTS% -DLAPACK_DETERMINE_LIBRARY_VERSION=off"
set "COMMON_OPTS=%COMMON_OPTS% "-D_mumps_cecill=SPDX_LICENSE;CECILL-C""

REM
REM sequential MUMPS: no MPI (libseq stubs), METIS 5 + PORD orderings
REM

set "EXTRA_OPTS=-DMUMPS_parallel=off -DMUMPS_metis=on"
call :build_mumps mumps-seq
if errorlevel 1 exit /b 1
set "MUMPS_SEQ_DIR=%DEPS_DIR%\mumps-seq\install"
if not exist "%MUMPS_SEQ_DIR%\include\mumps_seq\mpi.h" (
    echo FAIL: mumps-seq: %MUMPS_SEQ_DIR% is not a sequential install, no include\mumps_seq\mpi.h
    exit /b 1
)

REM
REM parallel MUMPS: Intel MPI + MKL ScaLAPACK. METIS off: OpenSeesSP/MP link
REM OpenSees' METIS 4, whose functions have the same names as METIS 5.
REM

set "MUMPS_PAR_DIR="
if "%MPI_OK%"=="1" (
    set "EXTRA_OPTS=-DMUMPS_parallel=on -DMUMPS_scalapack=on -DMUMPS_metis=off -DMUMPS_parmetis=off"
    call :build_mumps mumps-par
    if errorlevel 1 exit /b 1
    set "MUMPS_PAR_DIR=%DEPS_DIR%\mumps-par\install"
)

REM
REM record the results for makeWIN.bat
REM

(
    echo @REM written by makeWINDEPS.bat, called by makeWIN.bat
    echo set "MUMPS_SEQ_DIR=%MUMPS_SEQ_DIR%"
    echo set "MUMPS_PAR_DIR=%MUMPS_PAR_DIR%"
    echo set "AMGCL_DIR=%AMGCL_DIR%"
) > "%DEPS_DIR%\deps.bat"

echo Done. MUMPS_SEQ_DIR=%MUMPS_SEQ_DIR%
if defined MUMPS_PAR_DIR echo       MUMPS_PAR_DIR=%MUMPS_PAR_DIR%
echo       (also in %DEPS_DIR%\deps.bat)
exit /b 0

REM
REM :build_mumps <name>   (cmake options in COMMON_OPTS and EXTRA_OPTS)
REM   configures, builds and installs MUMPS into %DEPS_DIR%\<name>\install
REM

:build_mumps
set "NAME=%~1"
set "BLD=%DEPS_DIR%\%NAME%\build"
set "INST=%DEPS_DIR%\%NAME%\install"
set "LOG=%DEPS_DIR%\%NAME%.log"

REM what an install was built with; a change rebuilds it
set "STAMP=superbuild=%SUPERBUILD_REF% %EXTRA_OPTS%"
set "OLD_STAMP="
if exist "%INST%\opensees_deps.txt" set /p OLD_STAMP=<"%INST%\opensees_deps.txt"
if "%FORCE%"=="0" if exist "%INST%\include\dmumps_c.h" if exist "%INST%\lib\dmumps.lib" (
    if "!OLD_STAMP!"=="!STAMP!" (
        echo %NAME%: already installed in %INST% ^(use --force to rebuild^)
        exit /b 0
    )
)
if exist "%BLD%"  rd /s /q "%BLD%"
if exist "%INST%" rd /s /q "%INST%"

echo %NAME%: configuring
cmake -S "%SB_SRC%" -B "%BLD%" -DCMAKE_INSTALL_PREFIX="%INST%" %COMMON_OPTS% %EXTRA_OPTS% > "%LOG%" 2>&1
if errorlevel 1 ( echo FAIL: %NAME%: configure failed, see %LOG% & exit /b 1 )
echo %NAME%: building
cmake --build "%BLD%" --parallel %JOBS% >> "%LOG%" 2>&1
if errorlevel 1 ( echo FAIL: %NAME%: build failed, see %LOG% & exit /b 1 )
cmake --install "%BLD%" >> "%LOG%" 2>&1
if errorlevel 1 ( echo FAIL: %NAME%: install failed, see %LOG% & exit /b 1 )
> "%INST%\opensees_deps.txt" echo !STAMP!
echo %NAME%: installed in %INST%
exit /b 0

:usage
echo Usage: makeWINDEPS.bat [--deps-dir ^<dir^>] [--ref ^<tag^>] [--jobs ^<n^>] [--no-parallel] [--force]
echo.
echo   --deps-dir    where sources, builds and installs go. Default: build_deps
echo   --ref         mumps-superbuild git tag or commit. Default: v5.9.2.1
echo   --jobs        parallel compile jobs. Default: number of cores.
echo   --no-parallel only build the sequential MUMPS, even if MPI is found.
echo   --force       rebuild MUMPS even if it is already installed.
exit /b 1
