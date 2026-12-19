@echo off
REM
REM Build OpenSees, OpenSeesPy (and OpenSeesSP/OpenSeesMP if MUMPS given) on Windows.
REM
REM Usage: makeWIN.bat [--mumps <mumps dir>] [--no-deps] [--prefix <install dir>]
REM                    [--jobs <n>] [--no-clean]
REM
REM By default runs makeWINDEPS.bat first, which builds a sequential MUMPS and, if
REM Intel MPI is found, a parallel one. OpenSees & OpenSeesPy use the sequential
REM MUMPS (no MPI needed to run them); OpenSeesSP & OpenSeesMP use the parallel
REM MUMPS and are built in a second build folder, build_mpi.
REM
REM Requires: Visual Studio (Desktop development with C++), Intel oneAPI Base &
REM   HPC toolkits (MKL, MPI, ifx), Python, and conan >= 2 (pip install conan).
REM Run from a Command Prompt (not PowerShell).

setlocal EnableDelayedExpansion

REM always run from the OpenSees source folder (where this script lives)
cd /d "%~dp0"

set "BUILD_DIR=build"
set "OUTPUT_DIR=%USERPROFILE%\bin\OpenSeesLatest"
set "MUMPS_DIR="
set "MUMPS_SEQ_DIR="
set "AMGCL_DIR="
set "SUPERLU_DIR="
set "METIS_DIR="
set "SUPERLU_DIST_DIR="
set "DEPS=1"
set "JOBS=%NUMBER_OF_PROCESSORS%"
set "CLEAN=1"

:parse
if "%~1"=="" goto endparse
if /i "%~1"=="--mumps" (
    if not exist "%~2\" ( echo FAIL: MUMPS folder "%~2" does not exist & exit /b 1 )
    set "MUMPS_DIR=%~f2"
    shift & shift & goto parse
)
if /i "%~1"=="--no-deps" (
    set "DEPS=0"
    shift & goto parse
)
if /i "%~1"=="--prefix" (
    set "OUTPUT_DIR=%~f2"
    shift & shift & goto parse
)
if /i "%~1"=="--jobs" (
    set "JOBS=%~2"
    shift & shift & goto parse
)
if /i "%~1"=="--no-clean" (
    set "CLEAN=0"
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
where conan >nul 2>&1 || ( echo FAIL: conan not found - pip install conan & exit /b 1 )
where cmake >nul 2>&1 || ( echo FAIL: cmake not found & exit /b 1 )
where ninja >nul 2>&1 || ( echo FAIL: ninja not found - install VS "C++ CMake tools for Windows" & exit /b 1 )
where ifx   >nul 2>&1 || ( echo FAIL: Intel Fortran compiler ifx not found & exit /b 1 )

REM some conan recipes (tcl, hdf5) have cmake_minimum_required < 3.5, which CMake 4 rejects
set "CMAKE_ARGS=-DCMAKE_POLICY_VERSION_MINIMUM=3.5"

call conan profile detect --exist-ok
if errorlevel 1 ( echo FAIL: conan profile detect failed & exit /b 1 )

REM
REM solver libraries: sequential MUMPS and, if MPI found, parallel MUMPS
REM

if "%DEPS%"=="1" (
    call makeWINDEPS.bat --jobs %JOBS%
    if errorlevel 1 ( echo FAIL: makeWINDEPS.bat failed. & exit /b 1 )
    set "MUMPS_PAR_DIR="
    call build_deps\deps.bat
    if errorlevel 1 ( echo FAIL: no build_deps\deps.bat from makeWINDEPS.bat & exit /b 1 )
    REM an explicit --mumps wins over the parallel MUMPS built by makeWINDEPS.bat
    if not defined MUMPS_DIR set "MUMPS_DIR=!MUMPS_PAR_DIR!"
)

REM OpenSeesSP/MP share OpenSees' object libraries, so with the sequential MUMPS
REM they get their own build folder
set "MPI_BUILD_DIR="
if defined MUMPS_SEQ_DIR if defined MUMPS_DIR set "MPI_BUILD_DIR=%BUILD_DIR%_mpi"

echo OpenSees build: build=%BUILD_DIR% %MPI_BUILD_DIR% install=%OUTPUT_DIR% jobs=%JOBS%
echo                 mumps sequential=%MUMPS_SEQ_DIR% parallel=%MUMPS_DIR%

if "%CLEAN%"=="1" (
    echo Cleaning up old build directory...
    if exist "%BUILD_DIR%" rd /s /q "%BUILD_DIR%"
    if exist "%BUILD_DIR%_mpi" rd /s /q "%BUILD_DIR%_mpi"
)

REM
REM run conan to install dependencies (into build\Release via cmake_layout)
REM

call conan install . -s arch=x86_64 -s build_type=Release -s compiler.runtime=static --build=missing -c tools.cmake.cmaketoolchain:generator=Ninja
if errorlevel 1 ( echo FAIL: Conan install failed. & exit /b 1 )

REM
REM run cmake to generate build files, then build & finally install
REM

set "CMAKE_OPTS=-DCMAKE_BUILD_TYPE=Release -DCMAKE_Fortran_COMPILER=ifx"
set "CMAKE_OPTS=%CMAKE_OPTS% -DBLA_STATIC=ON -DMKL_LINK=static -DMKL_INTERFACE_FULL=intel_lp64"
set "CMAKE_OPTS=%CMAKE_OPTS% -DCMAKE_NINJA_FORCE_RESPONSE_FILE=ON"
set "CMAKE_OPTS=%CMAKE_OPTS% -DCMAKE_C_USE_RESPONSE_FILE_FOR_OBJECTS=ON -DCMAKE_CXX_USE_RESPONSE_FILE_FOR_OBJECTS=ON"
set "CMAKE_OPTS=%CMAKE_OPTS% -DCMAKE_TOOLCHAIN_FILE="%CD%\%BUILD_DIR%\Release\generators\conan_toolchain.cmake""
REM system AMG (AMGCL headers from makeWINDEPS.bat)
if defined AMGCL_DIR set "CMAKE_OPTS=%CMAKE_OPTS% -DAMGCL_DIR="%AMGCL_DIR%""
if defined SUPERLU_DIR set "CMAKE_OPTS=%CMAKE_OPTS% -DSUPERLU_DIR="%SUPERLU_DIR%""
if defined METIS_DIR set "CMAKE_OPTS=%CMAKE_OPTS% -DMETIS_DIR="%METIS_DIR%""
if defined SUPERLU_DIST_DIR set "CMAKE_OPTS=%CMAKE_OPTS% -DSUPERLU_DIST_DIR="%SUPERLU_DIST_DIR%""

set "MAIN_OPTS=%CMAKE_OPTS%"
if defined MUMPS_SEQ_DIR (
    set "MAIN_OPTS=%CMAKE_OPTS% -DMUMPS_SEQ_DIR="%MUMPS_SEQ_DIR%""
) else if defined MUMPS_DIR (
    REM as before: OpenSeesSP/MP in this build folder
    set "MAIN_OPTS=%CMAKE_OPTS% -DMUMPS_DIR="%MUMPS_DIR%""
)

cmake -S . -B %BUILD_DIR%\Release -G Ninja %MAIN_OPTS%
if errorlevel 1 ( echo FAIL: CMake configure failed. & exit /b 1 )

REM OpenSees is EXCLUDE_FROM_ALL in CMakeLists.txt, so it must be named as a target
cmake --build %BUILD_DIR%\Release --target OpenSees --parallel %JOBS%
if errorlevel 1 ( echo FAIL: OpenSees build failed. & exit /b 1 )

cmake --build %BUILD_DIR%\Release --target OpenSeesPy --parallel %JOBS%
if errorlevel 1 ( echo FAIL: OpenSeesPy build failed. & exit /b 1 )

REM OpenSeesSP & OpenSeesMP are only defined when MPI and MUMPS are available
if defined MUMPS_DIR if not defined MPI_BUILD_DIR (
    cmake --build %BUILD_DIR%\Release --target OpenSeesSP OpenSeesMP --parallel %JOBS%
    if errorlevel 1 ( echo FAIL: OpenSeesSP/OpenSeesMP build failed. & exit /b 1 )
)

cmake --install %BUILD_DIR%\Release --prefix "%OUTPUT_DIR%"
if errorlevel 1 ( echo FAIL: CMake install failed. & exit /b 1 )

REM OpenSeesSP & OpenSeesMP with the parallel MUMPS, in their own build folder
REM (same conan toolchain as the main build)
if defined MPI_BUILD_DIR (
    cmake -S . -B %MPI_BUILD_DIR%\Release -G Ninja %CMAKE_OPTS% -DMUMPS_DIR="%MUMPS_DIR%"
    if errorlevel 1 ( echo FAIL: CMake configure of %MPI_BUILD_DIR% failed. & exit /b 1 )
    cmake --build %MPI_BUILD_DIR%\Release --target OpenSeesSP OpenSeesMP --parallel %JOBS%
    if errorlevel 1 ( echo FAIL: OpenSeesSP/OpenSeesMP build failed. & exit /b 1 )
    for %%e in (OpenSeesSP OpenSeesMP) do (
        copy /y %MPI_BUILD_DIR%\Release\%%e.exe "%OUTPUT_DIR%\bin\" >nul
        if errorlevel 1 ( echo FAIL: copy of %%e.exe failed. & exit /b 1 )
    )
)

REM copy the Intel OpenMP runtime (needed by MKL) so OpenSees runs outside a oneAPI prompt
set "IOMP_DLL="
for /f "delims=" %%f in ('where libiomp5md.dll 2^>nul') do if not defined IOMP_DLL set "IOMP_DLL=%%f"
if not defined IOMP_DLL ( echo FAIL: libiomp5md.dll not found on PATH & exit /b 1 )
copy /y "%IOMP_DLL%" "%OUTPUT_DIR%\bin\" >nul
if errorlevel 1 ( echo FAIL: could not copy libiomp5md.dll to %OUTPUT_DIR%\bin & exit /b 1 )
echo Copied %IOMP_DLL% to %OUTPUT_DIR%\bin

echo Done. Installed to %OUTPUT_DIR%\bin
exit /b 0

:usage
echo Usage: makeWIN.bat [--mumps ^<mumps dir^>] [--no-deps] [--prefix ^<install dir^>] [--jobs ^<n^>] [--no-clean]
echo.
echo   --mumps    parallel MUMPS build or install folder for OpenSeesSP ^& OpenSeesMP
echo              (needs MPI). Default: the one makeWINDEPS.bat builds, if MPI found.
echo   --no-deps  do not run makeWINDEPS.bat (sequential ^& parallel MUMPS).
echo   --prefix   install folder. Default: %%USERPROFILE%%\bin\OpenSeesLatest
echo   --jobs     parallel compile jobs. Default: number of cores.
echo   --no-clean keep the existing build folders (faster rebuilds).
exit /b 1
