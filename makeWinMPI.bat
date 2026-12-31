@echo off
REM
REM Build OpenSees, OpenSeesSP and OpenSeesMP on Windows from a clean clone, then check
REM the binaries (runtime/ABI) and verify results at 1, 2 and 4 MPI ranks.
REM
REM Usage: makeWinMPI.bat [--clean] [--mumps-src <path to OpenSees/mumps clone>]
REM                        [--metis-src <KarypisLab/METIS clone>] [--gklib-src <KarypisLab/GKlib clone>]
REM                        [--jobs <n>] [--stages versions,hello,mumps,metis,conan,opensees,package,abi,deploykit,verify]
REM   After running build-mpi\deploy\deploy-test.wsb (or the kit on a clean PC):
REM     cmd /c .\makeWinMPI.bat --stages deploycheck
REM
REM Requires: Visual Studio 2022 or 2026 (C++ workload, incl. "C++ CMake tools"), Intel oneAPI
REM (compilers, MKL, Intel MPI) and Python 3 (verified with 3.13). Conan is installed into build-mpi\venv,
REM with its cache in build-mpi\conan_home; nothing is installed globally.
REM Output: build-mpi\package\bin (exes + runtime DLLs), logs in build-mpi\logs,
REM         build-mpi\abi-check.txt, build-mpi\verify\verification.md.
REM Set OPS_MPIEXEC_ARGS to pass extra arguments to every mpiexec call.
REM Behind a TLS-inspecting proxy, set OPS_CA_BUNDLE to a PEM file containing your
REM organization's root CA (plus public roots) so conan can verify conancenter, or set
REM OPS_CA_FROM_WINDOWS=1 to export the roots Windows already trusts and use those.

setlocal
cd /d "%~dp0"

REM Deliberately no ( ... ) block here: cmd expands %VAR% for a whole block before running
REM it, so a variable set inside a block reads as empty later in the same block.
if defined SETVARS_COMPLETED goto :envready
if not defined ONEAPI_ROOT set "ONEAPI_ROOT=%ProgramFiles(x86)%\Intel\oneAPI"
if not exist "%ONEAPI_ROOT%\setvars.bat" goto :nosetvars
REM oneAPI's scripts cd into each component and run a bare "vars.bat" / "vswhere.exe".
REM With NoDefaultCurrentDirectoryInExePath set (a hardening setting), cmd will not run
REM programs from the current folder, so every component is skipped while the script
REM still reports success. Clear it only for this call, then restore it.
set "OPS_SAVED_NDCD=%NoDefaultCurrentDirectoryInExePath%"
set "NoDefaultCurrentDirectoryInExePath="
call "%ONEAPI_ROOT%\setvars.bat" intel64
set "OPS_SETVARS_RC=%errorlevel%"
set "NoDefaultCurrentDirectoryInExePath=%OPS_SAVED_NDCD%"
set "OPS_SAVED_NDCD="
if not "%OPS_SETVARS_RC%"=="0" goto :setvarsfailed
:envready
where ifx >nul 2>&1 || ( echo FAIL: oneAPI environment did not load ^(ifx not on PATH^) & exit /b 1 )
if not defined MKLROOT ( echo FAIL: oneAPI environment did not load ^(MKLROOT unset^) & exit /b 1 )
if not defined I_MPI_ROOT ( echo FAIL: oneAPI environment did not load ^(I_MPI_ROOT unset^) & exit /b 1 )

set "PY="
for /f "delims=" %%p in ('where python 2^>nul ^| findstr /v /i WindowsApps') do if not defined PY set "PY=%%p"
if not defined PY ( echo FAIL: python not found on PATH & exit /b 1 )

"%PY%" -I "%~dp0cmake\windows\build_win_mpi.py" %*
exit /b %errorlevel%

:nosetvars
echo FAIL: "%ONEAPI_ROOT%\setvars.bat" not found. Set ONEAPI_ROOT to the oneAPI install folder.
exit /b 1

:setvarsfailed
echo FAIL: oneAPI setvars.bat returned %OPS_SETVARS_RC%
exit /b 1
