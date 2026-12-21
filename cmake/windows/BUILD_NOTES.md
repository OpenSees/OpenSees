# OpenSeesSP / OpenSeesMP on Windows: build notes

Entry point: `makeWinMPI.bat` (repo root) → `cmake/windows/build_win_mpi.py`.
Preset: `CMakePresets.json` → `win-oneapi-mpi`. MUMPS toolchain: `cmake/windows/mumps-oneapi-mt.cmake`.
Tests: `tests/windows_parallel/` (`hello_mpi.c`, `models.tcl`, `verify.py`).

> **Status (2026-12-18): built and verified.** Every check in the table under "Checks"
> passes:
> - a clean-state run of `makeWinMPI.bat --clean` through every stage;
> - the model verification at 1, 2 and 4 ranks;
> - the deployment test on a machine without oneAPI.
>
> The source fixes found on the way are in the companion source-fix pull request (fixes 1 to 5). Fixes 3 to 5 came
> after the clean-state run and the deployment test. They were checked by incremental builds
> and `verify.py` (all 7 runs pass), and fix 5 also by `tests/windows_parallel/eigen_reuse.tcl`.

## Toolchain (from file metadata; the script records each tool's own `--version` output in `build-mpi/versions.txt`)

These are the versions of the local verified build. The GitHub Actions workflow (`.github/workflows/windows_mpi_package.yml`) uses the `windows-2022` runner (Visual Studio 2022) and installs oneAPI 2026.2.

| component | version |
|---|---|
| Visual Studio | Professional 2026, 18.13.12511.8 |
| MSVC tools folder / link | 14.52.37025 / Incremental Linker 14.52.37032.0 |
| CMake / Ninja | 4.3.1-msvc1 / 1.13.2 (both bundled with VS) |
| icx / ifx | 2026.1.1 (build 20260724) |
| MKL | 2026.1.0 (`INTEL_MKL_VERSION 20260100`, build 20260612) |
| Intel MPI | 2021.18.1 (build 20260626) |
| Python | 3.13.0 |
| MUMPS | 5.5.1 via OpenSees/mumps CMake wrapper (`ec5f340`) |
| Tcl / HDF5 / zlib / Eigen | conan: tcl 8.6.11, hdf5 1.14.6, zlib 1.3.1, eigen 3.4.0 (`conanfile.py`) |

## ABI decisions

| choice | decision | why |
|---|---|---|
| MPI | **Intel MPI** | It is installed; MS-MPI is not. OpenSees' `CMakeLists.txt` hard-codes `mkl_blacs_intelmpi_lp64.lib`, and MUMPS' `FindSCALAPACK.cmake` picks the same BLACS for static Windows builds. MS-MPI would mean changing both and the BLACS layer. Cost: the package has to carry `impi.dll` and the hydra launcher (`mpiexec`, `hydra_bstrap_proxy`, `hydra_pmi_proxy`). |
| integers | **LP64** (32-bit) | OpenSees' `MumpsSolver` passes `int` arrays. The repo comment at `CMakeLists.txt:542` records that ILP64 crashes MUMPS' BLAS/ScaLAPACK calls. MUMPS defaults to `intsize64=OFF`. MKL interface `intel_lp64`. |
| CRT | **/MT** (static) | `CMakeLists.txt:115` forces `CMAKE_MSVC_RUNTIME_LIBRARY MultiThreaded` for MSVC (commit 5d5ed1a95), and `makeWIN.bat` builds the conan dependencies with `compiler.runtime=static`. MUMPS gets `/MT` from its toolchain file, and ifx gets `/libs:static /threads` through the same CMake variable. |
| MKL threading | **sequential** | Matches the repo's ScaLAPACK line (`mkl_sequential`) and avoids two MKL threading layers in one link. As a side effect, `libiomp5md.dll` should no longer be needed. |
| C/C++ compiler | MSVC `cl`; Fortran `ifx` | Matches conan's `msvc` profile and the existing `makeWIN.bat`. icx is recorded but not used. |

**MKL link line**, from `mkl_link_tool.exe` (the offline Link Line Advisor that ships with MKL 2026.1), with options static, LP64, sequential, ScaLAPACK, Intel MPI, `intel_f`/`intel_c`:
`mkl_scalapack_lp64.lib mkl_intel_lp64.lib mkl_sequential.lib mkl_core.lib mkl_blacs_intelmpi_lp64.lib impi.lib`.
This is identical to OpenSees' `SCALAPACK_LIBRARIES`. The `versions` stage re-derives it on every build and fails if the two diverge.

**What "one CRT" means here.** Intel MPI ships only as `impi.dll`. The `abi` check therefore proves exactly one CRT, one Fortran runtime and one MPI **per image**, using `dumpbin /dependents`. It also reads the linker maps (`/MAP`; see pitfall 19 for why not `/VERBOSE:LIB`), whose `lib:object` column shows a DLL CRT import library if any object was built with the other runtime. The OpenSees exes carry a static CRT, while `impi.dll` brings whatever CRT it imports. That is safe as long as no CRT object crosses the MPI API, and none does. `impi.dll` and the hydra launcher import no CRT DLL either (check 4), so no CRT DLL is loaded anywhere in the process.

## Pitfalls found, and the fixes in the scripts

Some were found by reading the CMake sources and the rest while running the build. The
clean-state run below shows the scripts handle all of them.

1. **MUMPS compiles with `/QxHost`** (`mumps/cmake/compilers.cmake`) unless cross-compiling. The binaries would then only run on CPUs as new as the build machine. Fix: the toolchain sets `CMAKE_SYSTEM_NAME`, and the `mumps` stage fails if `/QxHost` appears in the verbose build log.
2. **MUMPS only adds MKL to LAPACK/ScaLAPACK components when `intsize64` is ON** (`lapack.cmake`, `scalapack.cmake`). Fix: `-DLAPACK_COMPONENTS=MKL -DSCALAPACK_COMPONENTS=MKL`.
3. **MUMPS defaults to /MD**, while OpenSees is /MT. Fix: `CMAKE_MSVC_RUNTIME_LIBRARY` in the MUMPS toolchain.
4. **Python: the first reading was wrong.** The Tcl exes were expected to pull in `python3.dll` through `OPS_SysOfEqnPython`, so the preset disabled Python. In fact only OpenSeesPy links that library (`CMakeLists.txt:924`). The repo also can't configure without Python: `sparsePython/CMakeLists.txt` and `CMakeLists.txt:935` link `Python::SABIModule` unconditionally, and configure failed with "Target links to Python::SABIModule … not found". Fix: Python stays enabled as the repo expects, and the `abi` stage fails if any OpenSees exe imports a Python DLL. Configure now runs with `--fresh`, so a cached value from an earlier preset can't persist.
5. **`find_package(LAPACK)` can pick threaded MKL** next to the `mkl_sequential` ScaLAPACK line. Fix: `BLA_VENDOR=Intel10_64lp_seq` and `MKL_THREADING=sequential`; the `abi` stage fails if a threaded layer shows up.
6. **`MUMPS_DIR` must be the MUMPS *build* tree**, not an install tree. OpenSees reads `dmumps.lib`, `mumps_common.lib` and `pord.lib` from its top and headers from `_deps/mumps-src/include`.
7. **MUMPS' own tests are weak.** ctest runs them only at 2 ranks, and `d_simple`/`s_simple` check a *signed* sum of errors. Fix: the script runs `d_simple`, `s_simple`, `Csimple` and `mumpscfg` at 1, 2 and 4 ranks and checks each solution component.
8. **The MUMPS source is downloaded at configure time.** The first URL is `http://opensees.berkeley.edu/...` (plain HTTP). It is SHA256-pinned in `libraries.json`.
9. **Intel MPI loads libfabric at run time** (via `LoadLibrary`), so `dumpbin` cannot see it. The package step copies `opt/mpi/libfabric/bin` explicitly. The deployment test still has to show this is sufficient.
10. **`mkl_link_tool` quirks.** It rejects `--os=windows` (it wants `win`), and `--compiler=ms_c` with ScaLAPACK prints an empty link line. `intel_f`/`intel_c` give the line above.
12. **`setvars.bat` / `oneapi-vars.bat` load nothing when `NoDefaultCurrentDirectoryInExePath` is set.** Every component prints `'vars.bat' is not recognized` (and VS setup prints `'vswhere.exe' is not recognized`), yet the script still reports "oneAPI environment initialized". The cause: Intel's scripts `cd` into each component and run a bare `vars.bat`, and with this hardening setting cmd won't run programs from the current folder. Fix: `makeWinMPI.bat` clears the setting only around the `setvars.bat` call, restores it right after, and then stops if `ifx`, `MKLROOT` or `I_MPI_ROOT` is missing. The same setting means the script itself must be started with a path: `cmd /c .\makeWinMPI.bat`, not `cmd /c makeWinMPI.bat`.
13. **A second, 32-bit `mpiexec.exe` is on PATH** (`Common Files\Intel\Shared Libraries\redist\ia32_win\mpirt`, from an old Intel MPI runtime). Inside the oneAPI environment, `2026.1\bin\mpiexec.exe` comes first. Outside it, a bare `mpiexec` would pick up the 32-bit launcher. `verify.py` always uses the `mpiexec.exe` packaged next to the exes.
14. **A bug in an earlier `makeWinMPI.bat`: variables set inside a `( ... )` block.** cmd expands `%VAR%` for a whole parenthesized block before running it. So `set "ONEAPI_ROOT=..."` followed by `call "%ONEAPI_ROOT%\setvars.bat"` in the same block ran `"\setvars.bat"`, and the save/restore of `NoDefaultCurrentDirectoryInExePath` was broken in the same way. Fix: that section now uses `goto` labels instead of a block.
15. **`/VERBOSE:LIB` never reached the linker for MUMPS' test exes.** ifx links them and passes linker options on only after `/link` or through `/Qoption,link,…`, so a bare `/VERBOSE:LIB` in `CMAKE_EXE_LINKER_FLAGS` was silently dropped. Fix: MUMPS got `/Qoption,link,/VERBOSE:LIB`. Superseded by item 19: the check now uses `/MAP`.
16. **Intel MPI runtime data files.** The hello run loads `opt\mpi\etc\tuning_skx_shm.dat`, and `I_MPI_OFI_LIBRARY_INTERNAL=1` means the bundled libfabric is used. Both live outside `bin`, so packaging has to carry them; the deployment test will show what is missing.
17. **Conan fails TLS verification to `center2.conan.io`** (`CERTIFICATE_VERIFY_FAILED: unable to get local issuer certificate`). This is the network's TLS-inspecting proxy. pip worked because it trusts the Windows certificate store; Conan trusts only its bundled certifi list. Fix: set `OPS_CA_BUNDLE` to a PEM file with the organization's root CA, and the script writes `core.net.http:cacert_path` into the isolated `build-mpi/conan_home/global.conf`. Certificate verification is never turned off. With no CA file at hand, `OPS_CA_FROM_WINDOWS=1` exports the Windows ROOT store, the same trust pip used successfully, to `build-mpi/conan_home/windows-roots.pem` and uses that. It keeps only roots trusted for TLS server auth and fails if none are found. A first version used Windows PowerShell's `Cert:` drive; launched from a PowerShell 7 terminal, it silently exported 0 certificates (most likely the inherited PSModulePath). It now uses Python's `ssl.enum_certificates` instead.
18. **Conan's Tcl 8.6.11 build fails with `rules.vc(1070) : fatal error U1023`.** It's `NoDefaultCurrentDirectoryInExePath` again: Tcl's `makefile.vc` builds `nmakehlp.exe` in its build folder and runs it by bare name, so every `nmakehlp` call comes back "not recognized" and the version variables are empty. Fix: the script clears the setting only in the environment of the `conan install` process.
19. **`/VERBOSE:LIB` output never reaches the build log.** CMake's `vs_link_exe` wrapper throws away linker output when a link succeeds. The first ABI run therefore saw no library-search lines and passed that part vacuously. Fix: link with `/MAP` (via `/Qoption,link,/MAP` for MUMPS' ifx-linked tests). The check now reads each map's `lib:object` column and fails if the map is missing or shows no static CRT.
20. **Packaging copied Windows system DLLs** (`NTDSAPI`, `WLDAP32`, `logoncli`, …), pulled in through the MPI launcher's imports, because the skip list was incomplete. Fix: anything that resolves under `%SystemRoot%` is never shipped. The package now mirrors Intel MPI's layout (`opt\mpi\libfabric\bin`, `opt\mpi\etc` tuning files), so the package root can serve as `I_MPI_ROOT`.
21. **ARPACK `_saupd info = -9999` in the test model.** The cantilever had only 2 DOFs with mass while 2 modes were requested; serial, SP and MP all failed the same way. Fix: unit axial masses at every free node (closed-form first axial mode λ = (4k/m)·sin²(π/42)) and vertical floor masses in the frame (lateral eigenvalues unchanged). The serial build then matches every closed-form value within 2e-10.
22. **OpenSeesMP at 2 and 4 ranks crashed in the old modal step.** It printed `MumpsParallelSOE::setB() - incompatible sizes 30 and 27`, then one rank died with heap corruption (`c0000374`). It persisted with the fixed model: a real OpenSeesMP bug, fixed in the source (fix 1 of the source-fix pull request).
11. **Conan recipes vs CMake 4.** The tcl and hdf5 recipes use `cmake_minimum_required` below 3.5. Fix: conan conf `extra_variables` sets `CMAKE_POLICY_VERSION_MINIMUM=3.5`.

## Checks

| step | check | status |
|---|---|---|
| 2 | `mpiexec -n 4` hello world with `I_MPI_DEBUG=5` | **PASS** (2026-12-18). Ranks 0–3, allreduce 6, Intel MPI 2021.18.1, shm tuning file loaded, `I_MPI_OFI_LIBRARY_INTERNAL=1`, no extra mpiexec options needed. |
| 2 | MUMPS build: `/MT`, `-threads -libs:static`, no `/QxHost`, MKL LP64 sequential + `impi.lib` | **PASS** (from the configure and verbose build logs) |
| 2 | MUMPS ctest, plus d/s/C/cfg drivers at 1, 2, 4 ranks | **PASS**. At 4 ranks: d_simple 1..5 to ~2e-15, s_simple to ~1e-6, Csimple (1.00, 2.00), mumpscfg OK. |
| 2 | OpenSees, OpenSeesSP, OpenSeesMP build | **PASS** (2026-12-18; about 2,080 objects) |
| 4 | per-image CRT / Fortran / MPI (`build-mpi/abi-check.txt`) | **Import side PASS**: all three exes and `impi.dll`/`mpiexec` import no CRT or Fortran DLL; SP/MP import exactly `impi.dll`; serial imports no MPI; no Python. **Link-map side PASS**: the maps for OpenSees, OpenSeesSP, OpenSeesMP and MUMPS `d_simple` contain only static CRT (`libcmt`, `libcpmt`, `libucrt`, `libvcruntime`) and static Fortran runtime (`libifcoremt`, `libmmt`), with no DLL CRT or Fortran import libs. MKL is LP64 sequential (+ `mkl_scalapack_lp64`, `mkl_blacs_intelmpi_lp64` in SP/MP), with no threaded or ILP64 layer. `impi.dll` and the hydra launcher also import no CRT DLL, so no CRT DLL is loaded anywhere in the process. |
| 4 | runtime DLL list (`build-mpi/package-manifest.txt`) | **PASS**: `bin\` holds the 3 OpenSees exes, `gpmetis.exe`, `impi.dll`, `mpiexec.exe`, `hydra_bstrap_proxy.exe`, `hydra_pmi_proxy.exe`; plus `opt\mpi\libfabric\bin` (runtime-loaded), `opt\mpi\etc` (tuning data), `lib\tcl8.6` and `licenses\metis`. No OS DLLs, no VC++ redistributable needed. |
| 5 | models: serial vs SP vs MP at 1/2/4, and vs closed form (`build-mpi/verify/verification.md`) | **PASS** (2026-12-18, after source fixes 1 and 2; MP nonlinear static uses `ParallelDisplacementControl`). All 7 runs pass every value vs closed form and vs serial. Still PASS after fixes 3 and 4, with models C1 and C2 added, and after fix 5. Wall clock (s): serial 0.10; SP 0.52 / 0.69 / 1.03; MP 0.56 / 0.70 / 0.96 at 1 / 2 / 4 ranks. Before the fixes, SP-2/4 gave frame base moment 0 and MP-2/4 crashed in `eigen`. |
| 6 | packaged binaries on a machine without oneAPI | **PASS** (2026-12-18, on a separate PC: Windows 11 Enterprise 10.0.26200, Xeon Gold 6144, 4 logical CPUs). Windows Sandbox is blocked by policy, so a separate PC was used. That machine has no oneAPI folder, no oneAPI/VS/Tcl variables, no compiler or Intel MPI on PATH, and no Intel Fortran or MPI DLLs in System32. All 7 runs pass every check, with the same tolerances as step 5. Wall clock (s): serial 0.81; SP 2.12 / 2.62 / 3.78; MP 1.35 / 1.97 / 3.88 at 1 / 2 / 4 ranks. That machine does have the VC++ redistributable, so this run alone does not show it is unnecessary; the import and map checks in step 4 show that. |

Closed-form references used by `verify.py` (relative tolerance 1e-6 for the cantilever, 1e-5 for the frame, and 1e-8 for parallel vs serial):
- **Cantilever** (L = 100, E = 29000, I = 1000):
  - tip deflection PL³/3EI = 0.1149425
  - base moment PL = 1000
  - λ₁ = 3EI/(mL³) = 87, λ₂ = EA/(mL) = 29000
  - elastic-perfectly-plastic base spring: λ(δ = 0.05) = 0.05/(L³/3EI + L²/k) = 2.326203; plateau λ = My/L = 5
- **3-story shear frame**, story stiffness k = 24EI/h³ = 233.0889:
  - roof displacement 60/k
  - column base moment V·h/2 = 1080
  - eigenvalues λₙ = (4k/m)·sin²((2n−1)π/14)
- **Transient** (sine ground motion, Newmark): compared against serial only.

Expect the wall-clock times for these small models to be dominated by MPI start-up. They are a smoke test, not a speed-up measurement.

## OpenSees source bugs found by check 5 (now fixed)

Both are fixed in this branch; root causes and fixes are in the source-fix pull request (fixes 1 and 2).
More bugs were found later (fixes 3 to 5), and that pull request also lists the problems found
but not fixed.

1. **OpenSeesMP: `eigen` with more than one rank.** `eigen` creates `ArpackSOE(shift)` (`SRC/tcl/commands.cpp:5754`) and never gives it a process id or channels. `ArpackSOE` has no `setProcessID`/`setChannels`; those calls were dropped from the eigen command in commit 36586f2d5 (2013, "fixing Arpack SOE options"). So each rank sizes the eigen problem from its local graph (27 equations on rank 0 here), while `MumpsParallelSOE` has the global size (30). `ArpackSolver` then calls `setB` with the wrong length, and rank 1 dies with heap corruption (`c0000374`). The modal analysis failed in OpenSeesMP at 2 and 4 ranks and worked at 1 rank. **Fixed** (fix 1).
2. **OpenSeesSP: `reactions` skips subdomains.** `PartitionedDomain::calculateNodalReactions` has its loop over subdomains commented out (since commit 95574db2e, 2012). The signature also doesn't match `Domain::calculateNodalReactions(int)` (`bool` vs `int`), so it doesn't override it. Reactions at nodes whose elements were moved into subdomains come back as 0. Seen as `frame.static.baseM = 0` at 2 and 4 subdomains. The cantilever base moment was right in the same runs, because its base element stayed on P0. **Fixed** (fix 2).

## gpmetis.exe (stage `metis`)

The package also ships METIS 5's `gpmetis.exe` in `bin\`. OpenSeesMP partitions nothing itself: every rank runs the whole script, so whatever writes that script needs a partition first, and `gpmetis` on a `.graph` file is the plain way to get one. The METIS 4 in `OTHER\METIS` (used by OpenSeesSP) has no `gpmetis`, no volume objective and no seed.

The stage needs two more checkouts next to this one (or `--metis-src` / `--gklib-src`): `KarypisLab/METIS` and `KarypisLab/GKlib`. Verified with METIS `f86e4e1` (5.2.1 plus 44 commits) and GKlib `a4aeab5`. It builds from a copy under `build-mpi\metis\src`, so the checkouts stay untouched.

Upstream does not build or run under MSVC as it is. The stage applies these, and fails with the reason if a patch no longer matches:

1. **`programs/gpmetis.c` calls `getrusage`**, which is Unix-only (C2079). The block is guarded for `_WIN32`.
2. **The programs link `m`** (LNK1181, no `m.lib`). Dropped.
3. **`conf/gkbuild.cmake` blanks `__thread`** when its thread-local check fails, and that check (a bare `__thread`) always fails under MSVC. GKlib's own CMake keeps `__declspec(thread)`. The two then read GKlib's globals differently and every partition call dies with an access violation (`c0000005`). The blanking line is removed.
4. **Stack.** With the Windows default 1 MB stack the partitioner overflows (`c00000fd`) even on a 1600-vertex graph. The exe is linked with `/STACK:8388608` (the Linux default); a 490,000-vertex graph ran with that. What uses the stack was not tracked down.
5. **`/MT`**, like the OpenSees exes, since the package has no VC runtime DLLs. The `abi` stage fails if `gpmetis.exe` imports any CRT, Fortran or MPI DLL.

The stage then runs `gpmetis` on a 40x40 grid with two vertex weights (`-objtype=vol -contig -seed`): the same seed must give the same partition, another seed a different one, the first weight must balance within 5%, and a graph with an out-of-range edge must be refused.

Licences: METIS is Apache-2.0. GKlib is Apache-2.0 but includes LGPL-2.1-or-later files from glibc (`getopt.c`, `gk_mksort.h`, and under MSVC `gkregex.c`) and a BSD-3-Clause Mersenne Twister. The `package` stage copies the licence texts and a `SOURCE.txt` (commits, the changes above) to `package\licenses\metis\`.

## Deployment test (step 6)

The `deploykit` stage (it runs by default, after `abi`) writes these files to `build-mpi\deploy\`:

- `kit\`: `package\` (the binaries and their runtime files), `models.tcl`, and `deploy_check.ps1`.
- `opensees-mpi-win64-kit.zip`: the same kit, for copying to another PC.
- `deploy-test.wsb`: a Windows Sandbox configuration. It maps `kit\` read-only to `C:\deploy\kit` and `results\` read-write to `C:\deploy\results`, and runs the checker when the sandbox logs on.

`deploy_check.ps1` needs only Windows PowerShell 5.1: no Python, oneAPI or Visual Studio.

- It records the machine: OS, CPU, whether oneAPI is installed, oneAPI/VS/Tcl variables, compilers or MPI on PATH, and VC++, Intel Fortran or Intel MPI DLLs in System32.
- It runs serial, then SP and MP at 1/2/4 ranks, exactly as `verify.py` does.
- It does not change PATH and sets no `I_MPI_*` or `TCL_LIBRARY` variables. The binaries must find `impi.dll`, the hydra proxies, libfabric and the Tcl library from the package layout alone.

Then, on the build machine:

```powershell
cmd /c .\makeWinMPI.bat --stages deploycheck
```

This applies the same checks and tolerances as step 5 (`verify.py --collect`) and writes `build-mpi\deploy\results\verification.md`. It fails if the machine turns out not to be clean: oneAPI installed, its variables set, a compiler or Intel MPI on PATH, or an Intel runtime in System32. It also fails on any model check failure.

For another PC instead of the Sandbox:

1. Unzip the kit.
2. Run `powershell -ExecutionPolicy Bypass -File deploy_check.ps1 -Kit <unzipped dir> -Out <dir>`.
3. Copy `<dir>` back and run the check with `OPS_DEPLOY_RESULTS=<dir>`.

Windows Sandbox needs the optional Windows feature "Windows Sandbox" (Pro/Enterprise, virtualization on). Enabling it is an admin change to the machine. The build does not do it.

## Pitfall: `--clean` fails with "Access is denied" on `hydra_pmi_proxy.exe`

When an MPI run crashes (as OpenSeesMP did before the eigen fix), Intel MPI can leave `hydra_pmi_proxy.exe` running from `build-mpi\package\bin`. Windows won't delete a running exe, so `--clean` failed partway through deleting `build-mpi`. The script now lists every file it couldn't delete and says how to find the process (`Get-Process | Where-Object Path -like '*build-mpi*'`). It doesn't kill anything itself.

## Clean-state run (definition of done)

On 2026-12-18 at 17:32, `$env:OPS_CA_FROM_WINDOWS='1'; cmd /c .\makeWinMPI.bat --clean` ran from an empty `build-mpi` through every stage with nothing done by hand:

- `versions`
- `hello`: 4 ranks
- `mumps`: ctest, plus 4 drivers at 1, 2 and 4 ranks
- `conan`: Tcl, HDF5, zlib and Eigen built from source
- `opensees`
- `package`
- `abi`: PASS
- `deploykit`
- `verify`: PASS, all 7 runs. Wall clock (s): serial 0.35; SP 0.94 / 0.88 / 1.18; MP 0.93 / 1.02 / 1.11 at 1 / 2 / 4 ranks.

The `metis` stage was added after this run. It has been run and checked separately, not yet as part of a clean-state run.

The deployment test (step 6) was run on the previous build. It came from the same source (fixes 1 and 2) and the same scripts as this clean build. Source fixes 3 to 5 came later; they were built incrementally and checked with `verify.py` on the build machine, without a new clean-state run or deployment test.
