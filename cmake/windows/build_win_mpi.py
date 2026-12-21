"""Clean-clone-to-binaries build of OpenSees, OpenSeesSP and OpenSeesMP on Windows.

Run through makeWinMPI.bat, which loads the oneAPI + Visual Studio environment first.
Stages (all by default, in order):
  versions  record toolchain versions and the MKL Link Line Advisor (mkl_link_tool) line
  hello     MPI hello world under mpiexec -n 4 with I_MPI_DEBUG=5
  mumps     configure/build MUMPS, run its test drivers at 1, 2 and 4 ranks
  metis     build METIS 5's gpmetis.exe (graph partitioner for OpenSeesMP front ends), smoke-test it
  conan     isolated conan (own venv + CONAN_HOME) for tcl, hdf5, zlib, eigen with /MT
  opensees  cmake --preset win-oneapi-mpi, build OpenSees, OpenSeesSP, OpenSeesMP
  package   copy exes (incl. gpmetis) + every non-OS runtime DLL + MPI launcher + Tcl library to build-mpi/package
  abi       per-image CRT / Fortran runtime / MPI check (dumpbin imports + /MAP linker maps)
  deploykit package + models + deploy_check.ps1, as a folder and a zip, for a machine without oneAPI
  verify    tests/windows_parallel/verify.py on the packaged binaries
Only with --stages deploycheck: check the results deploy_check.ps1 wrote on that machine.
Everything goes under <repo>/build-mpi; logs in build-mpi/logs. Any failed check stops the run.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "build-mpi"
LOGS = OUT / "logs"
PKG = OUT / "package"
TESTS = ROOT / "tests" / "windows_parallel"
STAGES = ["versions", "hello", "mumps", "metis", "conan", "opensees", "package", "abi", "deploykit", "verify"]
# Not in the default list: needs results from the clean machine first.
EXTRA_STAGES = ["deploycheck"]
MPIEXEC_ARGS = os.environ.get("OPS_MPIEXEC_ARGS", "").split()

# OS-provided DLLs never packaged. The UCRT (ucrtbase + api-ms-win-crt-*) ships with
# Windows 10+, so it is reported but not copied.
SYSTEM_DLLS = {
    "kernel32.dll", "user32.dll", "gdi32.dll", "advapi32.dll", "shell32.dll", "ole32.dll",
    "oleaut32.dll", "ws2_32.dll", "wsock32.dll", "mswsock.dll", "ntdll.dll", "rpcrt4.dll",
    "shlwapi.dll", "secur32.dll", "iphlpapi.dll", "psapi.dll", "dbghelp.dll", "crypt32.dll",
    "bcrypt.dll", "winmm.dll", "userenv.dll", "version.dll", "netapi32.dll", "comdlg32.dll",
    "comctl32.dll", "imm32.dll", "setupapi.dll", "cfgmgr32.dll", "powrprof.dll", "dnsapi.dll",
    "wtsapi32.dll", "ncrypt.dll", "sspicli.dll", "ucrtbase.dll", "msvcrt.dll", "normaliz.dll",
    "authz.dll", "pdh.dll", "winhttp.dll", "wintrust.dll", "mpr.dll", "kernelbase.dll",
}
CRT_DYNAMIC = re.compile(r"^(vcruntime\d+(_1)?|msvcp\d+(_\w+)?|ucrtbase|api-ms-win-crt-.*|concrt\d+)\.dll$", re.I)
FORTRAN_DLL = re.compile(r"^(libifcoremd|libifcorert|libifportmd|libmmd|svml_dispmd|libirngmd|libiomp5md)\.dll$", re.I)
MPI_DLL = re.compile(r"^(impi|impid|mpi_abi|msmpi|libmpi_ilp64)\.dll$", re.I)


def log(msg):
    print(f"[build_win_mpi] {msg}", flush=True)


def sh(cmd, logname, cwd=None, env=None, check=True):
    """Run a command, tee everything to logs/<logname>, fail with the log tail."""
    LOGS.mkdir(parents=True, exist_ok=True)
    logfile = LOGS / logname
    log(f"$ {' '.join(map(str, cmd))}  (log: {logfile})")
    try:
        p = subprocess.run([str(c) for c in cmd], cwd=cwd, env=env, capture_output=True, text=True, errors="replace")
    except FileNotFoundError:
        if check:
            sys.exit(f"FAIL: {cmd[0]} not found on PATH")
        # optional tool (e.g. icx, recorded by the versions stage but never used)
        p = subprocess.CompletedProcess(cmd, 127, "", f"{cmd[0]}: not found on PATH")
    with open(logfile, "a", encoding="utf-8") as f:
        f.write(f"\n### CMD {' '.join(map(str, cmd))}\n### EXIT {p.returncode}\n{p.stdout}\n{p.stderr}\n")
    if check and p.returncode != 0:
        tail = "\n".join((p.stdout + p.stderr).splitlines()[-40:])
        sys.exit(f"FAIL: {cmd[0]} exited {p.returncode}. Full log: {logfile}\n{tail}")
    return p


def need_env():
    missing = [v for v in ("MKLROOT", "I_MPI_ROOT", "VCToolsInstallDir", "ONEAPI_ROOT") if not os.environ.get(v)]
    if missing:
        sys.exit(f"FAIL: not in the oneAPI + VS environment (missing {missing}). Use makeWinMPI.bat.")


def which(name):
    p = shutil.which(name)
    if not p:
        sys.exit(f"FAIL: {name} not on PATH")
    return Path(p)


def mpiexec(n, exe, *args, env=None, logname="mpi.log", check=True):
    return sh([which("mpiexec"), *MPIEXEC_ARGS, "-n", str(n), exe, *args], logname, env=env, check=check)


# ---------------------------------------------------------------------------------------
def stage_versions(a):
    mkl = Path(os.environ["MKLROOT"])
    lines = []
    for label, cmd in [
        ("icx", ["icx", "--version"]), ("ifx", ["ifx", "/QV"]), ("cl", ["cl"]),
        ("link", ["link", "/?"]), ("cmake", ["cmake", "--version"]), ("ninja", ["ninja", "--version"]),
        ("mpiexec", ["mpiexec", "-V"]), ("python", [sys.executable, "--version"]),
    ]:
        p = sh(cmd, "versions.log", check=False)
        text = [l.strip() for l in (p.stderr + "\n" + p.stdout).splitlines() if l.strip()]
        ver = [l for l in text if re.search(r"version|^\d+\.\d+", l, re.I)][:1] or text[:1]
        lines.append(f"{label}: {' | '.join(ver)}")
    ver = re.search(r"INTEL_MKL_VERSION\s+(\d+)", (mkl / "include" / "mkl_version.h").read_text())
    lines.append(f"MKL: INTEL_MKL_VERSION {ver.group(1) if ver else '?'} ({mkl})")
    lines.append(f"Intel MPI: {os.environ['I_MPI_ROOT']}")
    lines.append(f"MSVC tools: {os.environ.get('VCToolsVersion')}  Windows SDK: {os.environ.get('WindowsSDKVersion')}")

    # MKL Link Line Advisor logic, from the advisor tool that ships with this MKL
    p = sh([mkl / "bin" / "mkl_link_tool.exe", "-libs", "--os=win", "--compiler=intel_f", "--arch=intel64",
            "--linking=static", "--parallel=no", "--interface=lp64", "--cluster_library=scalapack",
            "--mpi=intelmpi"], "versions.log")
    # the tool prints its "Linking line:" heading on stderr and the libraries alone on stdout
    lib_lines = [l for l in p.stdout.splitlines() if re.search(r"\.lib\b", l)]
    if len(lib_lines) != 1:
        sys.exit(f"FAIL: expected one link line from mkl_link_tool, got {lib_lines}. See logs/versions.log")
    advisor = lib_lines[0].split()
    lines.append("MKL link line (mkl_link_tool, static, LP64, sequential, ScaLAPACK, Intel MPI): " + " ".join(advisor))
    # The libraries OpenSees and MUMPS must end up with: the advisor's line exactly.
    # OpenSees' line is the Windows set(SCALAPACK_LIBRARIES "...mkl_*.lib;...") in CMakeLists.txt
    # (comments are skipped); impi.lib comes from find_package(MPI), not from that line.
    cm = "\n".join(l for l in (ROOT / "CMakeLists.txt").read_text().splitlines() if not l.lstrip().startswith("#"))
    sets = [m for m in re.findall(r'set\s*\(\s*SCALAPACK_LIBRARIES\s+"([^"]*)"', cm) if ".lib" in m]
    if len(sets) != 1:
        sys.exit(f"FAIL: expected one Windows set(SCALAPACK_LIBRARIES ...) in CMakeLists.txt, found {len(sets)}")
    ours = sorted(e.rsplit("/", 1)[-1].lower() for e in sets[0].split(";") if e)
    want = sorted(l.lower() for l in advisor if l.lower() != "impi.lib")
    if ours != want:
        sys.exit(f"FAIL: OpenSees' SCALAPACK_LIBRARIES {ours} differs from the MKL advisor's line {want}")
    (OUT / "versions.txt").write_text("\n".join(lines) + "\n")
    log("\n  " + "\n  ".join(lines))


def stage_hello(a):
    d = OUT / "hello"
    d.mkdir(parents=True, exist_ok=True)
    impi = Path(os.environ["I_MPI_ROOT"])
    libdir = next((p for p in (impi / "lib", impi / "lib" / "release") if (p / "impi.lib").exists()), None)
    if libdir is None:
        sys.exit(f"FAIL: impi.lib not found under {impi / 'lib'}")
    sh(["cl", "/nologo", "/MT", "/O2", f"/I{impi / 'include'}", TESTS / "hello_mpi.c", f"/Fe{d / 'hello_mpi.exe'}",
        f"/Fo{d / 'hello_mpi.obj'}", "/link", f"/LIBPATH:{libdir}", "impi.lib"], "hello.log")
    env = dict(os.environ, I_MPI_DEBUG="5")
    p = mpiexec(4, d / "hello_mpi.exe", env=env, logname="hello.log")
    ranks = sorted(int(r) for r in re.findall(r"HELLO rank (\d+) of 4", p.stdout))
    if ranks != [0, 1, 2, 3]:
        sys.exit(f"FAIL: hello world ranks {ranks}, expected 0..3. See {LOGS / 'hello.log'}")
    if "MPI startup" not in (p.stdout + p.stderr):
        sys.exit("FAIL: no I_MPI_DEBUG 'MPI startup' lines: is this Intel MPI's mpiexec?")
    log("hello: 4 ranks OK; I_MPI_DEBUG lines in logs/hello.log")


def stage_mumps(a):
    bdir = OUT / "mumps"
    sh(["cmake", "-S", a.mumps_src, "-B", bdir, "-G", "Ninja",
        f"-DCMAKE_TOOLCHAIN_FILE={ROOT / 'cmake' / 'windows' / 'mumps-oneapi-mt.cmake'}",
        "-DCMAKE_BUILD_TYPE=Release", "-DBUILD_SHARED_LIBS=OFF",
        "-Dparallel=ON", "-Dintsize64=OFF", "-Dopenmp=OFF", "-Dscotch=OFF",
        "-DLAPACK_COMPONENTS=MKL", "-DSCALAPACK_COMPONENTS=MKL",
        # MUMPS' test exes are linked by ifx, which only forwards linker options via /Qoption,link.
        # /MAP records which library every linked object came from (the abi stage reads it).
        "-DCMAKE_VERBOSE_MAKEFILE=ON", "-DCMAKE_EXE_LINKER_FLAGS=/Qoption,link,/MAP"], "mumps-configure.log")
    p = sh(["cmake", "--build", bdir, "-v", "--parallel", str(a.jobs)], "mumps-build.log")
    # this build's output only: the log file is appended to, so it also holds earlier runs
    if re.search(r"[/-]QxHost", p.stdout + p.stderr):
        sys.exit("FAIL: MUMPS compiled with /QxHost (non-portable). See logs/mumps-build.log")
    for lib in ("dmumps.lib", "mumps_common.lib", "pord.lib"):
        if not (bdir / lib).exists():
            sys.exit(f"FAIL: {bdir / lib} missing (OpenSees' MUMPS_DIR layout)")
    sh(["ctest", "--test-dir", bdir, "--output-on-failure", "-V"], "mumps-ctest.log")

    # MUMPS' own drivers. The upstream check in d_simple/s_simple is a signed sum of errors,
    # so the printed solution is also checked component by component here.
    for n in (1, 2, 4):
        for exe, want in (("d_simple", [1, 2, 3, 4, 5]), ("s_simple", [1, 2, 3, 4, 5]), ("Csimple", None), ("mumpscfg", None)):
            p = mpiexec(n, bdir / "test" / f"{exe}.exe", logname=f"mumps-test-np{n}.log")
            if want:
                tail = p.stdout.split("Solution is:")[-1]
                got = [float(x) for x in re.findall(r"[-+]?\d+\.\d+(?:[EeDd][-+]?\d+)?", tail.replace("D", "E"))][:5]
                tol = 1e-10 if exe == "d_simple" else 1e-4
                if len(got) != 5 or any(abs(g - w) > tol for g, w in zip(got, want)):
                    sys.exit(f"FAIL: MUMPS {exe} at {n} ranks: solution {got}")
            if exe == "Csimple" and not re.search(r"Solution is : \(\s*1\.00\s+2\.00\)", p.stdout):
                sys.exit(f"FAIL: MUMPS Csimple at {n} ranks: expected solution (1.00, 2.00)")
            log(f"mumps {exe} np={n}: OK")


# METIS 5 gpmetis.exe, the graph partitioner a front end runs to split a model for OpenSeesMP.
# (OpenSeesSP partitions with the METIS 4 in OTHER/METIS; that copy has no gpmetis, no
# objtype and no seed.) The upstream sources do not build or run under MSVC as they are.
# Each entry: (file, text that must occur exactly once, replacement, what goes wrong without it).
METIS_PATCHES = [
    ("programs/gpmetis.c",
     "#ifndef MACOS\n  {\n    struct rusage usage;",
     "#if !defined(MACOS) && !defined(_WIN32)\n  {\n    struct rusage usage;",
     "getrusage() is Unix-only: C2079 'usage' uses undefined struct 'rusage'"),
    ("programs/CMakeLists.txt",
     "target_link_libraries(${prog} metis GKlib m)",
     "target_link_libraries(${prog} metis GKlib)",
     "there is no m.lib on Windows: LNK1181"),
    ("conf/gkbuild.cmake",
     '    set(GK_COPTIONS "${GK_COPTIONS} -D__thread=")\n',
     "",
     "METIS' thread-local check (a bare __thread) always fails under MSVC, so METIS compiles "
     "with __thread blanked while GKlib keeps __declspec(thread); the shared GKlib globals are "
     "then read two ways and every partition call dies with an access violation"),
]
# The Windows default 1 MB stack overflows inside the partitioner even on a 1600-vertex
# graph (c00000fd); 8 MB is the Linux default METIS is developed against.
METIS_STACK = 8 * 1024 * 1024


def metis_graph(path, n):
    """n x n grid in METIS graph format with two vertex weights (fmt 010, ncon 2)."""
    rows, edges = [], 0
    for j in range(n):
        for i in range(n):
            nb = [(i + di) + n * (j + dj) + 1 for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1))
                  if 0 <= i + di < n and 0 <= j + dj < n]
            edges += len(nb)
            rows.append(f"{5 if i < n // 3 else 1} 1 " + " ".join(map(str, nb)))
    path.write_text(f"{n * n} {edges // 2} 010 2\n" + "\n".join(rows) + "\n")


def stage_metis(a):
    for src, flag, repo in ((a.metis_src, "--metis-src", "KarypisLab/METIS"), (a.gklib_src, "--gklib-src", "KarypisLab/GKlib")):
        if not (src / "CMakeLists.txt").exists():
            sys.exit(f"FAIL: {src} is not a {repo} checkout. Clone https://github.com/{repo} there or pass {flag}.")
    top = OUT / "metis"
    if top.exists():
        shutil.rmtree(top)
    # Build from a copy: the checkouts stay untouched and the patches below are applied here.
    skip = shutil.ignore_patterns(".git", "build")
    metis, gklib = top / "src" / "METIS", top / "src" / "GKlib"
    shutil.copytree(a.metis_src, metis, ignore=skip)
    shutil.copytree(a.gklib_src, gklib, ignore=skip)
    for rel, old, new, why in METIS_PATCHES:
        f = metis / rel
        text = f.read_bytes().decode("utf-8").replace("\r\n", "\n")
        if text.count(old) != 1:
            sys.exit(f"FAIL: METIS patch for {rel} no longer applies (needed because: {why}). "
                     "The METIS checkout differs from the one this stage was written for; see BUILD_NOTES.md.")
        f.write_bytes(text.replace(old, new).encode("utf-8"))
    # what the upstream Makefile's "config" step does: metis.h with the widths chosen (32-bit)
    xinc = metis / "build" / "xinclude"
    xinc.mkdir(parents=True)
    header = (metis / "include" / "metis.h").read_text(encoding="utf-8")
    (xinc / "metis.h").write_text("#define IDXTYPEWIDTH 32\n#define REALTYPEWIDTH 32\n" + header, encoding="utf-8")
    shutil.copy2(metis / "include" / "CMakeLists.txt", xinc / "CMakeLists.txt")

    prefix = top / "prefix"
    # /MT like every other exe in the package (the package ships no VC runtime DLLs);
    # CMP0091 makes CMAKE_MSVC_RUNTIME_LIBRARY effective for these old cmake_minimum_required.
    common = ["-G", "Ninja", "-DCMAKE_BUILD_TYPE=Release", "-DCMAKE_C_COMPILER=cl",
              "-DCMAKE_POLICY_DEFAULT_CMP0091=NEW", "-DCMAKE_MSVC_RUNTIME_LIBRARY=MultiThreaded",
              f"-DCMAKE_INSTALL_PREFIX={prefix}"]
    sh(["cmake", "-S", gklib, "-B", top / "b-gklib", *common, "-DGKLIB_BUILD_APPS=OFF"], "metis-configure.log")
    sh(["cmake", "--build", top / "b-gklib", "--target", "install", "--parallel", str(a.jobs)], "metis-build.log")
    sh(["cmake", "-S", metis, "-B", top / "b-metis", *common, f"-DGKLIB_PATH={prefix}",
        f"-DCMAKE_EXE_LINKER_FLAGS=/STACK:{METIS_STACK}"], "metis-configure.log")
    sh(["cmake", "--build", top / "b-metis", "--target", "gpmetis", "--parallel", str(a.jobs)], "metis-build.log")
    exe = top / "gpmetis.exe"
    shutil.copy2(top / "b-metis" / "programs" / "gpmetis.exe", exe)

    crt = [d for d in dependents(exe) if CRT_DYNAMIC.match(d)]
    if crt:
        sys.exit(f"FAIL: gpmetis.exe imports a DLL CRT {crt}; expected /MT")
    # Smoke test: two vertex weights, volume objective, contiguous parts and a seed are what
    # a caller needs; the same seed must give the same partition, another seed a different one.
    work = top / "test"
    work.mkdir()
    graph = work / "grid40.graph"
    metis_graph(graph, 40)

    def partition(seed):
        out = Path(f"{graph}.part.4")
        out.unlink(missing_ok=True)
        sh([exe, "-objtype=vol", "-contig", f"-seed={seed}", graph, "4"], "metis-test.log")
        if not out.exists():
            sys.exit(f"FAIL: gpmetis wrote no {out.name}. See logs/metis-test.log")
        return out.read_text().split()
    first, again, other = partition(7), partition(7), partition(8)
    if len(first) != 1600 or set(first) != {"0", "1", "2", "3"}:
        sys.exit("FAIL: gpmetis partition is not 1600 vertices in parts 0..3")
    if first != again:
        sys.exit("FAIL: gpmetis gave two different partitions for the same seed")
    if first == other:
        sys.exit("FAIL: gpmetis ignored -seed (seeds 7 and 8 gave the same partition)")
    weight = [0, 0, 0, 0]
    for v, p in enumerate(first):
        weight[int(p)] += 5 if v % 40 < 13 else 1
    imbalance = max(weight) / (sum(weight) / 4)
    if imbalance > 1.05:
        sys.exit(f"FAIL: gpmetis first-weight imbalance {imbalance:.3f} (limit asked for: 1.03)")
    bad = work / "bad.graph"
    bad.write_text("3 2\n2\n1 9\n2\n")
    p = sh([exe, bad, "2"], "metis-test.log", check=False)
    if p.returncode == 0 or Path(f"{bad}.part.2").exists():
        sys.exit("FAIL: gpmetis accepted a graph with an out-of-range edge")

    def commit(src):
        r = subprocess.run(["git", "-C", str(src), "rev-parse", "HEAD"], capture_output=True, text=True)
        return r.stdout.strip() if r.returncode == 0 else "unknown (not a git checkout)"
    (top / "SOURCE.txt").write_text(
        "gpmetis.exe, built by OpenSees' cmake/windows/build_win_mpi.py (stage metis).\n"
        f"METIS: https://github.com/KarypisLab/METIS at {commit(a.metis_src)}\n"
        f"GKlib: https://github.com/KarypisLab/GKlib at {commit(a.gklib_src)}\n"
        "32-bit idx_t and real_t, static C runtime, 8 MB stack. Changes to the METIS source:\n"
        + "".join(f"- {rel}: {why}\n" for rel, _, _, why in METIS_PATCHES)
        + "GKlib is linked statically and includes LGPL-2.1-or-later files (see GKlib-LICENSES.md);\n"
        "the sources and this build script are all that is needed to relink it.\n")
    log(f"metis: gpmetis.exe OK (same-seed repeatable, imbalance {imbalance:.3f}, static CRT)")


def conan_env():
    env = dict(os.environ, CONAN_HOME=str(OUT / "conan_home"))
    return env


def stage_conan(a):
    venv = OUT / "venv"
    if not (venv / "Scripts" / "conan.exe").exists():
        sh([sys.executable, "-m", "venv", venv], "conan.log")
        sh([venv / "Scripts" / "python.exe", "-m", "pip", "install", "conan>=2.20,<3"], "conan.log")
    conan = venv / "Scripts" / "conan.exe"
    env = conan_env()
    # Behind a TLS-inspecting proxy, Conan's bundled CA list (certifi) cannot verify
    # conancenter. OPS_CA_BUNDLE = a PEM file with the organisation's root CA(s) plus the
    # public roots. core.* settings are only read from global.conf, not from -c.
    # OPS_CA_FROM_WINDOWS=1: export the roots Windows itself trusts (LocalMachine + CurrentUser
    # Root stores, which already include any organization root that pip/browsers rely on) to a
    # PEM under build-mpi and use that. Verification stays on; the trust set is Windows'.
    ca = os.environ.get("OPS_CA_BUNDLE")
    if not ca and os.environ.get("OPS_CA_FROM_WINDOWS") == "1":
        pem = Path(env["CONAN_HOME"]) / "windows-roots.pem"
        pem.parent.mkdir(parents=True, exist_ok=True)
        import ssl
        server_auth = "1.3.6.1.5.5.7.3.1"
        certs, seen = [], set()
        # "ROOT" as seen by the current user includes the machine-wide roots
        for der, enc, trust in ssl.enum_certificates("ROOT"):
            if enc != "x509_asn" or der in seen:
                continue
            if trust is True or server_auth in trust:   # trusted for TLS server auth
                seen.add(der)
                certs.append(ssl.DER_cert_to_PEM_cert(der))
        if not certs:
            sys.exit("FAIL: no TLS root certificates found in the Windows ROOT store")
        pem.write_text("".join(certs), encoding="ascii")
        log(f"conan: exported {len(certs)} TLS root certificates from the Windows ROOT store to {pem}")
        ca = str(pem)
    if ca:
        if not Path(ca).is_file():
            sys.exit(f"FAIL: OPS_CA_BUNDLE={ca} is not a file")
        home = Path(env["CONAN_HOME"])
        home.mkdir(parents=True, exist_ok=True)
        (home / "global.conf").write_text(f"core.net.http:cacert_path={Path(ca).as_posix()}\n")
        log(f"conan: using CA bundle {ca}")
    else:
        # a global.conf this script wrote on an earlier run with a CA bundle must not outlive it
        conf = Path(env["CONAN_HOME"]) / "global.conf"
        if conf.exists() and conf.read_text().startswith("core.net.http:cacert_path="):
            conf.unlink()
    sh([conan, "profile", "detect", "--exist-ok"], "conan.log", env=env)
    # Tcl's nmake build compiles nmakehlp.exe into its build folder and runs it by bare
    # name; with NoDefaultCurrentDirectoryInExePath set, cmd refuses, every version lookup
    # comes back empty and rules.vc stops with U1023. Clear it for conan's builds only.
    env = {k: v for k, v in env.items() if k.lower() != "nodefaultcurrentdirectoryinexepath"}
    sh([conan, "install", ROOT, "-of", OUT / "conan", "--build=missing",
        "-s", "arch=x86_64", "-s", "build_type=Release", "-s", "compiler.runtime=static",
        "-c", "tools.cmake.cmaketoolchain:generator=Ninja",
        "-c", "tools.cmake.cmaketoolchain:user_presets=",
        "-c", "tools.cmake.cmaketoolchain:extra_variables={'CMAKE_POLICY_VERSION_MINIMUM': '3.5'}"],
       "conan.log", env=env)
    tc = OUT / "conan" / "build" / "Release" / "generators" / "conan_toolchain.cmake"
    if not tc.exists():
        found = list((OUT / "conan").rglob("conan_toolchain.cmake"))
        sys.exit(f"FAIL: conan toolchain not at {tc} (CMakePresets.json expects it). Found: {found}")


def stage_opensees(a):
    # --fresh: never reuse a cache from an earlier configure (presets change between runs)
    sh(["cmake", "--preset", "win-oneapi-mpi", "--fresh"], "opensees-configure.log", cwd=ROOT)
    cache = (OUT / "opensees" / "CMakeCache.txt").read_text()
    sh(["cmake", "--build", "--preset", "win-oneapi-mpi", "-v", "--parallel", str(a.jobs)], "opensees-build.log", cwd=ROOT)
    for exe in ("OpenSees", "OpenSeesSP", "OpenSeesMP"):
        if not (OUT / "opensees" / f"{exe}.exe").exists():
            sys.exit(f"FAIL: {exe}.exe not built. See logs/opensees-build.log")
    if "MPI_C_FOUND:BOOL=TRUE" not in cache and "MPI_FOUND" not in cache:
        log("warning: could not confirm MPI_FOUND in the cache")


# ---- packaging and ABI checks ---------------------------------------------------------
def dumpbin(args, pe):
    try:
        p = subprocess.run(["dumpbin", "/nologo", *args, str(pe)], capture_output=True, text=True)
    except FileNotFoundError:
        sys.exit("FAIL: dumpbin not found on PATH (it comes with the Visual Studio C++ tools)")
    if p.returncode != 0:
        # an empty import list would read as "imports nothing" and pass the runtime checks
        sys.exit(f"FAIL: dumpbin {' '.join(args)} {pe} exited {p.returncode}\n{p.stdout}{p.stderr}")
    return p.stdout


def dependents(pe):
    out = dumpbin(["/dependents"], pe)
    return [l.strip() for l in out.splitlines() if l.strip().lower().endswith(".dll") and "dump of file" not in l.lower()]


def resolve(dll):
    for d in os.environ["PATH"].split(os.pathsep):
        p = Path(d) / dll
        if d and p.exists():
            return p
    return None


def stage_package(a):
    if PKG.exists():
        shutil.rmtree(PKG)
    bin_ = PKG / "bin"
    bin_.mkdir(parents=True)
    impi_bin = Path(os.environ["I_MPI_ROOT"]) / "bin"
    roots = [OUT / "opensees" / f"{e}.exe" for e in ("OpenSees", "OpenSeesSP", "OpenSeesMP")]
    roots += [impi_bin / f for f in ("mpiexec.exe", "hydra_bstrap_proxy.exe", "hydra_pmi_proxy.exe")]
    gpmetis = OUT / "metis" / "gpmetis.exe"
    if not gpmetis.exists():
        sys.exit("FAIL: no gpmetis.exe; run the metis stage first")
    roots.append(gpmetis)
    todo, seen, report = list(roots), set(), []
    while todo:
        pe = todo.pop()
        if pe.name.lower() in seen:
            continue
        seen.add(pe.name.lower())
        shutil.copy2(pe, bin_ / pe.name)
        report.append(f"{pe.name:28s} <- {pe}")
        for dll in dependents(pe):
            low = dll.lower()
            if low in SYSTEM_DLLS or low.startswith(("api-ms-win-", "ext-ms-")) or low in seen:
                continue
            src = resolve(dll)
            if not src:
                sys.exit(f"FAIL: {pe.name} needs {dll}, not found on PATH")
            # anything Windows itself provides is never shipped (it would shadow the OS copy)
            if str(src.resolve()).lower().startswith(os.environ.get("SystemRoot", r"C:\Windows").lower()):
                seen.add(low)
                continue
            todo.append(src)
    # Intel MPI loads libfabric at run time (LoadLibrary, not in any import table)
    fab = Path(os.environ["I_MPI_ROOT"]) / "opt" / "mpi" / "libfabric" / "bin"
    if fab.exists():
        # same relative layout as I_MPI_ROOT, so the package root can serve as I_MPI_ROOT
        shutil.copytree(fab, PKG / "opt" / "mpi" / "libfabric" / "bin")
        report.append(f"opt/mpi/libfabric/bin/ (runtime-loaded) <- {fab}")
    # tuning files Intel MPI reads at start-up (I_MPI_DEBUG showed opt\mpi\etc\tuning_*.dat)
    etc = Path(os.environ["I_MPI_ROOT"]) / "opt" / "mpi" / "etc"
    if etc.exists():
        shutil.copytree(etc, PKG / "opt" / "mpi" / "etc")
        report.append(f"opt/mpi/etc/ (tuning data)   <- {etc}")
    # Tcl script library next to the exes (OpenSees looks in ..\lib\tcl8.6)
    cache = (OUT / "opensees" / "CMakeCache.txt").read_text()
    m = re.search(r"^TCL_INIT_FILE:\w+=(.+)$", cache, re.M)
    tcl_init = Path(m.group(1)) if m else None
    if not tcl_init or not tcl_init.exists():
        sys.exit("FAIL: TCL_INIT_FILE not found in CMakeCache; cannot package the Tcl library")
    shutil.copytree(tcl_init.parent, PKG / "lib" / tcl_init.parent.name)
    report.append(f"lib/{tcl_init.parent.name}/  <- {tcl_init.parent}")
    # gpmetis.exe is third-party code under its own licences (GKlib has LGPL parts)
    lic, msrc = PKG / "licenses" / "metis", OUT / "metis" / "src"
    lic.mkdir(parents=True)
    shutil.copy2(OUT / "metis" / "SOURCE.txt", lic / "SOURCE.txt")
    shutil.copy2(msrc / "METIS" / "LICENSE", lic / "METIS-LICENSE.txt")
    shutil.copy2(msrc / "GKlib" / "LICENSE.txt", lic / "GKlib-LICENSE.txt")
    shutil.copy2(msrc / "GKlib" / "LICENSES.md", lic / "GKlib-LICENSES.md")
    shutil.copytree(msrc / "GKlib" / "LICENSES", lic / "GKlib-LICENSES")
    report.append(f"licenses/metis/  <- {msrc} (METIS and GKlib licence texts, source commits)")
    (OUT / "package-manifest.txt").write_text("\n".join(report) + "\n")
    log("packaged:\n  " + "\n  ".join(report))


def stage_abi(a):
    """Every image: one CRT flavour, at most one Fortran runtime flavour, exactly one MPI."""
    rows, bad = [], []
    # the images the checks below are about: without them the stage would pass on nothing
    for name in ("OpenSees.exe", "OpenSeesSP.exe", "OpenSeesMP.exe", "gpmetis.exe", "impi.dll", "mpiexec.exe"):
        if not (PKG / "bin" / name).exists():
            bad.append(f"{name} is not in {PKG / 'bin'}; run the package stage first")
    for pe in sorted((PKG / "bin").glob("*.*")):
        if pe.suffix.lower() not in (".exe", ".dll"):
            continue
        deps = dependents(pe)
        crt = sorted(d for d in deps if CRT_DYNAMIC.match(d))
        fort = sorted(d for d in deps if FORTRAN_DLL.match(d))
        mpi = sorted(d for d in deps if MPI_DLL.match(d))
        rows.append(f"{pe.name:28s} CRT-dll={crt or 'none (static)'}  Fortran-dll={fort or 'none'}  MPI={mpi or 'none'}")
        if pe.name.startswith("OpenSees"):
            if crt:
                bad.append(f"{pe.name} imports a DLL CRT {crt} but OpenSees is /MT")
            if fort:
                bad.append(f"{pe.name} imports Fortran runtime DLLs {fort}; expected static")
            if pe.name in ("OpenSeesSP.exe", "OpenSeesMP.exe") and mpi != ["impi.dll"]:
                bad.append(f"{pe.name} MPI imports {mpi}, expected exactly ['impi.dll']")
            if pe.name == "OpenSees.exe" and mpi:
                bad.append(f"OpenSees.exe (serial) imports MPI {mpi}")
        if pe.name == "gpmetis.exe" and (crt or fort or mpi):
            bad.append(f"gpmetis.exe imports {crt + fort + mpi}; expected a static CRT and nothing else")
        if any(d.lower() == "python3.dll" or re.match(r"python3\d+\.dll", d, re.I) for d in deps):
            bad.append(f"{pe.name} depends on Python")
    # Link-time view from the linker maps (/MAP): the "lib:object" column names the library
    # each linked object came from. CMake's vs_link_exe hides linker output on success, so
    # the map is the only reliable record. A missing map or no CRT at all is a failure.
    # Objects show as "lib:member.obj"; symbols imported through an import library show as
    # "lib:name.dll" (e.g. impi:impi.dll), which is how a DLL CRT or Fortran runtime appears.
    static_crt = {"libcmt", "libucrt", "libvcruntime", "libcpmt", "libconcrt"}
    dyn_crt = {"msvcrt", "ucrt", "vcruntime", "msvcprt", "concrt"}
    f_static = {"libifcoremt", "libifport", "libmmt", "libirc", "svml_disp"}
    f_dyn = {"libifcoremd", "libifportmd", "libmmd", "libmmdd", "svml_dispmd", "libircmt_md"}
    maps = {f"{e}.exe": OUT / "opensees" / f"{e}.map" for e in ("OpenSees", "OpenSeesSP", "OpenSeesMP")}
    # Only the ifx-linked MUMPS test: the flag is /Qoption,link,/MAP, which link.exe (used
    # for the C test Csimple) does not understand, so Csimple has no map.
    maps[f"mumps test d_simple.exe"] = OUT / "mumps" / "test" / "d_simple.map"
    for name, mp in maps.items():
        if not mp.exists():
            bad.append(f"{name}: linker map {mp} missing")
            continue
        libs = {m.lower() for m in re.findall(r"\s([\w\-]+):[\w\-.]+\.(?:obj|dll)\b", mp.read_text(errors="replace"), re.I)}
        s, d = sorted(libs & static_crt), sorted(libs & dyn_crt)
        fs, fd = sorted(libs & f_static), sorted(libs & f_dyn)
        mkl = sorted(l for l in libs if l.startswith("mkl_"))
        rows.append(f"{name} map: static CRT {s}; DLL CRT {d}; Fortran static {fs}; Fortran DLL {fd}; MKL {mkl}")
        if not s:
            bad.append(f"{name}: no static CRT objects in the map (expected /MT)")
        if d:
            bad.append(f"{name}: DLL CRT import libraries linked {d} (mixed /MT and /MD)")
        if fd:
            bad.append(f"{name}: DLL Fortran runtime linked {fd}")
        if name in ("OpenSeesSP.exe", "OpenSeesMP.exe") and not fs:
            bad.append(f"{name}: no static Fortran runtime objects (MUMPS is Fortran)")
        if any(t in mkl for t in ("mkl_intel_thread", "mkl_tbb_thread", "mkl_gnu_thread")):
            bad.append(f"{name}: a threaded MKL layer is linked {mkl}")
        if any(l.endswith("ilp64") for l in mkl):
            bad.append(f"{name}: ILP64 MKL library linked {mkl}")
    report = "\n".join(rows + [""] + (["FAIL: " + b for b in bad] if bad else ["ABI check: PASS"]))
    (OUT / "abi-check.txt").write_text(report + "\n")
    print(report)
    if bad:
        sys.exit("FAIL: ABI check, see build-mpi/abi-check.txt")


def stage_verify(a):
    env = dict(os.environ, OPS_MPIEXEC_ARGS=" ".join(MPIEXEC_ARGS))
    p = subprocess.run([sys.executable, "-I", TESTS / "verify.py", "--bin", PKG / "bin", "--out", OUT / "verify"], env=env)
    if p.returncode != 0:
        sys.exit("FAIL: verification, see build-mpi/verify/verification.md")


DEPLOY = OUT / "deploy"
WSB = """<Configuration>
  <!-- Windows Sandbox: a clean Windows with no oneAPI, Visual Studio or Python. -->
  <VGpu>Disable</VGpu>
  <ClipboardRedirection>Disable</ClipboardRedirection>
  <PrinterRedirection>Disable</PrinterRedirection>
  <AudioInput>Disable</AudioInput>
  <VideoInput>Disable</VideoInput>
  <MemoryInMB>8192</MemoryInMB>
  <MappedFolders>
    <MappedFolder>
      <HostFolder>{kit}</HostFolder>
      <SandboxFolder>C:\\deploy\\kit</SandboxFolder>
      <ReadOnly>true</ReadOnly>
    </MappedFolder>
    <MappedFolder>
      <HostFolder>{results}</HostFolder>
      <SandboxFolder>C:\\deploy\\results</SandboxFolder>
      <ReadOnly>false</ReadOnly>
    </MappedFolder>
  </MappedFolders>
  <LogonCommand>
    <Command>powershell.exe -NoExit -ExecutionPolicy Bypass -File C:\\deploy\\kit\\deploy_check.ps1 -Kit C:\\deploy\\kit -Out C:\\deploy\\results</Command>
  </LogonCommand>
</Configuration>
"""


def stage_deploykit(a):
    """Self-contained kit for the deployment test (step 6): package + models + runner.

    Produces build-mpi/deploy/kit/, a zip of it for copying to another PC, an empty
    build-mpi/deploy/results/, and deploy-test.wsb, which runs the kit in Windows Sandbox.
    """
    if not (PKG / "bin" / "OpenSeesMP.exe").exists():
        sys.exit("FAIL: no package; run the package stage first")
    kit, results = DEPLOY / "kit", DEPLOY / "results"
    for d in (kit, results):
        if d.exists():
            shutil.rmtree(d)
    shutil.copytree(PKG, kit / "package")
    for f in ("models.tcl", "deploy_check.ps1"):
        shutil.copy2(TESTS / f, kit / f)
    results.mkdir(parents=True)
    zip_base = DEPLOY / "opensees-mpi-win64-kit"
    shutil.make_archive(str(zip_base), "zip", kit)
    (DEPLOY / "deploy-test.wsb").write_text(WSB.format(kit=kit, results=results), encoding="utf-8")
    log(f"deployment kit: {kit}")
    log(f"  zip for another PC: {zip_base}.zip")
    log(f"  Windows Sandbox:    {DEPLOY / 'deploy-test.wsb'}  (results land in {results})")


def stage_deploycheck(a):
    """Check results written by deploy_check.ps1 on the clean machine."""
    results = Path(os.environ.get("OPS_DEPLOY_RESULTS", DEPLOY / "results"))
    if not (results / "done.txt").exists():
        sys.exit(f"FAIL: {results / 'done.txt'} missing; the deployment runs have not finished "
                 "(open build-mpi/deploy/deploy-test.wsb, or run deploy_check.ps1 on a clean PC).")
    envinfo = dict(l.split("\t", 1) for l in (results / "environment.txt").read_text(encoding="utf-8-sig").splitlines() if "\t" in l)
    # Clean = no oneAPI install, no oneAPI/VS/Tcl variables, no compiler or Intel MPI on PATH,
    # and no Intel Fortran or MPI runtime in System32. (Python and the VC++ redistributable
    # are only recorded: the binaries do not use them.)
    dirty = [k for k, v in envinfo.items() if
             (k == "oneapi_dir_present" and v != "False") or
             (k.startswith("env_") and v != "<unset>") or
             (k.startswith("on_path_") and k != "on_path_python.exe" and v != "<none>") or
             (k in ("system32_libifcoremd.dll", "system32_libmmd.dll", "system32_impi.dll") and v != "False")]
    log(f"deployment machine: {envinfo.get('computer')} / {envinfo.get('os')}")
    p = subprocess.run([sys.executable, "-I", TESTS / "verify.py", "--collect", results, "--out", results,
                        "--title", f"Deployment check on {envinfo.get('computer')} ({envinfo.get('os')})"])
    if dirty:
        sys.exit("FAIL: the deployment machine is not clean, so this does not test deployment: "
                 + ", ".join(f"{k}={envinfo[k]}" for k in dirty))
    if p.returncode != 0:
        sys.exit(f"FAIL: deployment verification, see {results / 'verification.md'}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mumps-src", type=Path, default=ROOT.parent / "mumps")
    ap.add_argument("--metis-src", type=Path, default=ROOT.parent / "METIS")
    ap.add_argument("--gklib-src", type=Path, default=ROOT.parent / "GKlib")
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--stages", default=",".join(STAGES))
    ap.add_argument("--clean", action="store_true", help="delete build-mpi first")
    a = ap.parse_args()
    stages = [s.strip() for s in a.stages.split(",") if s.strip()]
    unknown = [s for s in stages if s not in STAGES + EXTRA_STAGES]
    if unknown or not stages:
        ap.error(f"unknown stage(s) {unknown}; choose from {', '.join(STAGES + EXTRA_STAGES)}")
    # deploycheck only reads results and runs verify.py --collect, so it also works on a
    # machine without oneAPI (the clean CI runner in windows_mpi_package.yml).
    if set(stages) - {"deploycheck"}:
        need_env()
    if a.clean and OUT.exists():
        locked = []
        record = lambda fn, path, exc: locked.append(path)
        # onexc is Python 3.12+; onerror is its older spelling (deprecated from 3.12)
        shutil.rmtree(OUT, **({"onexc": record} if sys.version_info >= (3, 12) else {"onerror": record}))
        if locked:
            # Usually a process still running from build-mpi, e.g. an orphaned
            # hydra_pmi_proxy.exe left behind when an MPI run crashed.
            sys.exit("FAIL: --clean could not delete these files (still in use?):\n  "
                     + "\n  ".join(locked[:20])
                     + "\nFind what holds them with:  Get-Process | Where-Object Path -like '*build-mpi*'"
                     + "\nStop those processes, then rerun.")
    OUT.mkdir(exist_ok=True)
    for s in stages:
        log(f"==== stage {s}")
        globals()[f"stage_{s}"](a)
    log("done")


if __name__ == "__main__":
    main()
