"""Run models.tcl with the serial, OpenSeesSP and OpenSeesMP builds and check the results.

Usage (inside or outside the oneAPI environment):
    python -I verify.py --bin <dir with OpenSees*.exe and mpiexec.exe> --out <work dir>
    python -I verify.py --collect <results of deploy_check.ps1> --out <dir>   (check only)

Writes <out>/verification.md and exits 1 if any check fails. Every failing check is listed;
nothing is skipped silently.
"""
import argparse
import math
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent

# ---- closed-form answers (see models.tcl) ----------------------------------------------
E, I, A, L = 29000.0, 1000.0, 100.0, 100.0
h, m, nst = 144.0, 1.0, 3
k_story = 2 * 12 * E * I / h**3
flex = L**3 / (3 * E * I) + L**2 / 1.0e6          # beam + base spring flexibility
CLOSED = {
    "cant.static.tipdisp": 10.0 * L**3 / (3 * E * I),
    "cant.static.baseM": 10.0 * L,
    "cant.rec.baseM": 10.0 * L,                     # same, read through a Node recorder
    "cant.eig1": 3 * E * I / L**3,                  # tip mass on massless cantilever
    # first axial mode: 10 unit masses, fixed-free chain, k = EA/(L/10)
    "cant.eig2": 4 * (E * A / (L / 10)) * math.sin(math.pi / (2 * (2 * 10 + 1))) ** 2,
    "cant.nl.lam_at_0.05": 0.05 / flex,             # still elastic (yield at 5*flex = 0.107)
    "cant.nl.lam_final": 500.0 / L,                 # My / L, perfectly plastic plateau
    "cant.nl.tipdisp_final": 2.0,
    "frame.static.roof": 60.0 / k_story,            # story shears 30, 20, 10
    "frame.static.baseM": 15.0 * h / 2,             # column fixed-fixed: V h / 2
}
for n in (1, 2, 3):                                 # uniform fixed-free shear building
    CLOSED[f"frame.eig{n}"] = 4 * k_story / m * math.sin((2 * n - 1) * math.pi / (2 * (2 * nst + 1))) ** 2

TOL_SERIAL = 1e-8      # relative, parallel vs serial (different direct solvers / orderings)
TOL_CLOSED = 1e-6      # relative, vs closed form (elements are exact for these loadings)
TOL_CLOSED_FRAME = 1e-5  # beams are EA = 1e6*E, not rigid: relative effect ~1e-8, margin kept
REQUIRED = sorted(set(CLOSED) | {"frame.tr.roof_maxabs", "frame.tr.roof_final",
                                 "plate.uz_center"})   # SurfaceLoad plate: vs serial only


def read_results(prefix: Path):
    vals, problems = {}, []
    files = sorted(prefix.parent.glob(prefix.name + "_p*.txt"))
    if not files:
        return vals, ["no output files"]
    for f in files:
        for line in f.read_text().splitlines():
            key, v = line.split()
            v = float(v)
            if key.endswith("FAILED"):
                problems.append(f"{f.name}: {key} at {v:g}")
            if key in vals and abs(vals[key] - v) > 1e-12 * max(1.0, abs(v)):
                problems.append(f"{key} differs between processes: {vals[key]} vs {v}")
            vals[key] = v
    if "done" not in vals:
        problems.append("script did not reach the end")
    return vals, problems


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def run(cmd, prefix: Path, env):
    for f in prefix.parent.glob(prefix.name + "_p*.txt"):
        f.unlink()
    t0 = time.perf_counter()
    p = subprocess.run(cmd, cwd=prefix.parent, env=env, capture_output=True, text=True, timeout=900)
    dt = time.perf_counter() - t0
    (prefix.parent / (prefix.name + ".log")).write_text(
        "CMD " + " ".join(map(str, cmd)) + f"\nEXIT {p.returncode}\n--- stdout\n{p.stdout}\n--- stderr\n{p.stderr}")
    return p.returncode, dt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", type=Path, help="run the binaries in this directory")
    ap.add_argument("--collect", type=Path,
                    help="do not run anything: check results already written there by deploy_check.ps1 "
                         "(runs.tsv + <run>_p*.txt)")
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--ranks", default="1,2,4")
    ap.add_argument("--mpiexec-args", default=os.environ.get("OPS_MPIEXEC_ARGS", ""))
    ap.add_argument("--title", default="Verification results")
    a = ap.parse_args()
    if (a.bin is None) == (a.collect is None):
        ap.error("give exactly one of --bin or --collect")
    a.out.mkdir(parents=True, exist_ok=True)

    names = ["serial-1"] + [f"{mode}-{n}" for mode in ("sp", "mp") for n in map(int, a.ranks.split(","))]
    if a.collect:
        recorded = {}
        for line in (a.collect / "runs.tsv").read_text(encoding="utf-8-sig").splitlines()[1:]:
            name, code, secs = line.split("\t")
            recorded[name] = (int(code) if code.lstrip("-").isdigit() else code, float(secs))
        src = a.collect
    else:
        mpiexec = a.bin / "mpiexec.exe"
        script = HERE / "models.tcl"
        src = a.out

    results, rows, failures = {}, [], []
    for name in names:
        mode, n = name.split("-")
        prefix = src / name
        if a.collect:
            if name not in recorded:
                rows.append((name, float("nan"), ["not run"]))
                failures.append(f"{name}: not run")
                continue
            code, dt = recorded[name]
        else:
            exe = {"serial": "OpenSees.exe", "sp": "OpenSeesSP.exe", "mp": "OpenSeesMP.exe"}[mode]
            cmd = [str(a.bin / exe), str(script)] if mode == "serial" else \
                [str(mpiexec), *a.mpiexec_args.split(), "-n", n, str(a.bin / exe), str(script)]
            env = dict(os.environ, OPS_MODE=mode, OPS_OUT=str(prefix))
            code, dt = run(cmd, prefix, env)
        vals, problems = read_results(prefix)
        if code != 0:
            problems.insert(0, f"exit code {code}")
        missing = [k for k in REQUIRED if k not in vals]
        if missing:
            problems.append("missing: " + ", ".join(missing))
        results[name] = vals
        rows.append((name, dt, problems))
        failures += [f"{name}: {p}" for p in problems]

    ser = results.get("serial-1", {})
    detail = []
    for key in REQUIRED:
        cf = CLOSED.get(key)
        tol_cf = TOL_CLOSED_FRAME if key.startswith("frame") else TOL_CLOSED
        for name, vals in results.items():
            if key not in vals:
                continue
            v = vals[key]
            e_cf = rel(v, cf) if cf is not None else None
            e_s = rel(v, ser[key]) if (key in ser and name != "serial-1") else None
            ok = (e_cf is None or e_cf <= tol_cf) and (e_s is None or e_s <= TOL_SERIAL)
            if not ok:
                failures.append(f"{name}: {key} = {v:.10g} (closed {cf}, rel {e_cf}; vs serial rel {e_s})")
            detail.append((key, name, v, cf, e_cf, e_s, ok))

    fmt = lambda x: "—" if x is None else f"{x:.2e}"
    md = [f"# {a.title}", "",
          f"Tolerances: vs serial {TOL_SERIAL:g} relative; vs closed form {TOL_CLOSED:g} "
          f"(cantilever), {TOL_CLOSED_FRAME:g} (frame). Transient results and the SurfaceLoad plate (plate.*) have no closed form "
          "here and are checked against serial only.", "",
          "## Runs", "", "| run | wall clock (s) | status |", "|---|---:|---|"]
    for name, dt, problems in rows:
        md.append(f"| {name} | {dt:.2f} | {'PASS' if not problems else 'FAIL: ' + '; '.join(problems)} |")
    md += ["", "## Values", "", "| quantity | run | value | closed form | rel err vs closed | rel diff vs serial | ok |",
           "|---|---|---:|---:|---:|---:|---|"]
    for key, name, v, cf, e_cf, e_s, ok in detail:
        md.append(f"| {key} | {name} | {v:.10g} | {'—' if cf is None else f'{cf:.10g}'} | {fmt(e_cf)} | {fmt(e_s)} | {'PASS' if ok else 'FAIL'} |")
    md += ["", f"**Overall: {'PASS' if not failures else 'FAIL'}**", ""]
    md += [f"- {f}" for f in failures]
    (a.out / "verification.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
