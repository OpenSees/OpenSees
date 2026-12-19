"""Tests for the geometric nonlinearity of ElasticTimoshenkoBeam2d (#1886).

A cantilever under an axial and a lateral load is saved to a File database
before the analysis. The same analysis is then run on the original model and,
in a fresh Python process, on the restored one. The drifts only match if
recvSelf restores the element's -geomNonlinear setting.
"""

import json
import subprocess
import sys

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

N = 4  # elements
L = 3000.0
E, G, A, IZ, AVY = 200000.0, 77000.0, 1.0e4, 1.0e8, 5.0e3
P, H = 1.6e6, 1.0e4  # P is about 0.3 of the buckling load


def _build(transf, opts):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    for i in range(N + 1):
        ops.node(i + 1, 0.0, i * L / N)
    ops.fix(1, 1, 1, 1)
    ops.geomTransf(transf, 1)
    for e in range(N):
        ops.element("ElasticTimoshenkoBeam", e + 1, e + 1, e + 2,
                    E, G, A, IZ, AVY, 1, *opts)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(N + 1, H, -P, 0.0)


_ANALYZE = """
ops.system("BandGeneral")
ops.numberer("RCM")
ops.constraints("Plain")
ops.test("NormDispIncr", 1.0e-10, 50)
ops.algorithm("Newton")
ops.integrator("LoadControl", 1.0)
ops.analysis("Static")
"""

# Run in a fresh interpreter, so recvSelf cannot reuse the old element's memory
_RESTORE_SCRIPT = r"""
import importlib, json, sys
args = json.loads(sys.argv[1])
sys.path[:0] = args["path"]
ops = importlib.import_module(args["module"])
ops.model("basic", "-ndm", 2, "-ndf", 3)
ops.database("File", args["db"])
ops.restore(1)
exec(args["analyze"])
ok = ops.analyze(1)
print("RESULT " + json.dumps({"ok": ok, "drift": ops.nodeDisp(args["node"], 1)}))
"""


@pytest.mark.parametrize("transf, opts", [("Linear", ["-geomNonlinear"]),
                                          ("PDelta", [])])
def test_geom_nonlinear_survives_save_restore(tmp_path, transf, opts):
    db = str(tmp_path / "timoshenko")
    try:
        _build(transf, opts)
        ops.database("File", db)
        ops.save(1)
        exec(_ANALYZE)
        assert ops.analyze(1) == 0
        drift = ops.nodeDisp(N + 1, 1)
    finally:
        ops.wipe()

    args = {"path": sys.path, "module": ops.__name__, "db": db,
            "analyze": _ANALYZE, "node": N + 1}
    proc = subprocess.run([sys.executable, "-c", _RESTORE_SCRIPT, json.dumps(args)],
                          capture_output=True, text=True, timeout=300)
    lines = [l for l in proc.stdout.splitlines() if l.startswith("RESULT ")]
    assert proc.returncode == 0 and lines, proc.stdout + proc.stderr
    out = json.loads(lines[-1][len("RESULT "):])

    assert out["ok"] == 0
    assert out["drift"] == pytest.approx(drift, rel=1e-9)


def test_warning_for_pdelta_without_geom_nonlinear(capfd):
    _build("PDelta", [])
    ops.wipe()
    out, err = capfd.readouterr()
    assert "-geomNonlinear" in out + err
