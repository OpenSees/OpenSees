"""Regression test for SteelDRCV serialization (sendSelf/recvSelf).

A unit truss (L = 1, A = 1, so strain = displacement and stress = force) is
driven through part of a cyclic history and the state is saved to a File
database. The rest of the history is run on the original objects (run A).
A fresh Python process then restores the database into an empty domain and
runs the same rest of the history (run B). The restore rebuilds the truss
and its material through the FEM_ObjectBroker (default constructor followed
by recvSelf), so run B only matches run A if every material parameter and
state variable is serialized.

The restore is done in a separate process on purpose: restored in the same
process, the new material can be allocated in the memory freed by the old
one, so parameters that recvSelf never sets can still hold the right values
and the test would pass by accident.
"""

import json
import subprocess
import sys

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


def _build_model():
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 1.0)
    ops.fix(1, 1)
    # tag Es fy eu fu esh; defaults for pinching (lambda = 1.5, np = 2.0);
    # non-default Dfu, omegaFac and EuAsy so they must survive the round trip
    ops.uniaxialMaterial("SteelDRCV", 1, 200000.0, 420.0, 0.10, 620.0, 0.01,
                         "-Dfu", 1.2, "-omegaFac", 1.1, "-EuAsy", 0.75)
    ops.element("Truss", 1, 1, 2, 1.0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)


def _setup_analysis():
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 50)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", 2, 1, 0.0)
    ops.analysis("Static")


def _increments(targets, step=2.5e-4):
    """Displacement increments that move linearly through the target strains."""
    incs = []
    current = 0.0
    for target in targets:
        n = max(1, int(round(abs(target - current) / step)))
        du = (target - current) / n
        incs.extend([du] * n)
        current = target
    return incs


def _run(incs):
    forces = []
    for du in incs:
        ops.integrator("DisplacementControl", 2, 1, du)
        assert ops.analyze(1) == 0
        forces.append(ops.eleResponse(1, "axialForce")[0])
    return forces


# Run in a fresh interpreter: restore the database and continue the history.
_RESTORE_SCRIPT = r"""
import importlib, json, sys
args = json.loads(sys.argv[1])
sys.path[:0] = args["path"]
ops = importlib.import_module(args["module"])
ops.model("basic", "-ndm", 1, "-ndf", 1)
ops.database("File", args["db"])
ops.restore(1)
out = {"restored": ops.eleResponse(1, "axialForce")[0], "forces": []}
ops.system("BandGeneral")
ops.numberer("Plain")
ops.constraints("Plain")
ops.test("NormDispIncr", 1.0e-12, 50)
ops.algorithm("Newton")
ops.integrator("DisplacementControl", 2, 1, 0.0)
ops.analysis("Static")
for du in args["incs"]:
    ops.integrator("DisplacementControl", 2, 1, du)
    if ops.analyze(1) != 0:
        out["failed"] = True
        break
    out["forces"].append(ops.eleResponse(1, "axialForce")[0])
print("RESULT " + json.dumps(out))
"""


def test_steeldrcv_save_restore_reproduces_response(tmp_path):
    # yield, reverse, and push into strain hardening so the backbone shift,
    # reversal points and pinching state are all non-trivial at the save
    before = _increments([0.004, -0.003, 0.02, -0.01])
    after = _increments([0.03, -0.02, 0.01])
    db = str(tmp_path / "steeldrcv")

    try:
        _build_model()
        _setup_analysis()
        _run(before)
        ops.database("File", db)
        ops.save(1)
        saved_force = ops.eleResponse(1, "axialForce")[0]
        run_a = _run(after)
    finally:
        ops.wipe()

    # restore with the same OpenSees module this test imported
    args = {"path": sys.path, "module": ops.__name__, "db": db, "incs": after}
    proc = subprocess.run([sys.executable, "-c", _RESTORE_SCRIPT, json.dumps(args)],
                          capture_output=True, text=True, timeout=300)
    lines = [l for l in proc.stdout.splitlines() if l.startswith("RESULT ")]
    assert proc.returncode == 0 and lines, proc.stdout + proc.stderr
    out = json.loads(lines[-1][len("RESULT "):])

    assert out["restored"] == pytest.approx(saved_force, rel=1e-12, abs=1e-9)
    assert not out.get("failed", False), "analysis failed after restore"
    assert out["forces"] == pytest.approx(run_a, rel=1e-10, abs=1e-8)
