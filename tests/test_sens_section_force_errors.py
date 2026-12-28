"""sensSectionForce with a parameter or element that does not exist is an error. A missing parameter used to be
dereferenced as a null pointer, which crashed Python, so the calls run in a separate process."""

import os
import subprocess
import sys

import pytest

SCRIPT = """
try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

ops.wipe()
ops.model("basic", "-ndm", 2, "-ndf", 3)
ops.node(1, 0.0, 0.0)
ops.node(2, 5.0, 0.0)
ops.fix(1, 1, 1, 1)
ops.geomTransf("Linear", 1)
ops.section("Elastic", 1, 200.0e3, 0.02, 1.0e-4)
ops.beamIntegration("Lobatto", 1, 1, 3)
ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
ops.parameter(1, "element", 1, "E")
try:
    ops.sensSectionForce({args})
except Exception:
    print("error raised")
else:
    print("no error")
"""


@pytest.mark.parametrize("args", ["1, 1, 1, 99", "99, 1, 1, 1"], ids=["parameter", "element"])
def test_missing_object_is_an_error(args):
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(p for p in sys.path if p))
    run = subprocess.run([sys.executable, "-c", SCRIPT.format(args=args)], capture_output=True, text=True, env=env)
    assert run.returncode == 0, f"Python ended with code {run.returncode}\n{run.stderr}"
    assert "error raised" in run.stdout
    assert "not found" in run.stderr
