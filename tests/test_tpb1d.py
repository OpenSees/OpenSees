"""Verification test for the TPB1D triple pendulum bearing element.

While only the inner slider moves, the force of the bearing is

    F = mu1*W + W*u/(2*L1)          with L1 = R1 - h1

This stage ends at u = 2*L1*(mu2 - mu1), where F = mu2*W.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


# kN and mm
W = 100.0
MU = (0.02, 0.04, 0.06)
R = (400.0, 1340.0, 1340.0)
H = (0.0, 0.0, 0.0)
D_OUTER = (120.0, 600.0, 600.0)
D_INNER = (40.0, 70.0, 70.0)
END_OF_STAGE = 2.0 * R[0] * (MU[1] - MU[0])


def bearing_force(disp):
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0)
    ops.fix(1, 1)
    ops.element("TPB1D", 1, 1, 2, 1, *MU, *R, *H, *D_OUTER, *D_INNER, W)

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-8, 20)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", 2, 1, disp)
    ops.analysis("Static", "-noWarnings")
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 1) == pytest.approx(disp)
    force = ops.eleResponse(1, "force")[1]
    ops.wipe()
    return force


@pytest.mark.parametrize("disp", [1.0, 5.0, 10.0, END_OF_STAGE])
def test_first_sliding_stage(disp):
    expected = MU[0] * W + W * disp / (2.0 * R[0])
    assert bearing_force(disp) == pytest.approx(expected, rel=1.0e-3)


def test_first_stage_ends_at_second_friction():
    assert bearing_force(END_OF_STAGE) == pytest.approx(MU[1] * W, rel=1.0e-3)
