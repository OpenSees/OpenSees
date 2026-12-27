"""eleLoad -beamUniform: an end value that is not given is its start value.

The documented defaults for the end values of a varying load (Wyb, Wzb, Wxb)
are the start values (Wy, Wz, Wx). The Python interpreter set them only when
no end value was given at all; when some were given (e.g. only Wyb), the
others stayed 0 and the load in that direction became a triangle down to zero.

A cantilever is fixed at node 1 and loaded over its length L; the reactions
at node 1 balance the load's resultants, and the tip deflection under a load
varying linearly from w0 at the fixed end to w1 at the tip is
L^4 (4 w0 + 11 w1) / (120 E I).
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


L, E, G, A, Iz, Iy, J = 4.0, 30000.0, 12000.0, 0.2, 2.0e-3, 1.0e-3, 3.0e-3


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def _cantilever(ndm, load):
    if ndm == 2:
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.geomTransf("Linear", 1)
        ops.element("elasticBeamColumn", 1, 1, 2, A, E, Iz, 1)
    else:
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)  # local y = Y, local z = Z
        ops.element("elasticBeamColumn", 1, 1, 2, A, E, G, J, Iy, Iz, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", *load)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    ops.reactions()


def _resultant(w0, w1, a, b):
    return 0.5 * (w0 + w1) * (b - a) * L


def _tip(w0, w1, EI):
    return L**4 * (4.0 * w0 + 11.0 * w1) / (120.0 * EI)


# 2d arguments: Wy Wx aOverL bOverL Wyb Wxb
@pytest.mark.parametrize("load, wy, wx", [
    ((-10.0, 5.0, 0.0, 1.0, -20.0, 15.0), (-10.0, -20.0), (5.0, 15.0)),  # all given
    ((-10.0, 5.0, 0.0, 1.0, -20.0), (-10.0, -20.0), (5.0, 5.0)),         # Wxb not given
    ((-10.0, 5.0, 0.25, 0.75), (-10.0, -10.0), (5.0, 5.0)),               # no end values
    ((-10.0, 5.0), (-10.0, -10.0), (5.0, 5.0)),                           # uniform
])
def test_2d_end_values_default_to_start_values(load, wy, wx):
    _cantilever(2, load)
    a, b = (load[2], load[3]) if len(load) > 2 else (0.0, 1.0)
    assert ops.nodeReaction(1, 1) == pytest.approx(-_resultant(*wx, a, b), rel=1e-10)
    assert ops.nodeReaction(1, 2) == pytest.approx(-_resultant(*wy, a, b), rel=1e-10)
    if (a, b) == (0.0, 1.0):
        assert ops.nodeDisp(2, 2) == pytest.approx(_tip(*wy, E * Iz), rel=1e-10)


# 3d arguments: Wy Wz Wx aOverL bOverL Wyb Wzb Wxb
@pytest.mark.parametrize("load, wy, wz, wx", [
    ((-10.0, -4.0, 5.0, 0.0, 1.0, -20.0, -12.0, 15.0), (-10.0, -20.0), (-4.0, -12.0), (5.0, 15.0)),
    ((-10.0, -4.0, 5.0, 0.0, 1.0, -20.0), (-10.0, -20.0), (-4.0, -4.0), (5.0, 5.0)),         # Wzb, Wxb not given
    ((-10.0, -4.0, 5.0, 0.0, 1.0, -20.0, -12.0), (-10.0, -20.0), (-4.0, -12.0), (5.0, 5.0)),  # Wxb not given
    ((-10.0, -4.0, 5.0, 0.25, 0.75), (-10.0, -10.0), (-4.0, -4.0), (5.0, 5.0)),               # no end values
    ((-10.0, -4.0, 5.0), (-10.0, -10.0), (-4.0, -4.0), (5.0, 5.0)),                           # uniform
])
def test_3d_end_values_default_to_start_values(load, wy, wz, wx):
    _cantilever(3, load)
    a, b = (load[3], load[4]) if len(load) > 3 else (0.0, 1.0)
    assert ops.nodeReaction(1, 1) == pytest.approx(-_resultant(*wx, a, b), rel=1e-10)
    assert ops.nodeReaction(1, 2) == pytest.approx(-_resultant(*wy, a, b), rel=1e-10)
    assert ops.nodeReaction(1, 3) == pytest.approx(-_resultant(*wz, a, b), rel=1e-10)
    if (a, b) == (0.0, 1.0):
        assert ops.nodeDisp(2, 2) == pytest.approx(_tip(*wy, E * Iz), rel=1e-10)
        assert ops.nodeDisp(2, 3) == pytest.approx(_tip(*wz, E * Iy), rel=1e-10)
