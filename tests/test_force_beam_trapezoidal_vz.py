"""Section shear Vz of the 3D forceBeamColumn below a trapezoidal element load."""
import pytest

try:
    import opensees as ops
except ImportError:
    import openseespy.opensees as ops

L, E, G, A, I, J = 4.0, 2.0e6, 0.75e6, 1.0, 0.015, 0.02
N_SECTIONS = 9  # Simpson: sections at x = 0, L/8, ..., L
# start value, end value, a/L, b/L
LOADS = {
    "uniform": (7.0, 7.0, 0.0, 1.0),
    "partial": (7.0, 7.0, 0.1, 0.8),
    "increasing": (0.0, 7.0, 0.0, 1.0),
    "decreasing": (7.0, 0.0, 0.2, 0.9),
    "sign change": (7.0, -3.0, 0.1, 0.8),
}


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def _analyze(direction, load, fix2):
    """Beam fixed at node 1 with a load in local y or z; Iy = Iz and equal shear stiffnesses."""
    w1, w2, a, b = load
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, *[1] * 6)
    ops.fix(2, *fix2)
    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)  # local axes = global axes
    ops.section("Elastic", 1, E, A, I, I, G, J, 5.0 / 6.0, 5.0 / 6.0)
    ops.beamIntegration("Simpson", 1, 1, N_SECTIONS)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    first, last = ((w1, 0.0), (w2, 0.0)) if direction == "y" else ((0.0, w1), (0.0, w2))
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", *first, 0.0, a, b, *last, 0.0)
    ops.system("FullGeneral")
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.test("NormUnbalance", 1e-9, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static", "-noWarnings")
    assert ops.analyze(1) == 0


def _sections():
    # P, Mz, Vy, My, Vz, T
    return [ops.eleResponse(1, "section", i, "force") for i in range(1, N_SECTIONS + 1)]


CANTILEVER, PROPPED = (0,) * 6, (0, 1, 1, 0, 0, 0)


@pytest.mark.parametrize("name", LOADS)
def test_vz_from_statics(name):
    """Cantilever: Vz equals the load between the section and the free end."""
    w1, w2, a, b = LOADS[name]
    _analyze("z", LOADS[name], CANTILEVER)
    c = (b - a) * L
    for i, force in enumerate(_sections()):
        s = min(max(i * L / (N_SECTIONS - 1) - a * L, 0.0), c)  # loaded length left of the section
        exact = 0.5 * (w1 + w2) * c - (w1 * s + 0.5 * (w2 - w1) * s * s / c)
        assert force[4] == pytest.approx(exact, abs=1e-9)


@pytest.mark.parametrize("fix2", [CANTILEVER, PROPPED], ids=["cantilever", "propped"])
@pytest.mark.parametrize("name", LOADS)
def test_same_response_in_y_and_z(name, fix2):
    """The same load in local y and in local z gives the same displacements and section forces."""
    _analyze("y", LOADS[name], fix2)
    uy, ry = ops.nodeDisp(2, 2), ops.nodeDisp(2, 6)
    y = _sections()
    _analyze("z", LOADS[name], fix2)
    assert ops.nodeDisp(2, 3) == pytest.approx(uy, rel=1e-9, abs=1e-15)
    assert ops.nodeDisp(2, 5) == pytest.approx(-ry, rel=1e-9, abs=1e-15)
    for in_y, in_z in zip(y, _sections()):
        assert in_z[4] == pytest.approx(-in_y[2], abs=1e-9)  # Vz = -Vy
        assert in_z[3] == pytest.approx(-in_y[1], abs=1e-9)  # My = -Mz
