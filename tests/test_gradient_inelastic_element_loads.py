"""Element loads (eleLoad) of gradientInelasticBeamColumn, 2D and 3D.

lc = 0 reduces the element to a classical force-based element, so it is compared
with beam theory and with forceBeamColumn. For lc > 0 the closed-form solution of
the nonlocal strain equation, e - lc^2/2 e'' = eps (e = eps at the ends), is used.
"""
import math

import pytest

try:
    import opensees as ops
except ImportError:
    import openseespy.opensees as ops

L, EA, EI, W, WA = 4.0, 2.0e6, 3.0e4, -12.0, 5.0
GI, FBC = "gradientInelasticBeamColumn", "forceBeamColumn"


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def _element(kind, lc=0.0, n=5):
    ops.beamIntegration("Simpson", 1, 1, n)
    ops.element(kind, 1, 1, 2, 1, 1, *([lc] if kind == GI else []))


def _solve(steps=1, target=1.0):
    ops.system("FullGeneral")
    ops.constraints("Plain")
    ops.numberer("Plain")
    # not NormDispIncr: a load without end moments gives no unbalance at free rotations until the
    # element is updated, so the first displacement increment is zero and the test would pass at once
    ops.test("NormUnbalance", 1e-8, 50)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", target / steps)
    ops.analysis("Static")
    return ops.analyze(steps)


def _model2d(kind, fix2, lc=0.0, n=5, transf="Linear", angle=0.0, shear=False, fiber=False):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L * math.cos(angle), L * math.sin(angle))
    ops.fix(2, *fix2)
    ops.geomTransf(transf, 1)
    if fiber:
        ops.uniaxialMaterial("Steel01", 1, 300.0e3, 200.0e6, 0.02)
        ops.section("Fiber", 1)
        ops.patch("rect", 1, 20, 1, -0.1, -0.05, 0.1, 0.05)
    elif shear:
        ops.section("Elastic", 1, 1.0, EA, EI, EA / 2.6, 5.0 / 6.0)
    else:
        ops.section("Elastic", 1, 1.0, EA, EI)
    _element(kind, lc, n)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)


def test_simply_supported_uniform():
    _model2d(GI, (0, 1, 0))
    ops.fix(1, 1, 1, 0)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", W, WA)
    assert _solve() == 0
    assert ops.nodeDisp(1, 3) == pytest.approx(W * L**3 / 24 / EI, rel=1e-9)
    assert ops.nodeDisp(2, 3) == pytest.approx(-W * L**3 / 24 / EI, rel=1e-9)
    assert ops.nodeDisp(2, 1) == pytest.approx(WA * L**2 / 2 / EA, rel=1e-9)
    f = [-WA * L, -W * L / 2, 0.0, 0.0, -W * L / 2, 0.0]
    assert ops.eleResponse(1, "force") == pytest.approx(f, abs=1e-8)
    assert ops.eleResponse(1, "localForce") == pytest.approx(f, abs=1e-8)
    assert ops.eleResponse(1, "section", 3, "force") == pytest.approx([WA * L / 2, -W * L**2 / 8], rel=1e-8)


def test_fixed_ends_uniform():
    """The nodes do not move, so the element state depends on the load only."""
    _model2d(GI, (1, 1, 1))
    ops.fix(1, 1, 1, 1)
    ops.node(3, 0.0, 1.0)  # one free dof elsewhere
    ops.fix(3, 0, 1, 1)
    ops.uniaxialMaterial("Elastic", 9, 1.0)
    ops.element("zeroLength", 9, 1, 3, "-mat", 9, "-dir", 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", W, WA)
    ops.load(3, 1.0, 0.0, 0.0)
    for k in (1, 2, 3):
        assert _solve() == 0
        f = [-WA * L / 2, -W * L / 2, -W * L**2 / 12, -WA * L / 2, -W * L / 2, W * L**2 / 12]
        assert ops.eleResponse(1, "force") == pytest.approx([k * x for x in f], rel=1e-7)
    ops.remove("loadPattern", 1)
    assert _solve() == 0
    assert ops.eleResponse(1, "force") == pytest.approx([0.0] * 6, abs=1e-6)


@pytest.mark.parametrize("lc", [0.4, 1.0])
def test_nonlocal_closed_form(lc):
    _model2d(GI, (0, 1, 0), lc=lc, n=81)
    ops.fix(1, 1, 1, 0)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", W)
    assert _solve() == 0
    s = lc / math.sqrt(2.0)
    exact = W / EI / 2 * (L**3 / 12 - lc**2 / 2 * (L - 2 * s * math.tanh(L / 2 / s)))
    assert ops.nodeDisp(1, 3) == pytest.approx(exact, rel=1e-3)
    assert ops.eleResponse(1, "section", 41, "force")[1] == pytest.approx(-W * L**2 / 8, rel=1e-7)


LOADS_2D = {
    "uniform": ("-beamUniform", W, WA),
    "partial": ("-beamUniform", W, WA, 0.2, 0.7),
    "trapezoidal": ("-beamUniform", W, WA, 0.1, 0.8, 2.5 * W, -WA),
    "point": ("-beamPoint", W, 0.3, WA),
    "moment": ("-beamUniformMoment", 9.0),
}
FIX_2D = {"cantilever": ((1, 1, 1), (0, 0, 0)), "propped": ((1, 1, 1), (0, 1, 0)), "simple": ((1, 1, 0), (0, 1, 0))}


def _state(ndf, sections=5, flip_vy=False):
    """flip_vy: the element takes the section force Vy with the sign opposite to forceBeamColumn."""
    out = [ops.nodeDisp(n, d) for n in (1, 2) for d in range(1, ndf + 1)] + list(ops.eleResponse(1, "force"))
    for i in range(1, sections + 1):
        s = list(ops.eleResponse(1, "section", i, "force"))
        if flip_vy and len(s) in (3, 6):  # P, Mz, Vy(, My, Vz, T)
            s[2] = -s[2]
        out += s
    return out


@pytest.mark.parametrize("load", LOADS_2D)
@pytest.mark.parametrize("fix", FIX_2D)
@pytest.mark.parametrize("transf", ["Linear", "PDelta", "Corotational"])
@pytest.mark.parametrize("shear", [False, True])
def test_matches_force_beam_2d(load, fix, transf, shear):
    res = []
    for kind in (FBC, GI):
        _model2d(kind, FIX_2D[fix][1], transf=transf, angle=0.0 if fix != "cantilever" else 0.6, shear=shear)
        ops.fix(1, *FIX_2D[fix][0])
        ops.eleLoad("-ele", 1, "-type", *LOADS_2D[load])
        assert _solve(2) == 0
        res.append(_state(3, flip_vy=kind == GI))
    assert max(map(abs, res[0])) > 1.0
    assert res[1] == pytest.approx(res[0], rel=1e-6, abs=1e-7)


LOADS_3D = {
    "uniform": ("-beamUniform", W, 7.0, WA),
    "partial": ("-beamUniform", W, 7.0, WA, 0.2, 0.7),
    "trapezoidal": ("-beamUniform", W, 7.0, WA, 0.1, 0.8, 2 * W, -3.0, 2 * WA),
    "point": ("-beamPoint", W, 7.0, 0.3, WA),
}


@pytest.mark.parametrize("load", LOADS_3D)
@pytest.mark.parametrize("fix", ["cantilever", "propped"])
@pytest.mark.parametrize("transf", ["Linear", "PDelta"])
@pytest.mark.parametrize("shear", [False, True])
def test_matches_force_beam_3d(load, fix, transf, shear):
    if shear and load == "trapezoidal":
        pytest.skip("forceBeamColumn 3D has a wrong Vz below a trapezoidal load; see test_trapezoidal_vz_3d")
    res = []
    for kind in (FBC, GI):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, *[1] * 6)
        ops.fix(2, *((0, 1, 1, 0, 0, 0) if fix == "propped" else [0] * 6))
        ops.geomTransf(transf, 1, 0.0, 0.0, 1.0)  # local axes = global axes
        ops.section("Elastic", 1, 1.0, EA, EI, 2 * EI, 0.4, EI, *([EA, 0.75 * EA] if shear else []))
        _element(kind)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.eleLoad("-ele", 1, "-type", *LOADS_3D[load])
        assert _solve(2) == 0
        res.append(_state(6, flip_vy=kind == GI))
    assert res[1] == pytest.approx(res[0], rel=1e-6, abs=1e-7)
    if transf == "Linear":
        # localForce order: N, My, Mz, Vy, Vz, T
        g, l = ops.eleResponse(1, "force"), ops.eleResponse(1, "localForce")
        order = (0, 4, 5, 1, 2, 3)
        assert l == pytest.approx([g[i] for i in order] + [g[6 + i] for i in order], abs=1e-7)


def test_local_force_3d_nodal_load():
    """localForce has the signs of the global end forces when the local and global axes coincide."""
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, *[1] * 6)
    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
    ops.section("Elastic", 1, 1.0, EA, EI, 2 * EI, 0.4, EI)
    _element(GI)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 3.0, -5.0, 7.0, 0.0, 0.0, 0.0)
    assert _solve() == 0
    f = ops.eleResponse(1, "localForce")  # N, My, Mz, Vy, Vz, T
    assert f == pytest.approx([-3.0, 7.0 * L, 5.0 * L, 5.0, -7.0, 0.0, 3.0, 0.0, 0.0, -5.0, 7.0, 0.0], abs=1e-6)


def test_trapezoidal_vz_3d():
    """Cantilever: Vz at a section equals the load between the section and the free end."""
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, *[1] * 6)
    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
    ops.section("Elastic", 1, 1.0, EA, EI, 2 * EI, 0.4, EI, EA, 0.75 * EA)
    _element(GI)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", 0.0, 7.0, 0.0, 0.1, 0.8, 0.0, -3.0, 0.0)
    assert _solve() == 0
    slope = -10.0 / (0.7 * L)
    for i, x in enumerate((0.0, 1.0, 2.0, 3.0, 4.0), 1):
        s = min(max(x - 0.1 * L, 0.0), 0.7 * L)
        exact = 0.7 * L * 2.0 - (7.0 * s + slope * s * s / 2)
        assert ops.eleResponse(1, "section", i, "force")[4] == pytest.approx(exact, abs=1e-8)


@pytest.mark.parametrize("max_iter", [9, 50])
def test_large_step_is_subdivided(max_iter):
    """Fixed-fixed beam yielding in one load step gives the same moments as in 20 steps."""
    res = []
    for steps in (20, 1):
        _model2d(GI, (1, 1, 1), n=11, fiber=True)
        ops.remove("ele", 1)
        ops.element(GI, 1, 1, 2, 1, 1, 0.0, "-iter", max_iter, 1e-10, 1e-8)
        ops.fix(1, 1, 1, 1)
        ops.node(3, 0.0, 1.0)  # one free dof elsewhere
        ops.fix(3, 0, 1, 1)
        ops.uniaxialMaterial("Elastic", 9, 1.0)
        ops.element("zeroLength", 9, 1, 3, "-mat", 9, "-dir", 1)
        ops.load(3, 1.0, 0.0, 0.0)
        ops.eleLoad("-ele", 1, "-type", "-beamUniform", -190.0)
        assert _solve(steps) == 0
        res.append(ops.eleResponse(1, "force"))
    assert 200.0 < res[0][2] < 190.0 * L**2 / 12 * 0.995  # past yield
    assert res[1] == pytest.approx(res[0], rel=1e-4, abs=1e-6)


@pytest.mark.parametrize("lc", [0.0, 0.5])
def test_yielding_equilibrium_and_steps(lc):
    """Cantilever loaded past yield: step size does not matter, statics holds."""
    tip = []
    for steps in (20, 40):
        _model2d(GI, (0, 0, 0), lc=lc, n=11, fiber=True)
        ops.fix(1, 1, 1, 1)
        ops.eleLoad("-ele", 1, "-type", "-beamUniform", -45.0)
        assert _solve(steps) == 0
        assert ops.eleResponse(1, "force")[2] == pytest.approx(45.0 * L**2 / 2, rel=1e-7)
        assert ops.eleResponse(1, "section", 1, "force")[1] == pytest.approx(-45.0 * L**2 / 2, rel=1e-6)
        tip.append(ops.nodeDisp(2, 2))
    assert tip[1] == pytest.approx(tip[0], rel=1e-5)
    if lc == 0.0:
        _model2d(FBC, (0, 0, 0), n=11, fiber=True)
        ops.fix(1, 1, 1, 1)
        ops.eleLoad("-ele", 1, "-type", "-beamUniform", -45.0)
        assert _solve(20) == 0
        assert tip[0] == pytest.approx(ops.nodeDisp(2, 2), rel=1e-6)
        elastic = -45.0 * L**4 / 8 / (200.0e6 * 0.1 * 0.2**3 / 12)
        assert abs(tip[0]) > 1.2 * abs(elastic)


def test_failed_step_is_reverted():
    """A step that fails leaves the committed state; the analysis can go on."""
    _model2d(GI, (0, 0, 0), n=11, fiber=True)
    ops.fix(1, 1, 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", -45.0)
    assert _solve(10, 0.5) == 0
    ref = _state(3, 11)
    ops.test("NormUnbalance", 1e-8, 1)
    ops.integrator("LoadControl", 0.5)
    assert ops.analyze(1) != 0
    assert _state(3, 11) == pytest.approx(ref, rel=1e-6, abs=1e-8)
    assert _solve(10, 0.5) == 0
    assert ops.eleResponse(1, "force")[2] == pytest.approx(45.0 * L**2 / 2, rel=1e-7)
