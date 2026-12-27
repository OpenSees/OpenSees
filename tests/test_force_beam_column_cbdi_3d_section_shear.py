"""forceBeamColumnCBDI and forceBeamColumnCSBDI in 3d: the shear forces of the sections.

The section forces of a cantilever follow from equilibrium alone. A beam with the same
properties in both planes must deflect by the same amount in y and in z.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


L, E, A, I, G = 10.0, 2.0e4, 10.0, 1.0, 8.0e3
LOAD = 0.4
POINTS = [0.5 * (1.0 + x) for x in (-1.0, -((3.0 / 7.0) ** 0.5), 0.0, (3.0 / 7.0) ** 0.5, 1.0)]
ELEMENTS = ["forceBeamColumnCBDI", "forceBeamColumnCSBDI"]
LOADS = ["tip", "uniform", "partial", "point"]
P, MZ, VY, MY, VZ, T = range(6)


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def _analyze(element, plane, load, compression=0.0, roller=False, shear_area=0.2):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    if roller:
        ops.fix(2, 0, 1, 1, 0, 0, 0)
    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
    ops.section("Elastic", 1, E, A, I, I, G, 2.0 * I, shear_area, shear_area)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.element(element, 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    q = (LOAD, 0.0) if plane == "y" else (0.0, LOAD)
    if load == "tip":
        ops.load(2, -compression, *q, 0.0, 0.0, 0.0)
    else:
        ops.load(2, -compression, 0.0, 0.0, 0.0, 0.0, 0.0)
        if load == "uniform":
            ops.eleLoad("-ele", 1, "-type", "-beamUniform", *q)
        elif load == "partial":
            ops.eleLoad("-ele", 1, "-type", "-beamUniform", *q, 0.0, 0.1, 0.6)
        else:
            ops.eleLoad("-ele", 1, "-type", "-beamPoint", *q, 0.3)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-10, 50)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0


def _statics(load, x):
    """The resultant of the load beyond x, and its moment about x."""
    if load == "tip":
        return LOAD, LOAD * (L - x)
    if load == "point":
        return (LOAD, LOAD * (0.3 * L - x)) if x <= 0.3 * L else (0.0, 0.0)
    a, b = (0.0, L) if load == "uniform" else (0.1 * L, 0.6 * L)
    a = min(max(a, x), b)
    return LOAD * (b - a), LOAD * (b - a) * (0.5 * (a + b) - x)


@pytest.mark.parametrize("load", LOADS)
@pytest.mark.parametrize("plane", ["y", "z"])
@pytest.mark.parametrize("element", ELEMENTS)
def test_section_forces_of_a_cantilever(element, plane, load):
    _analyze(element, plane, load)
    for k, xi in enumerate(POINTS):
        force = ops.eleResponse(1, "section", k + 1, "force")
        shear, moment = _statics(load, xi * L)
        if plane == "z":
            force = [force[MY], force[VZ]]
            shear, moment = -shear, -moment
        else:
            force = [force[MZ], force[VY]]
        assert force == pytest.approx([moment, shear], abs=1.0e-8)
    # the sections are elastic; the axial value contains the shortening by the deflection
    assert ops.eleResponse(1, "plasticDeformation")[1:] == pytest.approx([0.0] * 5, abs=1.0e-7)


@pytest.mark.parametrize("compression", [0.0, 300.0])
@pytest.mark.parametrize("load", LOADS)
@pytest.mark.parametrize("element", ELEMENTS)
def test_both_planes_deflect_by_the_same_amount(element, load, compression):
    _analyze(element, "y", load, compression)
    y = ops.nodeDisp(2, 2)
    _analyze(element, "z", load, compression)
    assert ops.nodeDisp(2, 3) == pytest.approx(y, rel=1.0e-7)


@pytest.mark.parametrize("load", ["uniform", "partial", "point"])
@pytest.mark.parametrize("plane", ["y", "z"])
@pytest.mark.parametrize("element", ELEMENTS)
def test_reaction_of_a_propped_beam(element, plane, load):
    # forceBeamColumn has the same sections; its Wz of a partial load is left out here
    dof = 2 if plane == "y" else 3
    _analyze("forceBeamColumn", "y", load, roller=True, shear_area=0.01)
    ops.reactions()
    reference = ops.nodeReaction(2, 2)
    _analyze(element, plane, load, roller=True, shear_area=0.01)
    ops.reactions()
    assert ops.nodeReaction(2, dof) == pytest.approx(reference, rel=1.0e-5)


def _analyze_columns(ndm, plane, axial, lateral):
    """The compression first, then the lateral force."""
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    force = [0.0] * (3 * (ndm - 1))
    force[0] = -axial
    ops.load(2, *force)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-7, 60)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    ops.loadConst("-time", 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    dof = 3 if plane == "z" else 2
    force = [0.0] * (3 * (ndm - 1))
    force[dof - 1] = lateral
    ops.load(2, *force)
    return dof


def _pushover(ndm, element, shear, plane, axial, steps):
    """The lateral force of a steel column at a drift of 3 %."""
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", 3 * (ndm - 1))
    ops.node(1, *[0.0] * ndm)
    ops.node(2, 3.0, *[0.0] * (ndm - 1))
    ops.fix(1, *[1] * (3 * (ndm - 1)))
    ops.geomTransf("Linear", 1, *([0.0, 0.0, 1.0] if ndm == 3 else []))
    ops.uniaxialMaterial("Steel01", 1, 3.0e5, 2.0e8, 0.02)
    ops.section("Fiber", 1, *(["-GJ", 1.0e4] if ndm == 3 else []))
    ops.patch("rect", 1, 20, 20, -0.1, -0.1, 0.1, 0.1)
    if shear:
        ops.uniaxialMaterial("Elastic", 2, 2.0e4)
        ops.section("Aggregator", 2, 2, "Vy", *([2, "Vz"] if ndm == 3 else []), "-section", 1)
    ops.beamIntegration("Lobatto", 1, 2 if shear else 1, 5)
    ops.element(element, 1, 1, 2, 1, 1)
    dof = _analyze_columns(ndm, plane, axial, 1.0)
    ops.integrator("DisplacementControl", 2, dof, 0.09 / steps)
    assert ops.analyze(steps) == 0
    return ops.getTime()


@pytest.mark.parametrize("steps", [10, 30])
@pytest.mark.parametrize("axial", [0.0, 2000.0, 4000.0])
@pytest.mark.parametrize("plane", ["y", "z"])
@pytest.mark.parametrize("shear", [False, True])
@pytest.mark.parametrize("element", ELEMENTS)
def test_yielding_column_equals_that_of_the_2d_element(element, shear, plane, axial, steps):
    reference = _pushover(2, element, shear, "y", axial, steps)
    assert _pushover(3, element, shear, plane, axial, steps) == pytest.approx(reference, rel=1.0e-6)


@pytest.mark.parametrize("element", ELEMENTS)
def test_column_whose_section_has_only_the_shear_of_its_own_plane(element):
    deflection = []
    for plane, codes in (("y", "P Mz Vy My T"), ("z", "P Mz My Vz T")):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
        stiffness = {"P": E * A, "Mz": E * I, "My": E * I, "Vy": 0.2 * G * A, "Vz": 0.2 * G * A, "T": 2.0 * G * I}
        parts = []
        for k, code in enumerate(codes.split(), 1):
            ops.uniaxialMaterial("Elastic", k, stiffness[code])
            parts += [k, code]
        ops.section("Aggregator", 1, *parts)
        ops.beamIntegration("Lobatto", 1, 1, 5)
        ops.element(element, 1, 1, 2, 1, 1)
        dof = _analyze_columns(3, plane, 300.0, LOAD)
        assert ops.analyze(1) == 0
        deflection.append(ops.nodeDisp(2, dof))
    assert deflection[1] == pytest.approx(deflection[0], rel=1.0e-7)
