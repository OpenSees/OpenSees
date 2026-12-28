"""sensSectionForce returns one number, the DDM sensitivity of the requested section force, checked against
central finite differences of sectionForce. It used to return a list of all the values starting at the
requested one, reading past the end of the section force vector for dof > 1."""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

ELE, SEC, PARAM = 1, 2, 1
E = 200.0e3


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def _propped_cantilever(E1):
    """Two elements, the first one with modulus E1: the moments are statically indeterminate and depend on E1.
    The inclined roller load gives a nonzero axial force as well."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 2.0, 0.0)
    ops.node(3, 5.0, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(3, 1, 1, 0)
    ops.geomTransf("Linear", 1)
    for ele, modulus, nodes in ((1, E1, (1, 2)), (2, E, (2, 3))):
        ops.section("Elastic", ele, modulus, 0.02, 1.0e-4)
        ops.beamIntegration("Lobatto", ele, ele, 3)
        ops.element("forceBeamColumn", ele, *nodes, 1, ele)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 30.0, -10.0, 0.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-10, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _section_force(E1, dof):
    _propped_cantilever(E1)
    assert ops.analyze(1) == 0
    return ops.sectionForce(ELE, SEC, dof)


def _run_ddm():
    _propped_cantilever(E)
    ops.parameter(PARAM, "element", ELE, "E")
    ops.sensitivityAlgorithm("-computeAtEachStep")
    assert ops.analyze(1) == 0


@pytest.mark.parametrize("dof", [1, 2])
def test_matches_finite_differences(dof):
    dE = 1.0e-4 * E
    fd = (_section_force(E + dE, dof) - _section_force(E - dE, dof)) / (2.0 * dE)
    assert abs(fd) > 1.0e-7

    _run_ddm()
    value = ops.sensSectionForce(ELE, SEC, dof, PARAM)
    assert isinstance(value, float)
    assert value == pytest.approx(fd, rel=1.0e-5)


@pytest.mark.parametrize("dof", [-1, 0, 3])
def test_dof_out_of_range(dof):
    _run_ddm()
    with pytest.raises(Exception):
        ops.sensSectionForce(ELE, SEC, dof, PARAM)
