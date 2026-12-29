"""Elastic sections must start without an active sensitivity parameter.

The sections did not initialize parameterID, so that a new section could use the
value left in memory, for example by a section of an earlier model. The
sensitivity to the load then contained that to E, A or another section property.
"""
import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

SECTIONS = {
    "ElasticSection2d": (2, (1, 1000.0, 1.0, 1.0)),
    "ElasticSection3d": (3, (1, 1000.0, 1.0, 1.0, 1.0, 400.0, 1.0)),
    "ElasticShearSection3d": (3, (1, 1000.0, 1.0, 1.0, 1.0, 400.0, 1.0, 0.8, 0.8)),
}
LOAD = 2.0


def _tip_sensitivity(section, section_parameter):
    """Cantilever with a tip load: derivative of the tip displacement."""
    ndm, args = SECTIONS[section]
    ndf = 3 * (ndm - 1)
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", ndf)
    ops.node(1, *[0.0] * ndm)
    ops.node(2, 3.0, *[0.0] * (ndm - 1))
    ops.fix(1, *[1] * ndf)
    ops.section("Elastic", *args)
    ops.geomTransf("Linear", 1, *([0.0, 0.0, 1.0] if ndm == 3 else []))
    ops.beamIntegration("Legendre", 1, 1, 2)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, LOAD, *[0.0] * (ndf - 2))
    if section_parameter:
        ops.parameter(1, "element", 1, "E")
    else:
        ops.parameter(1, "loadPattern", 1, "loadAtNode", 2, 2)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-10, 10)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static", "-noWarnings")
    ops.sensitivityAlgorithm("-computeAtEachStep")
    assert ops.analyze(1) == 0
    return ops.nodeDisp(2, 2), ops.sensNodeDisp(2, 2, 1)


@pytest.mark.parametrize("section", SECTIONS)
def test_no_active_parameter_in_new_section(section):
    for _ in range(50):
        disp, by_e = _tip_sensitivity(section, True)  # leaves an active parameter in freed memory
        if section != "ElasticShearSection3d":  # there the shear part does not depend on E
            assert by_e == pytest.approx(-disp / 1000.0, rel=1e-8)
        disp, by_load = _tip_sensitivity(section, False)
        assert by_load == pytest.approx(disp / LOAD, rel=1e-8)
    ops.wipe()
