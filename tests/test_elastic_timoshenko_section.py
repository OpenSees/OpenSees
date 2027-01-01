"""ElasticTimoshenkoBeam defined by a section.

A section without shear stiffness has no shear deformation, so the element
must bend like elasticBeamColumn with the same section. A section with a G but
no shear area uses its whole area.
"""
import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


E, G, B, D, L, H = 200.0e3, 77.0e3, 300.0, 600.0, 8000.0, 10.0e3
A, IZ, IY = B * D, B * D**3 / 12, D * B**3 / 12
BENDING = H * L**3 / (3 * E * IZ)


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def _tip(element, dim, section, properties=(1,), parameters=()):
    """Tip deflection of a cantilever of four elements under a transverse load"""
    ops.wipe()
    ops.model("basic", "-ndm", dim, "-ndf", 3 if dim == 2 else 6)
    for k in range(5):
        ops.node(k + 1, k * L / 4, *([0.0] * (dim - 1)))
    ops.fix(1, *([1] * (3 if dim == 2 else 6)))
    ops.geomTransf("Linear", 1, *([] if dim == 2 else [0.0, 0.0, 1.0]))
    if section == "Fiber":
        ops.uniaxialMaterial("Elastic", 1, E)
        ops.section("Fiber", 1, *([] if dim == 2 else ["-GJ", 1.0e14]))
        ops.patch("rect", 1, 100, 1 if dim == 2 else 50, -D / 2, -B / 2, D / 2, B / 2)
    else:
        ops.section("Elastic", 1, *section)
    for k in range(1, 5):
        ops.element(element, k, k, k + 1, *properties, 1)
    for name, value in parameters:
        ops.setParameter("-val", value, "-ele", 1, 2, 3, 4, name)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(5, 0.0, H, *([0.0] * (1 if dim == 2 else 4)))
    ops.system("BandGeneral")
    ops.numberer("RCM")
    ops.constraints("Plain")
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    return ops.nodeDisp(5, 2)


@pytest.mark.parametrize("dim,section", [(2, (E, A, IZ)), (2, "Fiber"), (3, "Fiber")])
def test_section_without_shear_stiffness(dim, section):
    tip = _tip("ElasticTimoshenkoBeam", dim, section)
    assert tip == pytest.approx(_tip("elasticBeamColumn", dim, section), rel=1e-6)
    assert tip == pytest.approx(BENDING, rel=1e-3)


def test_section_with_g_uses_its_whole_area():
    tip = _tip("ElasticTimoshenkoBeam", 3, (E, A, IZ, IY, G, 1.0e9))
    assert tip == pytest.approx(BENDING + H * L / (G * A), rel=1e-6)


@pytest.mark.parametrize("dim,section", [
    (2, (E, A, IZ, G, 5 / 6)), (3, (E, A, IZ, IY, G, 1.0e9, 5 / 6, 5 / 6))])
def test_section_with_shear_area(dim, section):
    tip = _tip("ElasticTimoshenkoBeam", dim, section)
    assert tip == pytest.approx(BENDING + H * L / (G * A * 5 / 6), rel=1e-6)


@pytest.mark.parametrize("dim", [2, 3])
def test_shear_stiffness_set_later(dim):
    """Such a section leaves G = 1, so Avy is the shear stiffness"""
    tip = _tip("ElasticTimoshenkoBeam", dim, "Fiber", parameters=(("Avy", G * A),))
    assert tip == pytest.approx(BENDING + H * L / (G * A), rel=1e-3)


@pytest.mark.parametrize("dim,properties", [
    (2, (E, G, A, IZ, 0.0)), (3, (E, G, A, 1.0e9, IY, IZ, 0.0, 0.0))])
def test_zero_shear_area_means_no_shear_deformation(dim, properties):
    tip = _tip("ElasticTimoshenkoBeam", dim, "Fiber", properties)
    assert tip == pytest.approx(BENDING, rel=1e-6)
