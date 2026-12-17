"""Regression for ElasticTimoshenkoBeam geometric stiffness selection.

Before June 2022 the transformation selected internal geometric stiffness.
Explicit -geomNonlinear still overrides Linear; -geomLinear explicitly
requests the opposite. Verify the physical response, not only the parser.
"""
import math

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


E, G, A, I, J = 200000.0, 80000.0, 0.02, 1.5e-4, 3.0e-4
AV, L, H, NEL = 0.8 * A, 3.0, 0.01, 8
PE = math.pi**2 * E * I / (4 * L**2)
PCR = PE / (1 + PE / (G * AV))
P = 0.3 * PCR
D0 = H * L**3 / (3 * E * I) + H * L / (G * AV)


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def _model(dim, transf, option=None, by_section=False, cmass=False):
    ops.wipe()
    ops.model("basic", "-ndm", dim, "-ndf", 3 if dim == 2 else 6)
    for i in range(NEL + 1):
        x = i * L / NEL
        ops.node(i + 1, *((x, 0.0) if dim == 2 else (x, 0.0, 0.0)))
    ops.fix(1, *([1] * (3 if dim == 2 else 6)))
    if dim == 2:
        ops.geomTransf(transf, 1)
        properties = (E, G, A, I, AV)
        if by_section:
            ops.section("Elastic", 1, E, A, I, G, AV / A)
    else:
        ops.geomTransf(transf, 1, 0.0, 0.0, 1.0)
        properties = (E, G, A, J, I, I, AV, AV)
        if by_section:
            ops.section("Elastic", 1, E, A, I, I, G, J, AV / A, AV / A)
    for i in range(1, NEL + 1):
        args = ["ElasticTimoshenkoBeam", i, i, i + 1,
                *((1,) if by_section else properties), 1, "-mass", 0.8]
        if cmass:
            args.append("-cMass")
        if option is not None:
            args.append(option)
        ops.element(*args)


def _setup():
    ops.wipeAnalysis()
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-12, 30)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _load(dim, tag, axial, lateral):
    ops.timeSeries("Linear", tag)
    ops.pattern("Plain", tag, tag)
    ops.load(NEL + 1, axial, lateral, *([0.0] * (1 if dim == 2 else 4)))


def _gravity(dim, p):
    _setup()
    _load(dim, 1, -p, 0.0)
    assert ops.analyze(1) == 0
    ops.loadConst("-time", 0.0)


def _lateral(dim):
    _load(dim, 2, 0.0, H)
    assert ops.analyze(1) == 0
    return ops.nodeDisp(NEL + 1, 2)


def _response(dim, transf, option, by_section, p):
    _model(dim, transf, option, by_section)
    _gravity(dim, p)
    return _lateral(dim)


@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize("by_section", [False, True])
def test_default_and_explicit_geometry(dim, by_section):
    linear = _response(dim, "Linear", None, by_section, P)
    auto = _response(dim, "PDelta", None, by_section, P)
    enabled_linear = _response(dim, "Linear", "-geomNonlinear", by_section, P)
    enabled_pdelta = _response(dim, "PDelta", "-geomNonlinear", by_section, P)
    disabled = _response(dim, "PDelta", "-geomLinear", by_section, P)
    unloaded = _response(dim, "PDelta", None, by_section, 0.0)
    corot = _response(dim, "Corotational", None, by_section, P)

    assert linear == pytest.approx(D0, rel=1e-9)
    assert unloaded == pytest.approx(D0, rel=1e-9)
    assert disabled == pytest.approx(linear, rel=1e-9)
    assert auto == pytest.approx(enabled_pdelta, rel=1e-9)
    assert auto == pytest.approx(enabled_linear, rel=1e-9)
    assert auto == pytest.approx(corot, rel=1e-9)
    # Independent small-displacement Timoshenko beam-column solution
    # for a dead axial load P and transverse tip force H.
    k = math.sqrt(P / (E * I * (1 - P / (G * AV))))
    exact = H / P * (math.tan(k * L) / (k * (1 - P / (G * AV))) - L)
    assert auto == pytest.approx(exact, rel=2e-3)
    assert auto > 1.2 * linear


@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize("transf,option", [
    ("PDelta", None),
    ("Linear", "-geomNonlinear"),
    ("PDelta", "-geomLinear"),
])
@pytest.mark.parametrize("cmass", [False, True])
def test_serialization_preserves_geometry(dim, transf, option, cmass, tmp_path):
    db = str(tmp_path / "timoshenko")
    _model(dim, transf, option, cmass=cmass)
    _gravity(dim, P)
    ops.database("File", db)
    ops.save(1)
    original = _lateral(dim)

    ops.wipe()
    ops.model("basic", "-ndm", dim, "-ndf", 3 if dim == 2 else 6)
    ops.database("File", db)
    ops.restore(1)
    assert sorted(ops.getEleTags()) == list(range(1, NEL + 1))
    _setup()
    restored = _lateral(dim)
    assert restored == pytest.approx(original, rel=1e-9)
