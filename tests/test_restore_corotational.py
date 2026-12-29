"""restore() of beam elements that use a Corotational transformation.

A model is loaded, saved, restored into an empty model and loaded further.
The result must be the same as for a model that was never saved.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

E, G, A, I, Av, L = 200.0e6, 77.0e6, 0.02, 1.5e-4, 0.016, 3.0

ELEMENTS = {
    "ModElasticBeam2d": (2, lambda: ops.element(
        "ModElasticBeam2d", 1, 1, 2, A, E, I, 4.0, 4.0, 2.0, 1)),
    "ElasticTimoshenkoBeam2d": (2, lambda: ops.element(
        "ElasticTimoshenkoBeam", 1, 1, 2, E, G, A, I, Av, 1,
        "-geomNonlinear")),
    "ElasticTimoshenkoBeam3d": (3, lambda: ops.element(
        "ElasticTimoshenkoBeam", 1, 1, 2, E, G, A, 2 * I, I, I, Av, Av, 1,
        "-geomNonlinear")),
}


def empty_model(ndm):
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", 3 if ndm == 2 else 6)


def build(name):
    ndm, add_element = ELEMENTS[name]
    empty_model(ndm)
    if ndm == 2:
        ops.node(1, 0.0, 0.0)
        ops.node(2, 0.0, L)
        ops.fix(1, 1, 1, 1)
        ops.geomTransf("Corotational", 1)
        load = [2000.0, -500.0, 10.0]
    else:
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, 0.0, 0.0, L)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.geomTransf("Corotational", 1, 1.0, 0.0, 0.0)
        load = [2000.0, 1000.0, -500.0, 5.0, 10.0, 3.0]
    add_element()
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, *load)


def analyze(steps):
    ops.wipeAnalysis()
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 50)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    assert ops.analyze(steps) == 0


def state():
    return list(ops.nodeDisp(2)) + list(ops.eleResponse(1, "forces"))


@pytest.mark.parametrize("name", list(ELEMENTS))
def test_restore_and_continue(name, tmp_path):
    build(name)
    analyze(10)
    expected = state()

    build(name)
    analyze(5)
    ops.database("File", str(tmp_path / "db"))
    ops.save(1)

    empty_model(ELEMENTS[name][0])
    ops.database("File", str(tmp_path / "db"))
    ops.restore(1)
    analyze(5)

    assert state() == pytest.approx(expected, rel=1.0e-8, abs=1.0e-8)
    ops.wipe()
