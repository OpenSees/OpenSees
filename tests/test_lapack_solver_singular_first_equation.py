"""The LAPACK solvers report a singular matrix even when the first pivot is zero.

FullGenLinLapackSolver, BandGenLinLapackSolver and BandSPDLinLapackSolver
returned -info+1 when the factorization failed, which is 0 (success) when LAPACK
reports the first pivot (info = 1). The analysis then went on with X holding the
right-hand side and analyze returned 0.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


SYSTEMS = ["FullGeneral", "BandGeneral", "BandSPD"]


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def _springs(k_first, k_second, system):
    # node 1 fixed; node 2 (equation 0) on a spring k_first, node 3 (equation 1) on a spring k_second
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    for n in (1, 2, 3):
        ops.node(n, 0.0)
    ops.fix(1, 1)
    ops.uniaxialMaterial("Elastic", 1, k_first)
    ops.uniaxialMaterial("Elastic", 2, k_second)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)
    ops.element("zeroLength", 2, 1, 3, "-mat", 2, "-dir", 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 1.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system(system)
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")


@pytest.mark.parametrize("system", SYSTEMS)
def test_a_zero_first_pivot_is_reported(system):
    _springs(0.0, 2.0, system)
    assert ops.analyze(1) < 0


def test_a_negative_first_pivot_is_reported_by_band_spd():
    # BandSPD factors positive definite matrices only
    _springs(-1.0, 2.0, "BandSPD")
    assert ops.analyze(1) < 0


@pytest.mark.parametrize("system", SYSTEMS)
def test_a_zero_later_pivot_is_reported(system):
    _springs(2.0, 0.0, system)
    assert ops.analyze(1) < 0


@pytest.mark.parametrize("system", SYSTEMS)
def test_a_regular_matrix_is_solved(system):
    _springs(4.0, 2.0, system)
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(3, 1) == pytest.approx(0.5, rel=1e-14)
    assert ops.nodeDisp(2, 1) == 0.0
