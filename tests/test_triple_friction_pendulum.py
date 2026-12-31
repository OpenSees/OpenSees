"""
TripleFrictionPendulum: internal equilibrium, moment equilibrium and uplift.

The bearing is the example of the user manual with constant friction. In one
horizontal direction every pair of the series model is loaded monotonically
between reversals, so the force after each excursion does not depend on the
number of steps and one large step can be compared with many small ones.
"""

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

W = 1000.0                      # vertical load
KV = 1.0e6                      # vertical stiffness
MU = (0.018, 0.075, 0.16)       # friction of the inner and the outer surfaces
L = (0.36, 1.25, 1.25)          # effective radii
D = (0.1, 0.2, 0.2)             # displacement limits
UY = 0.0005


def bearing(vertical="Elastic", rotational=1.0):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 0.0, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.uniaxialMaterial(vertical, 1, KV)
    ops.uniaxialMaterial("Elastic", 2, rotational)
    for tag, mu in enumerate(MU, 1):
        ops.frictionModel("Coulomb", tag, mu)
    ops.element("TripleFrictionPendulum", 1, 1, 2, 1, 2, 3, 1, 2, 2, 2,
                *L, *D, W, UY, 1.0, 0.1, 1e-8)


def analysis(max_iter=20):
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1e-6, max_iter, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def normalized_shear(targets, steps):
    """Shear/W at each target displacement, reached in the given steps."""
    bearing()
    ops.fix(2, 0, 0, 0, 1, 1, 1)
    history, last = [0.0], 0.0
    for target in targets:
        history += [last + (target - last)*(k + 1)/steps for k in range(steps)]
        last = target
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, 0.0, -W, 0.0, 0.0, 0.0)
    ops.timeSeries("Path", 2, "-dt", 1.0, "-values", *history, last)
    ops.pattern("Plain", 2, 2)
    ops.sp(2, 1, 1.0)
    analysis()
    shear = []
    for target in targets:
        assert ops.analyze(steps) == 0
        assert ops.nodeDisp(2, 1) == pytest.approx(target, abs=1e-12)
        d = ops.eleResponse(1, "compDeformation")
        assert d[0] + d[2] + d[4] == pytest.approx(target, abs=1e-6)
        shear.append(ops.eleResponse(1, "basicForce")[1]/W)
    return shear


@pytest.mark.parametrize("targets", [
    (0.010,),
    (0.091,),
    (0.300, -0.200, 0.100),
    (0.550, -0.550, 0.550),
])
def test_large_steps(targets):
    expected = normalized_shear(targets, 1000)
    assert normalized_shear(targets, 1) == pytest.approx(expected, abs=1e-4)


def test_moment_equilibrium():
    """The rotational springs act with opposite signs on the two nodes."""
    bearing(rotational=100.0)
    ops.fix(2, 1, 1, 0, 0, 0, 0)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, 0.0, -W, 1.0, 2.0, 3.0)
    analysis()
    assert ops.analyze(1) == 0
    ops.reactions()
    reaction = [ops.nodeReaction(1, dof) for dof in (4, 5, 6)]
    assert reaction == pytest.approx([-1.0, -2.0, -3.0], abs=1e-6)


@pytest.mark.parametrize("vertical", ["Elastic", "ENT"])
def test_uplift(vertical):
    """Lift the bearing against a soft spring and lower it again."""
    bearing(vertical)
    ops.fix(2, 1, 1, 0, 1, 1, 1)
    ops.uniaxialMaterial("Elastic", 3, 100.0)
    ops.element("zeroLength", 2, 1, 2, "-mat", 3, "-dir", 3)
    ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, -W, 10.0, -W, -W)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0)
    analysis()
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 3) == pytest.approx(-W/(KV + 100.0), rel=1e-6)
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 3) == pytest.approx(0.1, rel=0.02)
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 3) == pytest.approx(-W/(KV + 100.0), rel=1e-6)


@pytest.mark.parametrize("factors", [
    (0.0, 0.01, 0.0, 0.0),
    (0.0, 0.0, 0.01, 0.0),
    (0.0, 0.0, 0.0, 0.01),
])
def test_rayleigh_damping_is_in_the_tangent(factors):
    """Without sliding the problem is linear: Newton needs one iteration."""
    bearing()
    ops.fix(2, 0, 0, 0, 1, 1, 1)
    ops.mass(2, 100.0, 100.0, 100.0, 0.0, 0.0, 0.0)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, 0.0, -W, 0.0, 0.0, 0.0)
    analysis()
    assert ops.analyze(1) == 0
    ops.loadConst("-time", 0.0)
    ops.wipeAnalysis()

    ops.rayleigh(*factors)
    ops.timeSeries("Constant", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(2, 5.0, 2.0, 0.0, 0.0, 0.0, 0.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1e-6, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    for _ in range(5):
        assert ops.analyze(1, 0.005) == 0
        assert ops.testIter() <= 2
