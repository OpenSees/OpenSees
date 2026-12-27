"""HardeningMaterial: a plastic trial that is not committed must leave no trace.

setTrialStrain computes the trial state from the committed one. Its elastic
branch used to leave the trial plastic strain and hardening variable as an
earlier trial had set them, so when one Newton iteration of a step went plastic
and the converged state was elastic, commitState committed the plastic strain
of the abandoned iteration.

Material constants in every test: E = 1, sigmaY = 1, H_iso = 0, H_kin = 0.01.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


E, FY, HISO, HKIN = 1.0, 1.0, 0.0, 0.01


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def material(tag=1):
    ops.uniaxialMaterial("Hardening", tag, E, FY, HISO, HKIN)


def test_abandoned_plastic_trial_is_not_committed():
    # a plastic trial (strain 2), then an elastic one (strain 0.5) is committed
    # (setStrain sets the trial strain and commits it): nothing plastic was
    # committed, so the stress at strain 0 is 0
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    material()
    ops.testUniaxialMaterial(1)
    ops.setTrialStrain(2.0)
    ops.setStrain(0.5)
    ops.setTrialStrain(0.0)
    assert ops.getStress() == 0.0
    assert ops.getTangent() == E


def test_committed_plastic_state_is_kept():
    # the control: a committed plastic state. At strain 2 the return mapping gives
    # plastic strain (2 - 1) / (1 + 0.01) and stress 2 - that; back at strain 0 the
    # stress is -E times the plastic strain
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    material()
    ops.testUniaxialMaterial(1)
    eps_p = (2.0 * E - FY) / (E + HISO + HKIN)
    ops.setStrain(2.0)
    assert ops.getStress() == pytest.approx(2.0 * E - E * eps_p, rel=1e-14)
    ops.setTrialStrain(0.0)
    assert ops.getStress() == pytest.approx(-E * eps_p, rel=1e-14)


def bar_beside_gap(peak):
    """A bar of the material (A = L = 1) beside a gap spring (k = 1e3) that closes at
    0.1, loaded to `peak` and back to 0 in two LoadControl steps. The first Newton
    iteration from rest sees only the bar and overshoots to u = peak; for peak > 1
    that iteration is plastic, while the converged state is elastic (bar force
    0.1 + (peak - 0.1) / 1001 < 1)."""
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 1.0)
    ops.fix(1, 1)
    material(1)
    ops.uniaxialMaterial("ElasticPPGap", 2, 1.0e3, 1.0e9, 0.1)
    ops.element("Truss", 1, 1, 2, 1.0, 1)
    ops.element("Truss", 2, 1, 2, 1.0, 2)
    ops.timeSeries("Path", 1, "-time", 0.0, 1.0, 2.0, "-values", 0.0, peak, 0.0)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1.0e-10, 50)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


@pytest.mark.parametrize("peak", [0.8, 1.5, 2.0, 3.0, 5.0])
def test_bar_returns_to_rest_after_an_elastic_cycle(peak):
    # the bar never yields at equilibrium, so it returns to u = 0 with no force.
    # Before the fix: u = 0.100889 and bar force -0.889 at peak 2, no convergence at 3
    bar_beside_gap(peak)
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 1) == pytest.approx(0.1 + (peak - 0.1) / 1001.0, rel=1e-10)
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 1) == pytest.approx(0.0, abs=1e-12)
    assert ops.eleResponse(1, "axialForce")[0] == pytest.approx(0.0, abs=1e-12)
