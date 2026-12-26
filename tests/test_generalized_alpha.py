"""Regression tests for GeneralizedAlpha::update() acceleration interpolation.

Verifies that GeneralizedAlpha uses the alphaM-weighted acceleration
Ualphadotdot = (1 - alphaM) * Utdotdot + alphaM * Udotdot during update()
(rather than Udotdot), matching:
  1. The exact Chung & Hulbert (1993) Generalized-alpha recurrence for both
     undamped and Rayleigh-damped linear SDOF oscillators across multiple
     (alphaM, alphaF) pairs.
  2. Single-iteration Newton convergence on a linear SDOF oscillator when
     alphaM != 1.0 (consistent residual and tangent).
  3. Exact agreement with HHTGeneralized(alphaM, alphaF, beta, gamma).
  4. Nonlinear elastoplastic (Steel01) SDOF response that matches
     HHTGeneralized(alphaM, alphaF, beta, gamma) step by step, with
     yielding confirmed.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


@pytest.fixture(autouse=True)
def _wipe():
    ops.wipe()
    yield
    ops.wipe()


def _exact_chung_hulbert_linear(m, c, k, f_const, dt, nsteps, alpha_m, alpha_f):
    """Exact Chung & Hulbert (1993) linear SDOF time-stepping recurrence.

    Solves M * a_{n+alpha_m} + C * v_{n+alpha_f} + K * u_{n+alpha_f} = F
    with OpenSees alpha convention:
      u_{n+alpha_f} = (1 - alpha_f) * u_n + alpha_f * u_{n+1}
      v_{n+alpha_f} = (1 - alpha_f) * v_n + alpha_f * v_{n+1}
      a_{n+alpha_m} = (1 - alpha_m) * a_n + alpha_m * a_{n+1}
    """
    gamma = 0.5 + alpha_m - alpha_f
    beta = 0.25 * (1.0 + alpha_m - alpha_f) ** 2
    c2 = gamma / (beta * dt)
    c3 = 1.0 / (beta * dt * dt)

    u, v, a = 0.0, 0.0, 0.0
    for _ in range(nsteps):
        v_pred = (1.0 - gamma / beta) * v + dt * (1.0 - 0.5 * gamma / beta) * a
        a_pred = -v / (beta * dt) + (1.0 - 0.5 / beta) * a

        va_pred = (1.0 - alpha_f) * v + alpha_f * v_pred
        aa_pred = (1.0 - alpha_m) * a + alpha_m * a_pred

        k_eff = alpha_m * c3 * m + alpha_f * c2 * c + alpha_f * k
        rhs = f_const - m * aa_pred - c * va_pred - k * u
        du = rhs / k_eff

        u = u + du
        v = v_pred + c2 * du
        a = a_pred + c3 * du

    return u, v, a


def _build_linear_sdof(m, k, f_const, rayleigh_beta_k=0.0):
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 1.0)
    ops.fix(1, 1)
    ops.mass(2, m)
    ops.uniaxialMaterial("Elastic", 1, k)
    ops.element("truss", 1, 1, 2, 1.0, 1, "-doRayleigh", 1)
    if rayleigh_beta_k != 0.0:
        ops.rayleigh(0.0, rayleigh_beta_k, 0.0, 0.0)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, f_const)


@pytest.mark.parametrize("alpha_m,alpha_f", [
    (0.8, 0.7),
    (0.5, 0.4),
    (1.0, 0.8),   # HHT-alpha limit (alpha_m = 1.0)
    (1.0, 1.0),   # Newmark average acceleration limit
])
@pytest.mark.parametrize("beta_k", [0.0, 0.005])
def test_generalized_alpha_matches_chung_hulbert_sdof(alpha_m, alpha_f, beta_k):
    """GeneralizedAlpha matches the exact Chung-Hulbert recurrence to machine precision."""
    m, k, f_const = 1.0, 100.0, 10.0
    c = beta_k * k
    dt, nsteps = 0.02, 40

    u_ref, v_ref, a_ref = _exact_chung_hulbert_linear(
        m, c, k, f_const, dt, nsteps, alpha_m, alpha_f
    )

    _build_linear_sdof(m, k, f_const, rayleigh_beta_k=beta_k)
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 20)
    ops.algorithm("Newton")
    ops.integrator("GeneralizedAlpha", alpha_m, alpha_f)
    ops.analysis("Transient")
    assert ops.analyze(nsteps, dt) == 0

    assert abs(ops.getTime() - nsteps * dt) < 1.0e-12
    assert abs(ops.nodeDisp(2, 1) - u_ref) < 1.0e-12
    assert abs(ops.nodeVel(2, 1) - v_ref) < 1.0e-11
    assert abs(ops.nodeAccel(2, 1) - a_ref) < 1.0e-10


def test_generalized_alpha_linear_one_iteration_convergence():
    """On a linear SDOF with alphaM != 1, consistent Newton converges in 1 iteration per step."""
    _build_linear_sdof(m=1.0, k=100.0, f_const=10.0, rayleigh_beta_k=0.004)
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormUnbalance", 1.0e-11, 20)
    ops.algorithm("Newton")
    ops.integrator("GeneralizedAlpha", 0.8, 0.7)
    ops.analysis("Transient")

    for _ in range(15):
        assert ops.analyze(1, 0.02) == 0
        # Before the Ualphadotdot fix, Newton required > 1 iteration even on a linear SDOF
        assert ops.testIter() == 1


@pytest.mark.parametrize("alpha_m,alpha_f", [(0.8, 0.7), (0.6, 0.5)])
def test_generalized_alpha_matches_hht_generalized(alpha_m, alpha_f):
    """GeneralizedAlpha(alphaM, alphaF) matches HHTGeneralized(alphaM, alphaF, beta, gamma)."""
    gamma = 0.5 + alpha_m - alpha_f
    beta = 0.25 * (1.0 + alpha_m - alpha_f) ** 2
    dt, nsteps = 0.02, 50

    def run(integrator_args):
        _build_linear_sdof(m=1.0, k=100.0, f_const=10.0, rayleigh_beta_k=0.003)
        ops.system("BandGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-12, 20)
        ops.algorithm("Newton")
        ops.integrator(*integrator_args)
        ops.analysis("Transient")
        assert ops.analyze(nsteps, dt) == 0
        return ops.nodeDisp(2, 1), ops.nodeVel(2, 1), ops.nodeAccel(2, 1)

    ga = run(["GeneralizedAlpha", alpha_m, alpha_f])
    hg = run(["HHTGeneralized", alpha_m, alpha_f, beta, gamma])

    for val_ga, val_hg in zip(ga, hg):
        assert abs(val_ga - val_hg) < 1.0e-11


def test_generalized_alpha_nonlinear_matches_hht_generalized():
    """Nonlinear elastoplastic SDOF matches HHTGeneralized with same Generalized-alpha parameters."""
    alpha_m, alpha_f = 0.75, 0.65
    gamma = 0.5 + alpha_m - alpha_f
    beta = 0.25 * (1.0 + alpha_m - alpha_f) ** 2
    dt, nsteps = 0.01, 80

    def run_nonlinear(integrator_args):
        ops.wipe()
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        ops.node(1, 0.0)
        ops.node(2, 1.0)
        ops.fix(1, 1)
        ops.mass(2, 1.0)
        ops.uniaxialMaterial("Steel01", 1, 5.0, 100.0, 0.05)
        ops.element("truss", 1, 1, 2, 1.0, 1)
        ops.timeSeries("Trig", 1, 0.0, 2.0, 0.5)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 15.0)
        ops.system("BandGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormUnbalance", 1.0e-11, 25)
        ops.algorithm("Newton")
        ops.integrator(*integrator_args)
        ops.analysis("Transient")
        history = []
        for _ in range(nsteps):
            assert ops.analyze(1, dt) == 0
            history.append(ops.nodeDisp(2, 1))
        return history

    hist_ga = run_nonlinear(["GeneralizedAlpha", alpha_m, alpha_f])
    hist_hg = run_nonlinear(["HHTGeneralized", alpha_m, alpha_f, beta, gamma])

    assert max(abs(u) for u in hist_ga) > 0.08  # confirm yielding occurred (ey = 0.05)
    for u_ga, u_hg in zip(hist_ga, hist_hg):
        assert abs(u_ga - u_hg) < 1.0e-11
