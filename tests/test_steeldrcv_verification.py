"""Verification tests for the SteelDRCV uniaxial material.

1. Recovery of SteelDRC: with pinching off (lambda = 0), no viscous term
   (kf = 0) and EuAsy = 0.82, SteelDRCV follows SteelDRC through a cyclic
   history. It is not identical: SteelDRCV adds C1 (Hermite) smoothing at
   the yield point and at the onset of strain hardening, and its unloading
   modulus 0.82 + 0.18*5.55/(5.55 + 1000|e0|) differs slightly from the
   SteelDRC expression 0.82 + 1/(5.55 + 1000|e0|). The largest difference,
   about 0.6% of the peak stress, is at the onset of strain hardening.
2. Tangent consistency, with pinching on: at every step of a cyclic history
   the tangent matches a central finite difference of the stress computed
   from the same committed state, and the stress never changes faster than
   the elastic modulus allows (no jumps).
3. Step-size convergence, with pinching on: the work done over the same
   cyclic history converges as the strain increment is reduced.
4. Rate dependence: in a transient analysis, the stress difference between a
   rate-dependent and a rate-independent material under the same strain
   history is the viscous overstress kf*|rate|^np_visc, with the sign of the
   strain rate. It is zero while the strain is held constant.

Tests 1-3 drive the material directly with testUniaxialMaterial/setStrain,
so there is no analysis time step and the viscous term is inactive. Test 4
uses a transient analysis, where the material obtains the strain rate from
the analysis time step.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


E = 196000.0
# tag-less backbone arguments shared by SteelDRC and SteelDRCV:
# Es fy eu fu esh -Psh -omegaFac -bausch -stiffOutput (0 = tangent)
BASE = [E, 519.0, 0.122, 707.0, 0.011,
        "-Psh", 3.5, "-omegaFac", 0.93, "-bausch", 1, "-stiffOutput", 0]
NO_RATE = ["-ViscousDamper", 0.0, 0.75]
PINCHING = ["-lambda", 1.5, "-np", 0.8]
AMPLITUDES = [0.005, 0.01, 0.02, 0.03, 0.04]


def _cyclic_history(amplitudes, step):
    """Fully reversed cycles of increasing amplitude, ending at zero strain."""
    targets = []
    for a in amplitudes:
        targets += [a, -a]
    targets.append(0.0)

    strains = []
    current = 0.0
    for target in targets:
        n = max(1, int(round(abs(target - current) / step)))
        strains += [current + (target - current) * i / n for i in range(1, n + 1)]
        current = target
    return strains


def _new_model():
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)


def _drive(tag, strains):
    """Apply and commit each strain; return the stresses."""
    ops.testUniaxialMaterial(tag)
    stresses = []
    for eps in strains:
        ops.setStrain(eps)
        stresses.append(ops.getStress())
    return stresses


@pytest.fixture(autouse=True)
def _wipe():
    _new_model()
    yield
    ops.wipe()


def test_steeldrcv_recovers_steeldrc_without_pinching_or_rate():
    strains = _cyclic_history(AMPLITUDES, 2.5e-4)
    ops.uniaxialMaterial("SteelDRC", 1, *BASE)
    ops.uniaxialMaterial("SteelDRCV", 2, *BASE, *NO_RATE,
                         "-lambda", 0.0, "-EuAsy", 0.82)

    drc = _drive(1, strains)
    drcv = _drive(2, strains)

    peak = max(abs(s) for s in drc)
    max_diff = max(abs(a - b) for a, b in zip(drc, drcv))
    # differences come only from the smoothing and the unloading-modulus
    # form described in the module docstring (about 0.6% at present)
    assert max_diff / peak < 0.01


def test_steeldrcv_tangent_matches_central_difference_with_pinching():
    strains = _cyclic_history(AMPLITUDES, 2.5e-4)
    ops.uniaxialMaterial("SteelDRCV", 1, *BASE, *NO_RATE, *PINCHING)
    ops.testUniaxialMaterial(1)

    delta = 1.0e-7
    checked = 0
    worst = 0.0
    previous_strain, previous_stress = 0.0, 0.0
    for eps in strains:
        # setTrialStrain reverts to the last committed state first, so both
        # perturbations start from the same state; setStrain then commits eps
        ops.setTrialStrain(eps + delta)
        stress_plus = ops.getStress()
        ops.setTrialStrain(eps - delta)
        stress_minus = ops.getStress()
        ops.setStrain(eps)
        stress = ops.getStress()
        tangent = ops.getTangent()

        # no jumps: no stress change faster than the elastic modulus
        assert abs(stress - previous_stress) <= 1.001 * E * abs(eps - previous_strain)
        previous_strain, previous_stress = eps, stress

        # getTangent() limits the tangent to [0.005E, E] (stiffOutput 0), so
        # compare only where the finite difference is inside that range
        fd_tangent = (stress_plus - stress_minus) / (2.0 * delta)
        if 0.005 * E < fd_tangent < E:
            worst = max(worst, abs(tangent - fd_tangent) / E)
            checked += 1

    assert checked > 0.95 * len(strains)
    assert worst < 1.0e-4


def test_steeldrcv_work_converges_with_step_size_with_pinching():
    work = {}
    for refinement in (1, 2, 4, 10):
        _new_model()
        ops.uniaxialMaterial("SteelDRCV", 1, *BASE, *NO_RATE, *PINCHING)
        strains = _cyclic_history(AMPLITUDES, 1.0e-3 / refinement)
        stresses = _drive(1, strains)

        # work = integral of stress d(strain), trapezoidal rule
        w = 0.0
        previous_strain, previous_stress = 0.0, 0.0
        for eps, sig in zip(strains, stresses):
            w += 0.5 * (sig + previous_stress) * (eps - previous_strain)
            previous_strain, previous_stress = eps, sig
        work[refinement] = w

    reference = work[10]
    errors = [abs(work[r] - reference) / reference for r in (1, 2, 4)]
    # the difference from the finest run shrinks with each refinement ...
    assert errors[0] > errors[1] > errors[2]
    # ... and the 4x and 10x runs agree closely
    assert errors[2] < 1.0e-3


def test_steeldrcv_viscous_overstress_in_transient_analysis():
    kf, n_visc = 99.6, 0.69
    dt = 0.001
    # (time, strain) breakpoints: slow loading at 0.02/s, fast loading at
    # 0.10/s, hold at constant strain, unloading at -0.03/s
    times = [0.0, 0.5, 0.8, 1.2, 2.0]
    strains = [0.0, 0.01, 0.04, 0.04, 0.016]
    phases = [("slow", 0.02), ("fast", 0.10), ("hold", 0.0), ("unload", -0.03)]

    # two unit trusses (L = 1, A = 1, so strain = displacement and
    # stress = axial force) with the same imposed displacement: material 1 is
    # rate dependent, material 2 is identical but without the viscous term
    ops.node(1, 0.0)
    ops.node(2, 1.0)
    ops.node(3, 1.0)
    ops.fix(1, 1)
    ops.mass(2, 1.0e-12)
    ops.mass(3, 1.0e-12)
    ops.uniaxialMaterial("SteelDRCV", 1, *BASE, "-ViscousDamper", kf, n_visc,
                         "-lambda", 0.0)
    ops.uniaxialMaterial("SteelDRCV", 2, *BASE, "-ViscousDamper", 0.0, n_visc,
                         "-lambda", 0.0)
    ops.element("Truss", 1, 1, 2, 1.0, 1)
    ops.element("Truss", 2, 1, 3, 1.0, 2)
    ops.timeSeries("Path", 1, "-time", *times, "-values", *strains)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 1.0)
    ops.sp(3, 1, 1.0)

    ops.constraints("Penalty", 1.0e14, 1.0e14)
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-12, 50)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")

    n_steps = int(round(times[-1] / dt))
    checked = {name: 0 for name, _ in phases}
    previous_strain = 0.0
    for step in range(1, n_steps + 1):
        assert ops.analyze(1, dt) == 0
        t = step * dt
        strain = ops.nodeDisp(2, 1)
        overstress = (ops.eleResponse(1, "axialForce")[0]
                      - ops.eleResponse(2, "axialForce")[0])
        rate = (strain - previous_strain) / dt
        previous_strain = strain

        # check only steps that lie inside a phase, away from the breakpoints
        for (name, nominal_rate), t0, t1 in zip(phases, times[:-1], times[1:]):
            if t0 + 5 * dt < t < t1 - 5 * dt:
                break
        else:
            continue

        assert rate == pytest.approx(nominal_rate, rel=1.0e-6, abs=1.0e-9)
        if nominal_rate == 0.0:
            assert abs(overstress) < 1.0e-6
        else:
            # the code smooths |rate|^n near zero rate (rate0 = 1e-3), which
            # changes the result by less than 0.1% at these rates
            expected = kf * abs(rate) ** n_visc * (1.0 if rate > 0 else -1.0)
            assert overstress == pytest.approx(expected, rel=1.0e-3)
        checked[name] += 1

    assert all(count > 100 for count in checked.values()), checked
