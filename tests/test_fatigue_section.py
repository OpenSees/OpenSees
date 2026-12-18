"""
Tests for the Fatigue section wrapper.

The Fatigue section wraps another section. Once failed, every response
of the wrapped section keeps only 1e-8 of its force and initial stiffness.

- Default: the section counts Coffin-Manson + Miner damage from the
  normalized chord deformation the script passes each step through the
  "deformation" parameter, and fails when the damage reaches Dmax.
- -manual: the script fails it by setting the "fail" parameter to True,
  e.g. from the distance between two nodes.
"""

import math

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


E = 29000.0
A = 10.0
I = 300.0
L = 200.0
NIP = 3                       # Lobatto points per element
RESIDUAL = 1.0e-8
LOBATTO3_WEIGHTS = (1 / 6, 4 / 6, 1 / 6)


def analysis_setup(node, dof, du):
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-10, 50)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", node, dof, du)
    ops.analysis("Static")


def axial_force(ele=1):
    return ops.eleResponse(ele, "basicForce")[0]


def section_failed(ele, ip):
    return ops.eleResponse(ele, "section", ip, "fail")[0]


# ----------------------------------------------------------------------
# Shallow arch from the usage example: two forceBeamColumn elements with
# Corotational transformation, pulled apart at the roller (node 3).
# ----------------------------------------------------------------------

ARCH_DU = 0.002
ARCH_VMAX = L + 0.02


def build_arch(ip=1, use_fatigue=True):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)

    d = L / 500
    ops.node(1, 0.0, 0.0)
    ops.node(2, L / 2, d / 2)
    ops.node(3, L, 0.0)
    ops.fix(1, 1, 1, 0)
    ops.fix(3, 0, 1, 0)

    ops.section("Elastic", 1, E, A, I)
    if use_fatigue:
        ops.section("Fatigue", 2, 1, "-manual")
    ops.beamIntegration("Lobatto", 1, 2 if use_fatigue else 1, NIP)
    ops.geomTransf("Corotational", 1)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    ops.element("forceBeamColumn", 2, 2, 3, 1, 1)

    if use_fatigue:
        ops.parameter(1, "element", 1, "section", ip, "fail")

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 1.0, 0.0, 0.0)
    analysis_setup(3, 1, ARCH_DU)


def distance_between_nodes(n1, n2):
    x1 = [c + u for c, u in zip(ops.nodeCoord(n1), ops.nodeDisp(n1)[:2])]
    x2 = [c + u for c, u in zip(ops.nodeCoord(n2), ops.nodeDisp(n2)[:2])]
    return math.dist(x1, x2)


@pytest.mark.parametrize("ip", [1, 2, 3])
def test_arch_matches_elastic_before_failure(ip):
    nsteps = 5

    build_arch(use_fatigue=False)
    for _ in range(nsteps):
        assert ops.analyze(1) == 0
    ref_disp, ref_force = ops.nodeDisp(2), axial_force(1)

    build_arch(ip)
    for _ in range(nsteps):
        assert ops.analyze(1) == 0

    assert ops.nodeDisp(2) == pytest.approx(ref_disp, rel=1e-12, abs=1e-14)
    assert axial_force(1) == pytest.approx(ref_force, rel=1e-12)
    assert section_failed(1, ip) == 0.0


@pytest.mark.parametrize("ip", [1, 2, 3])
def test_arch_loses_axial_force_after_trigger(ip):
    build_arch(ip)

    triggered = False
    force_before = None
    for _ in range(40):
        assert ops.analyze(1) == 0
        if not triggered and distance_between_nodes(1, 3) > ARCH_VMAX:
            force_before = axial_force(1)
            ops.updateParameter(1, 1)
            triggered = True
    assert triggered

    # the analysis kept converging and both elements (in series) lost
    # their axial force
    assert force_before > 1.0
    assert abs(axial_force(1)) < 1.0e-6 * force_before
    assert abs(axial_force(2)) < 1.0e-6 * force_before


def test_failure_is_one_way_and_reported():
    ip = 1
    build_arch(ip)
    assert ops.analyze(1) == 0
    ops.updateParameter(1, 1)
    assert ops.analyze(1) == 0

    # passing 0 does not restore the section
    ops.updateParameter(1, 0)
    assert ops.analyze(1) == 0
    assert section_failed(1, ip) == 1.0
    assert abs(axial_force(1)) < 1.0e-3

    # only the targeted integration point of element 1 fails
    for j in range(1, NIP + 1):
        if j != ip:
            assert section_failed(1, j) == 0.0
        assert section_failed(2, j) == 0.0


# ----------------------------------------------------------------------
# Straight bar pulled axially, and a cantilever pushed sideways
# ----------------------------------------------------------------------

BAR_DU = 0.01


def build_bar(eleType="forceBeamColumn", ip=1, fiber=False):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 1, 1)

    if fiber:
        ops.uniaxialMaterial("Elastic", 1, E)
        ops.section("Fiber", 1)
        ops.patch("rect", 1, 10, 1, -0.5, -5.0, 0.5, 5.0)   # area = A
    else:
        ops.section("Elastic", 1, E, A, I)
    ops.section("Fatigue", 2, 1, "-manual")

    ops.beamIntegration("Lobatto", 1, 2, NIP)
    ops.geomTransf("Linear", 1)
    ops.element(eleType, 1, 1, 2, 1, 1)
    ops.parameter(1, "element", 1, "section", ip, "fail")

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0, 0.0, 0.0)
    analysis_setup(2, 1, BAR_DU)


def fail_after(nsteps_before, nsteps_after):
    assert ops.analyze(nsteps_before) == 0
    force_before = axial_force()
    ops.updateParameter(1, 1)
    assert ops.analyze(nsteps_after) == 0
    return force_before, axial_force()


@pytest.mark.parametrize("fiber", [False, True], ids=["elastic", "fiber"])
def test_force_based_bar_loses_axial_force(fiber):
    build_bar(fiber=fiber)
    force_before, force_after = fail_after(5, 5)

    assert force_before == pytest.approx(E * A / L * 5 * BAR_DU, rel=1e-10)
    assert abs(force_after) < 1.0e-6 * force_before


@pytest.mark.parametrize("ip", [1, 2, 3])
def test_disp_based_bar_loses_only_the_failed_weight(ip):
    # A displacement-based element has one axial strain, so failing one
    # integration point only removes its share of the axial stiffness.
    build_bar("dispBeamColumn", ip)
    nsteps = 5
    fail_after(nsteps, nsteps)

    u = 2 * nsteps * BAR_DU
    expected = (1.0 - LOBATTO3_WEIGHTS[ip - 1] * (1.0 - RESIDUAL)) * E * A / L * u
    assert axial_force() == pytest.approx(expected, rel=1e-8)


def test_cantilever_loses_moment():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.section("Elastic", 1, E, A, I)
    ops.section("Fatigue", 2, 1, "-manual")
    ops.beamIntegration("Lobatto", 1, 2, NIP)
    ops.geomTransf("Linear", 1)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    ops.parameter(1, "element", 1, "section", 1, "fail")   # base
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, 1.0, 0.0)
    analysis_setup(2, 2, BAR_DU)

    assert ops.analyze(5) == 0
    moment_before = ops.eleResponse(1, "section", 1, "force")[1]
    assert moment_before == pytest.approx(3 * E * I / L**2 * 5 * BAR_DU, rel=1e-10)

    ops.updateParameter(1, 1)
    assert ops.analyze(5) == 0
    moment_after = ops.eleResponse(1, "section", 1, "force")[1]
    assert abs(moment_after) < 1.0e-6 * moment_before


def test_3d_bar_loses_axial_force():
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.fix(2, 0, 1, 1, 1, 1, 1)
    ops.section("Elastic", 1, E, A, I, I, 11200.0, 2 * I)
    ops.section("Fatigue", 2, 1, "-manual")
    ops.beamIntegration("Lobatto", 1, 2, NIP)
    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    ops.parameter(1, "element", 1, "section", 1, "fail")
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    analysis_setup(2, 1, BAR_DU)

    force_before, force_after = fail_after(5, 5)
    assert force_before == pytest.approx(E * A / L * 5 * BAR_DU, rel=1e-10)
    assert abs(force_after) < 1.0e-6 * force_before


def section_stiffness(ele, ip, order):
    k = ops.eleResponse(ele, "section", ip, "stiffness")
    return [k[i * order:(i + 1) * order] for i in range(order)]


def test_failed_tangent_uses_initial_stiffness():
    # As FatigueMaterial: once failed, the residual tangent is 1e-8 of the
    # INITIAL tangent of the wrapped section, not of the yielded one.
    fy, b = 50.0, 0.01
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 1, 1)
    ops.uniaxialMaterial("Steel01", 1, fy, E, b)
    ops.section("Fiber", 1)
    ops.patch("rect", 1, 10, 1, -0.5, -5.0, 0.5, 5.0)   # area = A
    ops.section("Fatigue", 2, 1, "-manual")
    ops.beamIntegration("Lobatto", 1, 2, NIP)
    ops.geomTransf("Linear", 1)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    ops.parameter(1, "element", 1, "section", 1, "fail")
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0, 0.0, 0.0)
    analysis_setup(2, 1, BAR_DU)

    # pull well past yield (yield displacement = fy/E*L ~ 0.34)
    assert ops.analyze(60) == 0
    k_yielded = section_stiffness(1, 1, 2)[0][0]
    assert k_yielded == pytest.approx(b * E * A, rel=1e-6)

    ops.updateParameter(1, 1)
    assert ops.analyze(1) == 0
    k_failed = section_stiffness(1, 1, 2)
    assert k_failed[0][0] == pytest.approx(RESIDUAL * E * A, rel=1e-6)
    # Mz row: initial E * sum(A_i y_i^2) of the 10 fibers through the depth
    I_fibers = sum((A / 10) * (-0.45 + 0.1 * i) ** 2 for i in range(10))
    assert k_failed[1][1] == pytest.approx(RESIDUAL * E * I_fibers, rel=1e-6)


@pytest.mark.parametrize("ndm", [2, 3])
def test_fails_all_rows(ndm):
    # every response of the wrapped section fails (incl. T in 3D)
    ops.wipe()
    if ndm == 2:
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.section("Elastic", 1, E, A, I)
        k0 = [E * A, E * I]                              # P, Mz
        ops.geomTransf("Linear", 1)
    else:
        G, J = 11200.0, 2 * I
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.section("Elastic", 1, E, A, I, 0.5 * I, G, J)
        k0 = [E * A, E * I, E * 0.5 * I, G * J]          # P, Mz, My, T
        ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
    ops.section("Fatigue", 2, 1, "-manual")
    ops.beamIntegration("Lobatto", 1, 2, NIP)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    ops.parameter(1, "element", 1, "section", 1, "fail")

    n = len(k0)
    before = section_stiffness(1, 1, n)
    assert [before[i][i] for i in range(n)] == pytest.approx(k0, rel=1e-12)

    ops.updateParameter(1, 1)
    after = section_stiffness(1, 1, n)
    assert [after[i][i] for i in range(n)] == pytest.approx(
        [RESIDUAL * k for k in k0], rel=1e-12)
    # the other integration points are untouched
    other = section_stiffness(1, 2, n)
    assert [other[i][i] for i in range(n)] == pytest.approx(k0, rel=1e-12)


# ----------------------------------------------------------------------
# State handling
# ----------------------------------------------------------------------

def test_reset_clears_failure():
    build_bar()
    fail_after(5, 1)
    assert section_failed(1, 1) == 1.0

    ops.reset()
    assert section_failed(1, 1) == 0.0
    assert ops.analyze(5) == 0
    assert axial_force() == pytest.approx(E * A / L * 5 * BAR_DU, rel=1e-10)


def test_save_restore_keeps_failure(tmp_path):
    # save/restore uses sendSelf/recvSelf, as OpenSeesSP/MP do
    db = str(tmp_path / "fatigue")

    build_bar()
    fail_after(5, 1)
    ops.database("File", db)
    ops.save(1)

    build_bar()
    assert section_failed(1, 1) == 0.0
    ops.database("File", db)
    ops.restore(1)

    assert section_failed(1, 1) == 1.0
    assert section_failed(1, 2) == 0.0
    force_restored = axial_force()
    assert ops.analyze(2) == 0
    assert abs(axial_force()) < 1.0e-6 * E * A / L * 5 * BAR_DU
    assert abs(force_restored) < 1.0e-3


def test_dofs_are_rejected():
    # the section always fails all responses; listing dofs is an error
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.section("Elastic", 1, E, A, I)
    with pytest.raises(Exception):
        ops.section("Fatigue", 2, 1, "P", "-manual")
    with pytest.raises(Exception):
        ops.section("Fatigue", 3, 1, "Mz")


# ----------------------------------------------------------------------
# Option 2: Coffin-Manson + Miner damage from the normalized chord
# deformation dbar = (L - L0)/(k*L0) passed by the script each step
# ----------------------------------------------------------------------

E0_SS = 0.0307      # Seki and Simpson (2025) defaults
M_SS = -0.481


def path_history(peaks, step, offset=0.0):
    """Normalized deformations from 0 through the given peaks (+ offset)."""
    history = []
    current = 0.0
    for peak in peaks:
        peak += offset
        n = max(1, int(round(abs(peak - current) / step)))
        history += [current + (peak - current) * (i + 1) / n for i in range(n)]
        current = peak
    return history


def impose_history(node, dof, values):
    """Impose node displacements, one value per analyze(1) step."""
    times = list(range(len(values) + 1))
    ops.timeSeries("Path", 1, "-time", *times, "-values", 0.0, *values)
    ops.pattern("Plain", 1, 1)
    ops.sp(node, dof, 1.0)
    # Plain ignores nonzero sp values, and Transformation would leave no
    # free dof here; a large penalty imposes the value to ~1e-17
    ops.constraints("Penalty", 1.0e20, 1.0e20)
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-10, 50)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def build_cm_bar(history, options=(), k=1.0):
    """Straight forceBeamColumn bar whose node 2 follows dbar = history."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 1, 1)
    ops.section("Elastic", 1, E, A, I)
    ops.section("Fatigue", 2, 1, *options)   # Coffin-Manson is the default
    ops.beamIntegration("Lobatto", 1, 2, NIP)
    ops.geomTransf("Linear", 1)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    ops.parameter(2, "element", 1, "section", 1, "deformation")
    impose_history(2, 1, [k * L * d for d in history])


def run_cm_bar(nsteps, k=1.0):
    """Analyze step by step, passing dbar to the section; return histories."""
    L0 = distance_between_nodes(1, 2)
    dbar, damage, failed = [], [], []
    for _ in range(nsteps):
        assert ops.analyze(1) == 0
        d = (distance_between_nodes(1, 2) - L0) / (k * L0)
        ops.updateParameter(2, d)
        dbar.append(d)
        damage.append(ops.eleResponse(1, "section", 1, "damage")[0])
        failed.append(section_failed(1, 1))
        if failed[-1] == 1.0:
            break
    return dbar, damage, failed


def fatigue_material_damage(history, options=("-E0", E0_SS, "-m", M_SS)):
    """Damage history of FatigueMaterial in a truss with strain = history."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1)
    ops.fix(2, 0, 1)
    ops.uniaxialMaterial("Elastic", 1, E)
    ops.uniaxialMaterial("Fatigue", 2, 1, *options)
    ops.element("Truss", 1, 1, 2, A, 2)
    impose_history(2, 1, [L * d for d in history])

    damage = []
    for _ in history:
        assert ops.analyze(1) == 0
        damage.append(ops.eleResponse(1, "material", "damage")[0])
        if ops.eleResponse(1, "material", "failure")[0] == 1:
            break
    return damage


# variable-amplitude history that fails after a few cycles
VARIABLE_PEAKS = [0.006, -0.004, 0.009, -0.002, 0.004, -0.008, 0.012, -0.006,
                  0.010, -0.010, 0.014, -0.012, 0.016, -0.014, 0.018, -0.016]


def test_coffin_manson_matches_fatigue_material():
    # The pseudo-peak check uses the sign of the force. At a deformation of
    # exactly 0 the truss stress is exactly 0 but the force-based element
    # gives a round-off force (~1e-14) of either sign, so keep the history
    # off zero for an exact comparison.
    history = path_history(VARIABLE_PEAKS, 0.0005, offset=0.00013)
    assert min(abs(d) for d in history) > 1.0e-6

    expected = fatigue_material_damage(history)

    build_cm_bar(history)
    dbar, damage, failed = run_cm_bar(len(history))

    # the chord deformation equals the truss strain
    assert dbar == pytest.approx(history[:len(dbar)], rel=1e-9, abs=1e-15)
    # same damage index at every step, and failure in the same step
    assert len(damage) == len(expected)
    assert damage == pytest.approx(expected, rel=1e-9, abs=1e-15)
    assert failed[-1] == 1.0
    assert damage[-1] >= 1.0


def test_coffin_manson_user_parameters():
    # Example: the default (Coffin-Manson) mode with user-given E0, m and
    # Dmax, i.e. without -manual:
    #   section Fatigue 2 1 -E0 0.05 -m -0.6 -Dmax 0.5
    # The damage must match FatigueMaterial with the same options, and
    # differ from the run with the default E0 and m (options are used).
    history = path_history(VARIABLE_PEAKS, 0.0005, offset=0.00013)
    options = ("-E0", 0.05, "-m", -0.6, "-Dmax", 0.5)

    expected = fatigue_material_damage(history, options)

    build_cm_bar(history, options=options)
    _, damage, failed = run_cm_bar(len(history))

    assert len(damage) == len(expected)
    assert damage == pytest.approx(expected, rel=1e-9, abs=1e-15)
    assert failed[-1] == 1.0
    assert 0.5 <= damage[-1] < 1.0          # failed at Dmax = 0.5, not 1

    build_cm_bar(history)                   # default E0 and m
    _, damage_default, _ = run_cm_bar(len(damage))
    assert damage_default != pytest.approx(damage, rel=1e-3)


def test_coffin_manson_constant_amplitude_life():
    amplitude = 0.005                     # dbar cycles between +-amplitude
    life = (2 * amplitude / E0_SS) ** (1 / M_SS)   # cycles to failure
    ncycles = int(life) + 3
    history = path_history([amplitude, -amplitude] * ncycles, 0.0005)

    build_cm_bar(history)
    dbar, damage, failed = run_cm_bar(len(history))
    assert failed[-1] == 1.0

    # count completed cycles (returns to -amplitude) before failure
    cycles = sum(1 for d in dbar[:-1] if d == pytest.approx(-amplitude))
    assert abs(cycles - life) <= 1.0

    # the axial force is gone after failure
    assert abs(axial_force()) < 1.0e-6 * E * A * amplitude


def test_deformation_counted_once_per_step():
    # only the first deformation update after each converged step counts;
    # a repeated update must not add a false reversal
    history = path_history(VARIABLE_PEAKS, 0.0005, offset=0.00013)

    build_cm_bar(history)
    _, damage_once, failed_once = run_cm_bar(len(history))

    build_cm_bar(history)
    L0 = distance_between_nodes(1, 2)
    damage_twice, failed_twice = [], []
    for _ in range(len(damage_once)):
        assert ops.analyze(1) == 0
        d = (distance_between_nodes(1, 2) - L0) / L0
        ops.updateParameter(2, d)
        ops.updateParameter(2, 0.5 * d)        # ignored
        damage_twice.append(ops.eleResponse(1, "section", 1, "damage")[0])
        failed_twice.append(section_failed(1, 1))

    assert damage_twice == pytest.approx(damage_once, rel=1e-12, abs=1e-15)
    assert failed_twice == failed_once


def sensitivity_bar(use_fatigue):
    """Elastic fiber bar under an axial load; DDM on the fiber E."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 1, 1)
    ops.uniaxialMaterial("Elastic", 1, E)
    ops.section("Fiber", 1)
    ops.patch("rect", 1, 10, 1, -0.5, -5.0, 0.5, 5.0)   # area = A
    if use_fatigue:
        ops.section("Fatigue", 2, 1)
    ops.beamIntegration("Lobatto", 1, 2 if use_fatigue else 1, NIP)
    ops.geomTransf("Linear", 1)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    ops.parameter(1, "element", 1, "material", 1, "E")

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 100.0, 0.0, 0.0)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-12, 50)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    ops.sensitivityAlgorithm("-computeAtEachStep")

    sens = []
    for _ in range(10):
        assert ops.analyze(1) == 0
        sens.append(ops.sensNodeDisp(2, 1, 1))
    return ops.nodeDisp(2, 1), sens


def test_sensitivity_forwarded():
    u_ref, sens_ref = sensitivity_bar(False)
    u, sens = sensitivity_bar(True)

    assert u == pytest.approx(u_ref, rel=1e-12)
    # du/dE = -u/E for u = P*L/(E*A)
    assert sens[-1] == pytest.approx(-u / E, rel=1e-8)
    assert sens == pytest.approx(sens_ref, rel=1e-10)


def test_coffin_manson_monotonic_and_limits():
    # tension below the pseudo-peak limit: no peak, no damage, no failure
    # a half cycle of range X adds 0.5*(X/E0)^(-1/m), which stays below
    # Dmax = 1 for X < E0*2^(-m)
    small = E0_SS * 2 ** (-M_SS) * 0.9
    history = path_history([small], 0.0005)
    build_cm_bar(history)
    dbar, damage, failed = run_cm_bar(len(history))
    assert damage[-1] == 0.0
    assert failed[-1] == 0.0

    # -max deformation limit fails the section at once
    history = path_history([0.03], 0.0005)
    build_cm_bar(history, options=("-max", 0.02))
    dbar, damage, failed = run_cm_bar(len(history))
    assert failed[-1] == 1.0
    assert dbar[-1] >= 0.02
    assert dbar[-2] < 0.02

    # -min deformation limit fails the section at once in compression
    history = path_history([-0.03], 0.0005)
    build_cm_bar(history, options=("-min", -0.02))
    dbar, damage, failed = run_cm_bar(len(history))
    assert failed[-1] == 1.0
    assert dbar[-1] <= -0.02
    assert dbar[-2] > -0.02


@pytest.mark.parametrize("sign, fails", [(1.0, True), (-1.0, False)],
                         ids=["tension", "compression"])
def test_coffin_manson_pseudo_peak_only_in_tension(sign, fails):
    # a large monotonic half cycle exceeds Dmax before any peak; it may
    # only fail the section while the axial force is tensile
    big = 0.06
    history = path_history([sign * big], 0.0005)
    build_cm_bar(history)
    dbar, damage, failed = run_cm_bar(len(history))
    assert (failed[-1] == 1.0) == fails
    if not fails:
        assert damage[-1] == 0.0


def test_coffin_manson_reset_and_restore(tmp_path):
    history = path_history([0.01, -0.01, 0.01], 0.0005)
    build_cm_bar(history)
    _, damage, _ = run_cm_bar(len(history))
    assert damage[-1] > 0.0

    db = str(tmp_path / "fatigue_cm")
    ops.database("File", db)
    ops.save(1)

    # restore into a fresh model: damage comes back
    build_cm_bar(history)
    assert ops.eleResponse(1, "section", 1, "damage")[0] == 0.0
    ops.database("File", db)
    ops.restore(1)
    assert ops.eleResponse(1, "section", 1, "damage")[0] == pytest.approx(damage[-1])

    # reset clears it
    ops.reset()
    assert ops.eleResponse(1, "section", 1, "damage")[0] == 0.0


def test_coffin_manson_needs_axial_response():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.uniaxialMaterial("Elastic", 1, E * I)
    ops.section("Uniaxial", 1, 1, "Mz")      # bending only, no P
    # the default (Coffin-Manson) needs P for its tension check ...
    with pytest.raises(Exception):
        ops.section("Fatigue", 2, 1)
    # ... -manual does not
    ops.section("Fatigue", 3, 1, "-manual")


def test_manual_rejects_damage_options():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.section("Elastic", 1, E, A, I)
    with pytest.raises(Exception):
        ops.section("Fatigue", 2, 1, "-manual", "-E0", 0.05)


def test_deformation_parameter_needs_default_mode():
    # a -manual section does not take the deformation parameter (OpenSees
    # warns), so updating it has no effect
    build_bar()                                # -manual section
    ops.parameter(2, "element", 1, "section", 1, "deformation")
    assert ops.analyze(5) == 0
    ops.updateParameter(2, 1.0)
    assert section_failed(1, 1) == 0.0
    with pytest.raises(Exception):
        ops.eleResponse(1, "section", 1, "damage")[0]


def test_fail_parameter_needs_manual():
    # in the default mode only the damage fails the section; the fail
    # parameter is not taken (OpenSees warns), so updating it has no effect
    history = path_history([0.005], 0.0005)
    build_cm_bar(history)
    ops.parameter(3, "element", 1, "section", 1, "fail")
    run_cm_bar(5)
    ops.updateParameter(3, 1)
    assert section_failed(1, 1) == 0.0
    force = axial_force()
    assert ops.analyze(1) == 0
    assert axial_force() > force > 1.0
