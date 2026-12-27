"""forceBeamColumn: the element loads' fixed-end forces are in the step's first residual.

A force-based element takes its element loads into its basic forces only in its
state determination (update). LoadControl applies new loads without updating the
elements (only the Transformation constraints do that), so the step's first tangent
and residual were formed without the loads' fixed-end forces (issue #1862):
- algorithm Linear solved that residual and returned 0 with a wrong answer;
- Newton with a displacement-increment or energy test converged at once on a zero
  increment, also with a wrong answer.
francobonesso found the cause and proposed a repair in the element in the issue.

Here a two-span beam on pins (L = 6, w = -20) has the exact middle reaction
1.25 w L = 150; losing the fixed-end moments gives the simply supported 120.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


L, W, E, A, I, G, J = 6.0, -20.0, 2.0e8, 0.01, 1.0e-4, 8.0e7, 2.0e-4


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def _two_spans(ndm, elements_per_span=1):
    n = 2 * elements_per_span
    if ndm == 2:
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        for k in range(n + 1):
            ops.node(k + 1, k * L / elements_per_span, 0.0)
        ops.fix(1, 1, 1, 0)
        ops.fix(elements_per_span + 1, 0, 1, 0)
        ops.fix(n + 1, 0, 1, 0)
        ops.geomTransf("Linear", 1)
        ops.section("Elastic", 1, E, A, I)
        load = (W,)
    else:
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        for k in range(n + 1):
            ops.node(k + 1, k * L / elements_per_span, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 0, 0)
        ops.fix(elements_per_span + 1, 0, 1, 1, 0, 0, 0)
        ops.fix(n + 1, 0, 1, 1, 0, 0, 0)
        ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
        ops.section("Elastic", 1, E, A, I, I, G, J)
        load = (W, 0.0)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    for k in range(n):
        ops.element("forceBeamColumn", k + 1, k + 1, k + 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", *range(1, n + 1), "-type", "-beamUniform", *load)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    return elements_per_span + 1


def _middle_reaction(middle, test, algorithm):
    ops.test(test, 1.0e-6, 40)
    ops.algorithm(algorithm)
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    ops.reactions()
    return ops.nodeReaction(middle, 2)


@pytest.mark.parametrize("ndm", [2, 3])
@pytest.mark.parametrize("test, algorithm", [("NormDispIncr", "Newton"), ("EnergyIncr", "Newton"),
                                             ("NormUnbalance", "Newton"), ("NormDispIncr", "Linear")])
def test_two_span_beam_keeps_its_continuity(ndm, test, algorithm):
    middle = _two_spans(ndm)
    assert _middle_reaction(middle, test, algorithm) == pytest.approx(1.25 * -W * L, rel=1e-9)


@pytest.mark.parametrize("ndm", [2, 3])
def test_two_elements_per_span_are_unchanged(ndm):
    middle = _two_spans(ndm, elements_per_span=2)
    assert _middle_reaction(middle, "NormDispIncr", "Newton") == pytest.approx(1.25 * -W * L, rel=1e-9)


@pytest.mark.parametrize("ndm", [2, 3])
@pytest.mark.parametrize("depth, width, fibres, w, steps", [(0.3, 0.05, 20, -300.0, 2),
                                                            (0.2, 0.1, 20, -300.0, 2),
                                                            (0.3, 0.05, 10, -220.0, 3)])
def test_two_spans_that_yield_are_in_equilibrium(ndm, depth, width, fibres, w, steps):
    # the steel of the second span is stronger; the rotation of the middle node stays when the
    # load is held, and does not depend on the number of steps
    ndf = 3*(ndm - 1)
    rotations = []
    for n in (steps, 20):
        ops.wipe()
        ops.model("basic", "-ndm", ndm, "-ndf", ndf)
        for k in range(3):
            ops.node(k + 1, k*L, *[0.0]*(ndm - 1))
            ops.fix(k + 1, *[1]*(ndf - 1), 0 if k == 1 else 1)
        ops.geomTransf("Linear", 1, *([0.0, 0.0, 1.0] if ndm == 3 else []))
        for k, fy in ((1, 2.5e5), (2, 1.0e9)):
            ops.uniaxialMaterial("Steel01", k, fy, 2.0e8, 0.02)
            ops.section("Fiber", k, *(["-GJ", 1.0e4] if ndm == 3 else []))
            ops.patch("rect", k, fibres, 2, -depth/2, -width/2, depth/2, width/2)
            ops.beamIntegration("Lobatto", k, k, 5)
            ops.element("forceBeamColumn", k, k, k + 1, 1, k)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.eleLoad("-ele", 1, 2, "-type", "-beamUniform", w, *[0.0]*(ndm - 2))
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("BandGeneral")
        ops.test("NormUnbalance", 1.0e-7, 60)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0/n)
        ops.analysis("Static")
        assert ops.analyze(n) == 0
        rotations.append(ops.nodeDisp(2, ndf))
        ops.integrator("LoadControl", 0.0)
        assert ops.analyze(8) == 0
        rotations.append(ops.nodeDisp(2, ndf))
    assert rotations == pytest.approx([rotations[-1]]*4, rel=1.0e-6)


def _cantilever():
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.geomTransf("Linear", 1)
    ops.section("Elastic", 1, E, A, I)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", W)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")


def test_linear_cantilever_tip_deflection():
    _cantilever()
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 2) == pytest.approx(W * L**4 / (8.0 * E * I), rel=1e-9)
    ops.reactions()
    assert ops.nodeReaction(2, 3) == pytest.approx(0.0, abs=1e-8)  # no moment at the free tip


def test_displacement_control_finds_the_load():
    # the reference load of the integrator is formed with the element loads, too
    _cantilever()
    ops.test("NormDispIncr", 1.0e-10, 10)
    tip = W * L**4 / (8.0 * E * I)
    ops.integrator("DisplacementControl", 2, 2, tip / 4.0)
    for k in range(1, 5):
        assert ops.analyze(1) == 0
        assert ops.nodeDisp(2, 2) == pytest.approx(k * tip / 4.0, rel=1e-9)
        assert ops.getTime() == pytest.approx(k / 4.0, rel=1e-9)


@pytest.mark.parametrize("ndm", [2, 3])
def test_displacement_control_does_not_depend_on_the_size_of_the_reference_load(ndm):
    # a reinforced concrete portal; the largest reference load is far beyond its strength
    ndf = 3*(ndm - 1)
    loads = []
    for size in (1.0, 1.0e2, 1.0e4):
        ops.wipe()
        ops.model("basic", "-ndm", ndm, "-ndf", ndf)
        for n, x, y in ((1, 0.0, 0.0), (2, 0.0, 3.0), (3, 5.0, 3.0), (4, 5.0, 0.0)):
            ops.node(n, x, y, *[0.0]*(ndm - 2))
        for n in (1, 4):
            ops.fix(n, *[1]*ndf)
        if ndm == 3:
            for n in (2, 3):
                ops.fix(n, 0, 0, 1, 1, 1, 0)
        ops.geomTransf("Linear", 1, *([0.0, 0.0, 1.0] if ndm == 3 else []))
        ops.uniaxialMaterial("Concrete01", 1, -3.0e4, -2.0e-3, -6.0e3, -6.0e-3)
        ops.uniaxialMaterial("Steel01", 2, 4.0e5, 2.0e8, 1.0e-2)
        ops.section("Fiber", 1, *(["-GJ", 1.0e4] if ndm == 3 else []))
        ops.patch("rect", 1, 20, 2, -0.15, -0.1, 0.15, 0.1)
        for y in (0.12, -0.12):
            ops.layer("straight", 2, 2, 4.0e-4, y, -0.08, y, 0.08)
        ops.beamIntegration("Lobatto", 1, 1, 5)
        for k in (1, 2, 3):
            ops.element("forceBeamColumn", k, k, k + 1, 1, 1)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.eleLoad("-ele", 2, "-type", "-beamUniform", -size, *[0.0]*(ndm - 2))
        ops.load(2, size, *[0.0]*(ndf - 1))
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("BandGeneral")
        ops.test("NormUnbalance", 1.0e-5, 50)
        ops.algorithm("Newton")
        ops.integrator("DisplacementControl", 2, 1, 5.0e-4)
        ops.analysis("Static")
        assert ops.analyze(4) == 0
        loads.append(size*ops.getTime())
    assert loads[1:] == pytest.approx([loads[0]]*2, rel=1e-5)


@pytest.mark.parametrize("reset", [False, True])
def test_removing_the_load_pattern_removes_its_forces(reset):
    _cantilever()
    assert ops.analyze(1) == 0
    if reset:
        ops.reset()
    ops.remove("loadPattern", 1)
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 2) == pytest.approx(0.0, abs=1e-12)


def _concrete_beam_loses_its_load(ndm, w, moved=(0.0, 0.0, 0.0)):
    # All the nodes of the beam 1-2 are held; node 2 has been moved by (x, y, rotation). When the
    # load w is removed, the nodes stay, and only the change of the loads calls for a new state.
    # The beam 3-4 gives the system its equations.
    ndf = 3*(ndm - 1)
    ops.model("basic", "-ndm", ndm, "-ndf", ndf)
    for n, x, y in ((1, 0.0, 0.0), (2, 4.0, 0.0), (3, 0.0, 1.0), (4, 4.0, 1.0)):
        ops.node(n, x, y, *[0.0]*(ndm - 2))
    for n in (1, 3):
        ops.fix(n, *[1]*ndf)
    if ndm == 3:
        ops.fix(2, 0, 0, 1, 1, 1, 0)
    ops.geomTransf("Linear", 1, *([0.0, 0.0, 1.0] if ndm == 3 else []))
    ops.uniaxialMaterial("Concrete01", 1, -3.0e4, -2.0e-3, -3.0e3, -6.0e-3)
    ops.uniaxialMaterial("Steel01", 2, 4.0e5, 2.0e8, 1.0e-3)
    ops.section("Fiber", 1, *(["-GJ", 1.0e4] if ndm == 3 else []))
    ops.patch("rect", 1, 20, 2, -0.15, -0.1, 0.15, 0.1)
    for y in (0.12, -0.12):
        ops.layer("straight", 2, 2, 2.0e-4, y, -0.08, y, 0.08)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    if ndm == 2:
        ops.element("elasticBeamColumn", 2, 3, 4, A, E, I, 1)
    else:
        ops.element("elasticBeamColumn", 2, 3, 4, A, E, G, J, I, I, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", w, *[0.0]*(ndm - 2))
    ops.pattern("Plain", 2, 1)
    for dof, value in zip((1, 2, ndf), moved):
        ops.sp(2, dof, value)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormUnbalance", 1.0e-6, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.05)
    ops.analysis("Static")
    assert ops.analyze(20) == 0
    ops.loadConst()
    ops.reactions()
    loaded = ops.nodeReaction(1, ndf)
    ops.integrator("LoadControl", 0.0)
    ops.remove("loadPattern", 1)
    code = ops.analyze(1)
    ops.reactions()
    return code, ops.nodeReaction(1, ndf), loaded


@pytest.mark.parametrize("ndm", [2, 3])
def test_removal_between_fixed_nodes(ndm):
    code, moment, loaded = _concrete_beam_loses_its_load(ndm, -30.0)
    assert code == 0
    assert abs(loaded) > 30.0
    assert abs(moment) < 0.1*abs(loaded)


@pytest.mark.parametrize("ndm", [2, 3])
@pytest.mark.parametrize("w, moved", [(45.05, (-2.318e-3, -3.195e-2, -1.899e-3)),
                                      (-28.48, (-3.64e-3, 3.845e-3, -4.227e-3))])
def test_a_state_not_found_after_the_removal_is_a_failure(ndm, w, moved):
    # The load relieves these beams, and the element does not find its state without it: the step
    # fails. Should another platform find a state, its end moment is not that of the loaded beam.
    code, moment, loaded = _concrete_beam_loses_its_load(ndm, w, moved)
    assert code != 0 or abs(moment - loaded) > 1.0e-6*abs(loaded)
    # a second try starts from the same committed state, and may not succeed without a new state
    if code != 0:
        assert ops.analyze(1) != 0


@pytest.mark.parametrize("ndm", [2, 3])
@pytest.mark.parametrize("option", [("-implex",), ("-buckling", 0.1, 0.01)])
def test_reactions_do_not_change_the_state(ndm, option):
    # reactions() applies the loads again, with a time step of 0. The loads are the same, so the
    # converged forces stay. These options of the steel depend on the time step and on the length
    # of the element that is updated; the second element is shorter.
    ndf = 3*(ndm - 1)
    ops.model("basic", "-ndm", ndm, "-ndf", ndf)
    for n, x in ((1, 0.0), (2, 3.0), (3, 4.0)):
        ops.node(n, x, *[0.0]*(ndm - 1))
    ops.fix(1, *[1]*ndf)
    ops.geomTransf("Linear", 1, *([0.0, 0.0, 1.0] if ndm == 3 else []))
    ops.uniaxialMaterial("ASDSteel1D", 1, 2.0e8, 3.0e5, 4.5e5, 0.12, *option)
    ops.section("Fiber", 1, *(["-GJ", 1.0e4] if ndm == 3 else []))
    ops.patch("rect", 1, 20, 2, -0.15, -0.05, 0.15, 0.05)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    for k in (1, 2):
        ops.element("forceBeamColumn", k, k, k + 1, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, 2, "-type", "-beamUniform", -60.0, *[0.0]*(ndm - 2))
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-10, 60)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    assert ops.analyze(12) == 0
    before = ops.eleResponse(1, "force")
    assert before[ndf - 1] == pytest.approx(1.2*60.0*4.0**2/2, rel=1e-6)  # statically determinate
    ops.reactions()
    assert ops.eleResponse(1, "force") == before
    assert ops.nodeReaction(1, ndf) == before[ndf - 1]
