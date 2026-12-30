"""modalResponse: response of an element to a pure mode shape.

The reference is responseSpectrumAnalysis on the same model without loads, that gives
the response to the mode multiplied by MPF * Sa / lambda. With vertical loads the result
must not change, and the state of the model must be left as it was.
"""
import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

SA = 5.0


def _analysis():
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-6, 10)
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _frame(element, loads):
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, 3.0, "-mass", 1000.0, 1000.0, 0.0)
    ops.node(3, 0.0, 6.0, "-mass", 1000.0, 1000.0, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.geomTransf("Linear", 1)
    ops.section("Elastic", 1, 3.0e10, 0.09, 6.75e-4)
    ops.beamIntegration("Lobatto", 1, 1, 3)
    for tag in (1, 2):
        if element == "elasticBeamColumn":
            ops.element(element, tag, tag, tag + 1, 0.09, 3.0e10, 6.75e-4, 1)
        else:
            ops.element(element, tag, tag, tag + 1, 1, 1)
    if loads:
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(3, 500.0, -2.0e4, 0.0)
        ops.eleLoad("-ele", 1, 2, "-type", "-beamUniform", -100.0)


def _shell(loads):
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.nDMaterial("ElasticIsotropic", 1, 3.0e10, 0.2)
    ops.nDMaterial("PlateFiber", 2, 1)
    ops.section("PlateFiber", 1, 2, 0.2)
    for i in range(3):
        for j in range(2):
            mass = 100.0 if i else 0.0
            ops.node(10 * i + j + 1, 0.2 * i * j, float(j), 1.5 * i, "-mass", mass, mass, mass, 0.0, 0.0, 0.0)
    for tag in (1, 2):
        ops.fix(tag, 1, 1, 1, 1, 1, 1)
    ops.element("ShellMITC4", 1, 1, 2, 12, 11, 1)
    ops.element("ShellMITC4", 2, 11, 12, 22, 21, 1)
    if loads:
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(21, 100.0, 200.0, -1.0e4, 0.0, 0.0, 0.0)


def _solid(loads):
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("ElasticIsotropic", 1, 3.0e10, 0.2)
    tag = 0
    for k in range(3):
        for x, y in ((0.0, 0.0), (1.0, 0.0), (1.2, 1.0), (0.0, 1.0)):
            tag += 1
            mass = 100.0 if k else 0.0
            ops.node(tag, x, y, 1.5 * k, "-mass", mass, mass, mass)
            if k == 0:
                ops.fix(tag, 1, 1, 1)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.element("stdBrick", 2, *range(5, 13), 1)
    if loads:
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(9, 100.0, 200.0, -1.0e4)


CASES = {
    "elastic beam": (lambda q: _frame("elasticBeamColumn", q), ("force",)),
    "force beam": (lambda q: _frame("forceBeamColumn", q), ("section", 1, "force")),
    "disp beam": (lambda q: _frame("dispBeamColumn", q), ("section", 1, "force")),
    "shell": (_shell, ("stresses",)),
    "solid": (_solid, ("stresses",)),
    "solid point": (_solid, ("material", 1, "stress")),
}


def _build(case, loads, unorm):
    ops.wipe()
    CASES[case][0](loads)
    _analysis()
    if loads:
        assert ops.analyze(1) == 0
        ops.loadConst("-time", 0.0)
    lambdas = ops.eigen("-genBandArpack", 2)
    options = ("-return", "-unorm") if unorm else ("-return",)
    return lambdas, ops.modalProperties(*options)


def _state():
    # the stresses are read first, because "forces" makes some elements compute them again
    state = [s for tag in ops.getEleTags() for s in ops.eleResponse(tag, "stresses")]
    state += [u for tag in ops.getNodeTags() for u in ops.nodeDisp(tag)]
    return state + [f for tag in ops.getEleTags() for f in ops.eleResponse(tag, "forces")]


def _parallel(a, b):
    """Largest difference between a and b, relative to b, when the mode sign is free."""
    size = max(abs(x) for x in b)
    return min(max(abs(x - s * y) for x, y in zip(a, b)) for s in (1.0, -1.0)) / size


@pytest.mark.parametrize("unorm", [False, True])
@pytest.mark.parametrize("mode", [1, 2])
@pytest.mark.parametrize("case", CASES)
def test_same_as_response_spectrum(case, mode, unorm):
    lambdas, props = _build(case, False, unorm)
    args = CASES[case][1]
    response = ops.modalResponse(mode, "-ele", 1, *args)
    # use the direction in which the mode has the largest participation
    names = ("partiFactorMX", "partiFactorMY", "partiFactorMZ")
    factors = [props[name][mode - 1] if name in props else 0.0 for name in names]
    direction = max(range(3), key=lambda i: abs(factors[i]))
    ops.responseSpectrumAnalysis(direction + 1, "-Tn", 0.0, 100.0, "-Sa", SA, SA, "-mode", mode)
    ops.eleResponse(1, "forces")  # ShellMITC4 computes the stresses only with the forces
    reference = ops.eleResponse(1, *args)
    scale = factors[direction] * SA / lambdas[mode - 1]
    size = max(abs(x) for x in reference)
    assert size > 0.0
    assert len(response) == len(reference)
    assert [scale * x for x in response] == pytest.approx(reference, abs=1.0e-7 * size)


@pytest.mark.parametrize("mode", [1, 2])
@pytest.mark.parametrize("case", CASES)
def test_loads_do_not_matter_and_state_is_kept(case, mode):
    args = CASES[case][1]
    _build(case, False, True)
    unloaded = ops.modalResponse(mode, "-ele", 1, *args)
    _build(case, True, True)
    time = ops.getTime()
    before = _state()
    loaded = ops.modalResponse(mode, "-ele", 1, *args)
    after = _state()
    assert _parallel(loaded, unloaded) < 1.0e-7
    assert ops.getTime() == time
    assert after == pytest.approx(before, rel=1.0e-12, abs=1.0e-9 * max(abs(x) for x in before))


def test_recorders_are_not_called(tmp_path):
    _build("force beam", True, True)
    path = tmp_path / "disp.txt"
    ops.recorder("Node", "-file", str(path), "-closeOnWrite", "-node", 3, "-dof", 1, "disp")
    ops.modalResponse(1, "-ele", 1, "section", 1, "force")
    ops.remove("recorders")
    assert not path.exists() or path.read_text() == ""


def test_analysis_goes_on_after_the_command():
    """A further load step gives the same result with and without the command."""
    results = []
    for call in (False, True):
        _build("force beam", True, True)
        if call:
            ops.modalResponse(1, "-ele", 1, "section", 1, "force")
        ops.timeSeries("Linear", 2)
        ops.pattern("Plain", 2, 2)
        ops.load(3, 700.0, 0.0, 0.0)
        assert ops.analyze(1) == 0
        results.append(_state())
    assert results[1] == pytest.approx(results[0], rel=1.0e-9, abs=1.0e-6)


def _nonlinear_column(moment, geom="Linear", load=0.0):
    """Cantilever, one integration point section with a bilinear moment-curvature law."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, 3.0, "-mass", 1000.0, 1000.0, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.geomTransf(geom, 1)
    ops.uniaxialMaterial("Elastic", 1, 2.7e9)
    ops.uniaxialMaterial("Steel01", 2, MY, EI, HARDENING)
    ops.section("Aggregator", 1, 1, "P", 2, "Mz")
    ops.beamIntegration("Lobatto", 1, 1, 3)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, -load, moment)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-12, 50)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    assert ops.analyze(10) == 0
    ops.loadConst("-time", 0.0)
    ops.eigen("-fullGenLapack", 1)
    ops.modalProperties("-unorm")


EI, MY, HARDENING = 2.0e7, 1.0e5, 0.05


def test_eps_same_as_default_when_linear():
    for case in CASES:
        _build(case, True, True)
        args = CASES[case][1]
        full = ops.modalResponse(1, "-ele", 1, *args)
        small = ops.modalResponse(1, "-eps", 1.0e-4, "-ele", 1, *args)
        assert small == pytest.approx(full, abs=1.0e-6 * max(abs(x) for x in full))


def test_eps_elastic_state_of_a_nonlinear_material(capfd):
    """Below yielding the full mode yields the section, a small one gives the elastic answer."""
    _nonlinear_column(0.5 * MY)
    before = _state()
    capfd.readouterr()
    small = ops.modalResponse(1, "-eps", 1.0e-6, "-ele", 1, "section", 1, "force")
    assert "WARNING" not in capfd.readouterr().err
    full = ops.modalResponse(1, "-ele", 1, "section", 1, "force")
    assert "WARNING" in capfd.readouterr().err
    # cantilever with unit tip displacement: base moment 3 EI / L^2
    assert abs(small[1]) == pytest.approx(3.0 * EI / 9.0, rel=1.0e-5)
    assert abs(full[1]) < 0.5 * abs(small[1])
    assert _state() == pytest.approx(before, rel=1.0e-10, abs=1.0e-6)


def test_eps_warns_on_the_plastic_branch(capfd):
    _nonlinear_column(1.2 * MY)
    before = _state()
    capfd.readouterr()
    ops.modalResponse(1, "-eps", 1.0e-6, "-ele", 1, "section", 1, "force")
    assert "WARNING" in capfd.readouterr().err
    assert _state() == pytest.approx(before, rel=1.0e-10, abs=1.0e-6)


@pytest.mark.parametrize("geom", ["PDelta", "Corotational"])
def test_eps_geometric_nonlinearity(geom, capfd):
    """The nodal forces are those of the tangent stiffness: at the free end K phi = lambda M phi."""
    load = 5.0e5
    _nonlinear_column(0.0, geom, load)
    lam = ops.eigen("-fullGenLapack", 1)[0]
    ops.modalProperties("-unorm")
    before = _state()
    capfd.readouterr()
    small = ops.modalResponse(1, "-eps", 1.0e-6, "-ele", 1, "force")
    assert "WARNING" not in capfd.readouterr().err
    assert abs(small[3]) == pytest.approx(lam * 1000.0, rel=1.0e-4)
    assert small[5] == pytest.approx(0.0, abs=1.0e-4 * abs(small[2]))
    assert _state() == pytest.approx(before, rel=1.0e-10, abs=1.0e-6)


def test_node_added_after_eigen():
    """The node has no eigenvector: an error is given, the program must not quit."""
    _build("elastic beam", False, True)
    ops.node(10, 0.0, 9.0)
    ops.element("elasticBeamColumn", 10, 3, 10, 0.09, 3.0e10, 6.75e-4, 1)
    with pytest.raises(Exception):
        ops.modalResponse(1, "-ele", 10, "force")


def test_bearing_that_cannot_be_restored():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, 0.0, "-mass", 1.0, 1.0, 1.0)
    ops.fix(1, 1, 1, 1)
    ops.uniaxialMaterial("Elastic", 1, 1.0e4)
    ops.element("elastomericBearingBoucWen", 1, 1, 2, 100.0, 10.0, 0.1, 0.0, 1.0, 1.0, 0.5, 0.5,
                "-P", 1, "-Mz", 1, "-orient", 0.0, 1.0, 0.0, -1.0, 0.0, 0.0)
    _analysis()
    ops.eigen("-fullGenLapack", 1)
    ops.modalProperties()
    before = ops.eleResponse(1, "basicForce")
    with pytest.raises(Exception):
        ops.modalResponse(1, "-ele", 1, "basicForce")
    assert ops.eleResponse(1, "basicForce") == before


def test_damper_with_velocity():
    """The damper cannot be updated with a null time step: error, and its force is kept."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0, "-mass", 1.0)
    ops.fix(1, 1)
    ops.uniaxialMaterial("Elastic", 1, 100.0)
    ops.uniaxialMaterial("ViscousDamper", 2, 1.0e3, 1.0, 1.0)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)
    ops.element("zeroLength", 2, 1, 2, "-mat", 2, "-dir", 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 10.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-10, 50)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    assert ops.analyze(20, 0.01) == 0
    assert ops.nodeVel(2, 1) != 0.0
    ops.eigen("-fullGenLapack", 1)
    ops.modalProperties()
    before = ops.eleResponse(2, "material", 1, "stress")
    assert before[0] != 0.0
    with pytest.raises(Exception):
        ops.modalResponse(1, "-ele", 2, "material", 1, "stress")
    assert ops.eleResponse(2, "material", 1, "stress") == pytest.approx(before, rel=1.0e-9)
    assert abs(ops.modalResponse(1, "-ele", 1, "material", 1, "stress")[0]) == pytest.approx(100.0)
    assert ops.analyze(20, 0.01) == 0


def test_warping_dof():
    """7 dofs per node: the nodal forces are K phi, that is lambda M phi at the free node."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 7)
    ops.geomTransf("Corotational", 1, 0.0, 0.0, 1.0)  # Linear has no version with 7 dofs
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 3.0, 0.0, 0.0, "-mass", 10.0, 11.0, 12.0, 2.0, 3.0, 4.0, 0.5)
    ops.fix(1, 1, 1, 1, 1, 1, 1, 1)
    ops.element("elasticBeamColumnWarping", 1, 1, 2, 0.01, 2.0e11, 8.0e10, 1.0e-6, 1.0e-4, 2.0e-4, 1, 1.0e-7)
    _analysis()
    # this transformation cannot be reverted before the first committed step
    assert ops.analyze(1) == 0
    lambdas = ops.eigen("-fullGenLapack", 6)
    ops.modalProperties()
    mass = (10.0, 11.0, 12.0, 2.0, 3.0, 4.0, 0.5)
    warping = 0.0
    for mode, lam in enumerate(lambdas, 1):
        phi = ops.nodeEigenvector(2, mode)
        warping = max(warping, abs(phi[6]) / max(abs(x) for x in phi))
        expected = [lam * m * x for m, x in zip(mass, phi)]
        force = ops.modalResponse(mode, "-eps", 1.0e-6, "-ele", 1, "force")
        size = max(abs(x) for x in expected)
        assert force[-7:] == pytest.approx(expected, abs=1.0e-4 * size)
    assert warping > 0.01


@pytest.mark.parametrize("element", ["ASDShellQ4", "enhancedQuad"])
@pytest.mark.parametrize("loads", [False, True])
def test_elements_with_internal_dofs(element, loads):
    """Without loads the restored forces are not exactly zero, but the round-off is not an error."""
    ops.wipe()
    shell = element == "ASDShellQ4"
    ops.model("basic", "-ndm", 3 if shell else 2, "-ndf", 6 if shell else 2)
    ops.nDMaterial("ElasticIsotropic", 1, 3.0e10, 0.2)
    points = ((0.0, 0.0), (1.0, 0.0), (1.3, 1.1), (0.1, 0.9))
    for tag, (x, y) in enumerate(points, 1):
        mass = 100.0 if tag > 2 else 0.0
        if shell:
            ops.node(tag, x, 0.1 * y, y, "-mass", mass, mass, mass, 0.0, 0.0, 0.0)
        else:
            ops.node(tag, x, y, "-mass", mass, mass)
        if tag < 3:
            ops.fix(tag, *[1] * (6 if shell else 2))
    if shell:
        ops.section("ElasticMembranePlateSection", 1, 3.0e10, 0.2, 0.2, 0.0)
        ops.element(element, 1, 1, 2, 3, 4, 1)
    else:
        ops.element(element, 1, 1, 2, 3, 4, 0.2, "PlaneStress", 1)
    _analysis()
    if loads:
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(3, *([1.0e4, 2.0e4] + [0.0] * (4 if shell else 0)))
        assert ops.analyze(1) == 0
    lam = ops.eigen("-fullGenLapack", 2)
    ops.modalProperties()
    before = _state()
    for mode in (1, 2):
        force = ops.modalResponse(mode, "-ele", 1, "forces")
        phi = ops.nodeEigenvector(3, mode)
        ndm = 3 if shell else 2
        expected = [lam[mode - 1] * 100.0 * x for x in phi[:ndm]]
        ndf = len(phi)
        size = max(abs(x) for x in force)
        assert force[2 * ndf:2 * ndf + ndm] == pytest.approx(expected, abs=1.0e-6 * size)
    assert _state() == pytest.approx(before, rel=1.0e-9, abs=1.0e-3)


def test_wipe_removes_modal_properties():
    """The modal properties of a wiped model must not be used with the new one."""
    _build("elastic beam", False, True)
    expected = ops.modalResponse(1, "-ele", 1, "force")
    ops.wipe()
    _frame("elasticBeamColumn", False)
    _analysis()
    with pytest.raises(Exception):
        ops.modalResponse(1, "-ele", 1, "force")  # neither eigen nor modalProperties
    ops.eigen("-genBandArpack", 2)
    with pytest.raises(Exception):
        ops.modalResponse(1, "-ele", 1, "force")  # same eigenvalues, but no modalProperties
    ops.modalProperties("-unorm")
    assert _parallel(ops.modalResponse(1, "-ele", 1, "force"), expected) < 1.0e-6


def test_eps_too_small():
    _build("elastic beam", True, True)
    with pytest.raises(Exception):
        ops.modalResponse(1, "-eps", 1.0e-18, "-ele", 1, "force")


def test_wrong_input():
    ops.wipe()
    _frame("elasticBeamColumn", False)
    _analysis()
    with pytest.raises(Exception):
        ops.modalResponse(1, "-ele", 1, "force")  # no modalProperties
    _build("elastic beam", False, True)
    for args in ((0, "-ele", 1, "force"), (3, "-ele", 1, "force"), (1, "-ele", 9, "force"),
                 (1, "-ele", 1, "nothing"), (1, "-node", 1, "force"), (1, "-ele", 1),
                 (1, "-eps", 0.0, "-ele", 1, "force"), (1, "-eps", 1.0e-6)):
        with pytest.raises(Exception):
            ops.modalResponse(*args)
    ops.mass(3, 5000.0, 5000.0, 0.0)
    ops.eigen("-genBandArpack", 2)
    with pytest.raises(Exception):
        ops.modalResponse(1, "-ele", 1, "force")  # eigenvalues have changed
