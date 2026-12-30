"""
Trial plastic displacements of friction and plasticity bearings must not leak
into the committed state.

The bearing elements below store the trial plastic displacement in ubPlastic
and copy it to ubPlasticC in commitState(). ubPlastic has to be reset to the
committed value when the converged state is elastic and when a trial step is
rejected (revertToLastCommit). Otherwise the element commits sliding that never
occurred and its force jumps while the node stands still.
"""

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

W = 1000.0          # vertical load
MU = 0.05           # friction coefficient
R = 2.0             # effective radius
FY = MU*W           # characteristic strength
KI = FY/0.001       # initial shear stiffness
KV = 1.0e6          # vertical stiffness
KA = 1.0e9          # stiff spring used to impose the horizontal displacement

ELEMENTS = [
    ("singleFPBearing", 2), ("singleFPBearing", 3),
    ("flatSliderBearing", 2), ("flatSliderBearing", 3),
    ("RJWatsonEqsBearing", 2), ("RJWatsonEqsBearing", 3),
    ("elastomericBearingPlasticity", 2), ("elastomericBearingPlasticity", 3),
    ("FPBearingPTV", 3),
]


def build(name, ndm, kx):
    """One bearing under the load W with a horizontal spring kx in parallel."""
    ops.wipe()
    three = ndm == 3
    ops.model("basic", "-ndm", ndm, "-ndf", 6 if three else 3)
    for node in (1, 2):
        ops.node(node, *([0.0]*ndm))
    ops.fix(1, *([1]*(6 if three else 3)))
    ops.fix(2, *((0, 1, 0, 1, 1, 1) if three else (0, 0, 1)))

    ops.uniaxialMaterial("Elastic", 1, KV)
    ops.uniaxialMaterial("Elastic", 2, 1.0)
    ops.uniaxialMaterial("Elastic", 3, W/R)
    ops.uniaxialMaterial("Elastic", 4, kx)
    ops.frictionModel("Coulomb", 1, MU)

    if three:
        mats = ("-P", 1, "-T", 2, "-My", 2, "-Mz", 2)
        orient = ("-orient", 0, 0, 1, 1, 0, 0)
    else:
        mats = ("-P", 1, "-Mz", 2)
        orient = ("-orient", 0, 1, 0, -1, 0, 0)
    tol = ("-iter", 100, 1e-9)

    if name == "singleFPBearing":
        ops.element(name, 1, 1, 2, 1, R, KI, *mats, *orient, *tol)
    elif name == "flatSliderBearing":
        ops.element(name, 1, 1, 2, 1, KI, *mats, *orient, *tol)
    elif name == "RJWatsonEqsBearing":
        shear = ("-Vy", 3, "-Vz", 3) if three else ("-Vy", 3)
        ops.element(name, 1, 1, 2, 1, KI, *mats[:2], *shear, *mats[2:],
                    *orient, *tol)
    elif name == "elastomericBearingPlasticity":
        ops.element(name, 1, 1, 2, KI, FY, 0.01, 0.0, 2.0, *mats, *orient)
    elif name == "FPBearingPTV":
        # no pressure, temperature or velocity dependence
        ops.element(name, 1, 1, 2, MU, 0, 5e4, 0, 0.44e-5, 18.0, 0, 100.0,
                    R, 0.1, KI, 1, 2, 2, 2, 0, 0, 1, 1, 0, 0, 0.0, 0, 0.0,
                    100, 1e-9, 3)
    ops.element("zeroLength", 2, 1, 2, "-mat", 4, "-dir", 1)

    load(1, 0.0, -W, ndm)
    analysis(1e-6, 50)
    assert ops.analyze(1) == 0
    ops.loadConst("-time", 0.0)


def load(tag, fx, fv, ndm):
    ops.timeSeries("Constant", tag)
    ops.pattern("Plain", tag, tag)
    ops.load(2, *((fx, 0, fv, 0, 0, 0) if ndm == 3 else (fx, fv, 0)))


def analysis(tol, max_iter, step=1.0, algorithm=("Newton",)):
    ops.wipeAnalysis()
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", tol, max_iter, 0)
    ops.algorithm(*algorithm)
    ops.integrator("LoadControl", step)
    ops.analysis("Static")


def held_node_forces(name, ndm, reject):
    """Move the node to 10 mm and hold it at 9.5 mm; return the shear forces."""
    build(name, ndm, KA)
    u, tag, forces = 0.0, 10, []
    for k, target in enumerate((0.0100, 0.0095, 0.0095, 0.0095, 0.0095)):
        if k == 2 and reject:
            # trial towards 100 mm that can never pass the test
            load(tag, (0.100 - u)*KA, 0.0, ndm)
            analysis(-1.0, 1)
            assert ops.analyze(1) != 0
            ops.remove("loadPattern", tag)
            tag += 1
        load(tag, (target - u)*KA, 0.0, ndm)
        analysis(1e-3, 50)
        assert ops.analyze(1) == 0
        assert ops.nodeDisp(2, 1) == pytest.approx(target, abs=1e-6)
        u, tag = target, tag + 1
        forces.append(ops.eleResponse(1, "force")[6 if ndm == 3 else 3])
    return forces


@pytest.mark.parametrize("name,ndm", ELEMENTS)
def test_rejected_step_leaves_no_sliding(name, ndm):
    expected = held_node_forces(name, ndm, reject=False)
    forces = held_node_forces(name, ndm, reject=True)
    assert forces == pytest.approx(expected, abs=1e-2*FY)


def cyclic_displacements(name, ndm, steps, algorithm):
    """Load history 0, 80, -80, 80, 0; displacement at every half branch."""
    build(name, ndm, 100.0)
    ops.timeSeries("Path", 9, "-time", 0, 1, 2, 3, 4,
                   "-values", 0, 80, -80, 80, 0)
    ops.pattern("Plain", 9, 9)
    ops.load(2, *((1, 0, 0, 0, 0, 0) if ndm == 3 else (1, 0, 0)))
    analysis(1e-8, 200, 1.0/steps, algorithm)
    disp = []
    for k in range(4*steps):
        assert ops.analyze(1) == 0
        if (k + 1) % (steps//2) == 0:
            disp.append(ops.nodeDisp(2, 1))
    return disp


def test_elastic_step_after_plastic_iterations():
    """No rejected steps: the line search visits plastic trial states."""
    line_search = ("NewtonLineSearch", "-type", "RegulaFalsi", "-tol", 0.6)
    expected = cyclic_displacements("singleFPBearing", 3, 4000, ("Newton",))
    disp = cyclic_displacements("singleFPBearing", 3, 40, line_search)
    assert disp == pytest.approx(expected, abs=1e-3)
