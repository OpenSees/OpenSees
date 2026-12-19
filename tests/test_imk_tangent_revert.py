"""Regression test for the IMK materials' tangent after a failed step (#1874).

A zeroLength element with an IMK material is loaded elastically and the state
is committed. A load step beyond the material's capping strength then fails to
converge, so the static analysis reverts the domain to the last commit. The material must then return the committed (elastic) tangent, not the
tangent of the failed trial step.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

KE = 1000.0
FY = 10.0  # yield displacement FY / KE = 0.01

# dp, dpc, du, Fy, FmaxFy, FresFy for one loading direction
BACKBONE = [0.04, 0.1, 0.4, FY, 1.1, 0.2]

MATERIALS = {
    # LamdaS, LamdaC, LamdaK, Cs, Cc, Ck, D_pos, D_neg
    "IMKBilin": BACKBONE + BACKBONE + [10.0, 10.0, 10.0, 1.0, 1.0, 1.0, 1.0, 1.0],
    # LamdaS, LamdaC, LamdaA, LamdaK, Cs, Cc, Ca, Ck, D_pos, D_neg
    "IMKPeakOriented": BACKBONE + BACKBONE
    + [10.0, 10.0, 10.0, 10.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
    # ... as IMKPeakOriented, then kappaF, kappaD
    "IMKPinching": BACKBONE + BACKBONE
    + [10.0, 10.0, 10.0, 10.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.5, 0.5],
}


def material_tangent():
    return ops.eleResponse(1, "material", "1", "tangent")[0]


@pytest.mark.parametrize("material", sorted(MATERIALS))
def test_tangent_after_failed_step(material):
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0)
    ops.fix(1, 1)
    ops.uniaxialMaterial(material, 1, KE, *MATERIALS[material])
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)

    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.algorithm("Newton")

    # Five elastic load steps (force 5, displacement 0.005), committed
    ops.test("NormDispIncr", 1e-10, 20)
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(5) == 0
    committed = material_tangent()
    assert committed == pytest.approx(KE)

    # A load step to 20, above the capping strength of 11, that cannot
    # converge: the analysis reverts the domain to the last commit
    ops.test("NormDispIncr", 1e-10, 1)
    ops.integrator("LoadControl", 15.0)
    ops.analysis("Static")
    assert ops.analyze(1) < 0

    assert material_tangent() == pytest.approx(committed)

    ops.wipe()
