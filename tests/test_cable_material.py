"""Verification tests for the Cable uniaxial material.

Strain is measured from the prestressed state. For a cable of length L and
unit weight w the stress s follows from

    strain = (s - Ps)/E*(1 + (w*L)**2/(24*s**2))
             + (w*L)**2/24*(1/Ps**2 - 1/s**2)

1. Stress: the material returns the root of this equation.
2. Units: the same cable gives the same stress in N, kN and MN.
3. Tangent: it matches a central finite difference of the stress.
4. No weight: a linear bar, and no stress or stiffness once it is slack.
5. Start: before any strain is set the stress is the prestress.
6. Input: prestress and E must be greater than zero.
7. Print: the JSON output of the model is valid.
8. Initial tangent: a truss solved with the initial stiffness moves by F*L/(E_t*A).
"""

import json

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


# Prestress 400 MPa, E = 195 GPa, 77 kN/m3, 200 m
PRESTRESS, E, WEIGHT, LENGTH = 400.0e6, 195.0e9, 77.0e3, 200.0

# strain, stress in MPa
EXPECTED = [(-0.05, 14.3497), (-0.001, 229.5556), (0.0003, 455.7319), (0.001, 588.5149)]


def cable(strain, unit=1.0):
    """Stress and tangent, with forces in multiples of `unit` newtons."""
    ops.wipe()
    ops.uniaxialMaterial("Cable", 1, PRESTRESS / unit, E / unit, WEIGHT / unit, LENGTH)
    ops.testUniaxialMaterial(1)
    ops.setStrain(strain)
    return ops.getStress() * unit, ops.getTangent() * unit


@pytest.mark.parametrize("unit", [1.0, 1.0e3, 1.0e6])
@pytest.mark.parametrize("strain, expected", EXPECTED)
def test_stress(strain, expected, unit):
    stress, _ = cable(strain, unit)
    assert stress / 1.0e6 == pytest.approx(expected, rel=1.0e-5)


@pytest.mark.parametrize("strain", [strain for strain, _ in EXPECTED])
def test_tangent(strain):
    h = 1.0e-6
    slope = (cable(strain + h)[0] - cable(strain - h)[0]) / (2.0 * h)
    assert slope > 0.0
    assert cable(strain)[1] == pytest.approx(slope, rel=1.0e-3)


@pytest.mark.parametrize("strain", [-0.03, -0.003, -0.001, 0.0, 0.001])
def test_no_weight(strain):
    # Slack below -PRESTRESS/E = -0.00205
    ops.wipe()
    ops.uniaxialMaterial("Cable", 1, PRESTRESS, E, 0.0, LENGTH)
    ops.testUniaxialMaterial(1)
    ops.setStrain(strain)
    taut = strain > -PRESTRESS / E
    assert ops.getStress() == pytest.approx(PRESTRESS + E * strain if taut else 0.0, rel=1.0e-6)
    assert ops.getTangent() == pytest.approx(E if taut else 0.0, rel=1.0e-6)


def test_starts_at_prestress():
    ops.wipe()
    ops.uniaxialMaterial("Cable", 1, PRESTRESS, E, WEIGHT, LENGTH)
    ops.testUniaxialMaterial(1)
    wl2 = (WEIGHT * LENGTH) ** 2
    tangent = 1.0 / ((1.0 + wl2 / (24.0 * PRESTRESS**2)) / E + wl2 / (12.0 * PRESTRESS**3))
    assert ops.getStress() == pytest.approx(PRESTRESS, rel=1.0e-6)
    assert ops.getTangent() == pytest.approx(tangent, rel=1.0e-6)


@pytest.mark.parametrize("prestress, modulus", [(0.0, E), (-PRESTRESS, E), (PRESTRESS, 0.0), (PRESTRESS, -E)])
def test_invalid_input(prestress, modulus):
    ops.wipe()
    with pytest.raises(ops.OpenSeesError):
        ops.uniaxialMaterial("Cable", 1, prestress, modulus, WEIGHT, LENGTH)


def test_print_json(tmp_path):
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.uniaxialMaterial("Cable", 1, PRESTRESS, E, WEIGHT, LENGTH)
    path = tmp_path / "model.json"
    ops.printModel("-JSON", "-file", str(path))
    ops.wipe()
    (material,) = json.loads(path.read_text())["StructuralAnalysisModel"]["properties"]["uniaxialMaterials"]
    assert material["name"] in (1, "1")
    assert material["type"] == "CableMaterial"
    assert [material[key] for key in ("prestress", "E", "effUnitWeight", "L")] == pytest.approx([PRESTRESS, E, WEIGHT, LENGTH])


def test_initial_tangent():
    area, extra = 1.0e-3, 1.0e6
    tangent = cable(0.0)[1]
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, LENGTH)
    ops.fix(1, 1)
    ops.uniaxialMaterial("Cable", 1, PRESTRESS, E, WEIGHT, LENGTH)
    ops.element("truss", 1, 1, 2, area, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    # The prestress takes up the first part of the load
    ops.load(2, area * (PRESTRESS + extra))
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear", "-initial")
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    displacement = ops.nodeDisp(2, 1)
    ops.wipe()
    assert displacement == pytest.approx(extra * LENGTH / tangent, rel=1.0e-4)
