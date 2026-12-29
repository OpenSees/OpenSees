"""Verification tests for the Cable uniaxial material.

Strain is measured from the prestressed state. For a cable of length L and
unit weight w the stress s follows from

    strain = (s - Ps)/E*(1 + (w*L)**2/(24*s**2))
             + (w*L)**2/24*(1/Ps**2 - 1/s**2)

1. Stress: the material returns the root of this equation.
2. Units: the same cable gives the same stress in N, kN and MN.
3. Tangent: it matches a central finite difference of the stress.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


# Prestress 400 MPa, E = 195 GPa, 77 kN/m3, 200 m
PRESTRESS, E, WEIGHT, LENGTH = 400.0e6, 195.0e9, 77.0e3, 200.0

# strain, stress in MPa
EXPECTED = [(-0.001, 229.5556), (0.0003, 455.7319), (0.001, 588.5149)]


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
    assert cable(strain)[1] == pytest.approx(slope, rel=1.0e-3)
