"""TimberHoffman3D in a fibre section. Units lb, in. Green Douglas-fir values."""
import math

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

E1, G12, G13, G23, FC, FT = 1.51e6, 96640., 96640., 10570., 3784., 5800.
TIMBER = (E1, 75500., 75500., .374, .374, .40, G12, G13, G23, FC, 382., 382., FT, 300., 300., 904., 904., 250.,
          31985.5108, FC, 1., 1.58334045, 60., 1.5, 1.5, 0., 10.)
D = 12.


def section(material=TIMBER, name="TimberHoffman3D"):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0., 0., 0.)
    ops.node(2, 0., 0., 0.)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.nDMaterial(name, 1, *material)
    ops.section("NDFiber", 1)
    ops.patch("circ", 1, 24, 16, 0., 0., 0., D/2., 0., 360.)
    ops.element("zeroLengthSection", 1, 1, 2, 1)


def solve(load, dof, increment, steps):
    """Displacement control of one section deformation. Returns (deformation, load) pairs."""
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, *load)
    ops.system("UmfPack")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1e-10, 25)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", 2, dof, increment)
    ops.analysis("Static")
    out = []
    for _ in range(steps):
        assert ops.analyze(1) == 0
        out.append((ops.nodeDisp(2, dof), ops.getTime()))
    return out


def unit(dof):
    return [1. if i == dof else 0. for i in range(1, 7)]


def test_elastic_stiffness():
    area, inertia = math.pi*D**2/4., math.pi*D**4/64.
    section()
    u, n = solve(unit(1), 1, 1e-5, 1)[0]
    assert n/u == pytest.approx(E1*area, rel=.01)
    section()
    u, m = solve(unit(6), 6, 1e-6, 1)[0]
    assert m/u == pytest.approx(E1*inertia, rel=.01)


def test_both_shear_directions_use_the_along_grain_modulus():
    # 12 and 31 must not be swapped with the weak rolling shear 23
    stiffness = []
    for dof in (2, 3):
        section()
        v, q = solve(unit(dof), dof, 1e-6, 1)[0]
        stiffness.append(q/v)
    assert stiffness[0] == pytest.approx(stiffness[1], rel=1e-6)
    assert .8*G12 < stiffness[0]/(math.pi*D**2/4.) < 1.01*G12


def test_crushing_strength():
    area = math.pi*D**2/4.
    section()
    path = solve(unit(1), 1, -1e-4, 60)
    peak = max(-n for _, n in path)/area
    assert peak == pytest.approx(FC, rel=.02)
    assert -path[-1][1]/area < peak    # softening


def test_bending_capacity():
    section()
    path = solve(unit(6), 6, .012/D/120, 120)
    curvature, moment = max(path, key=lambda r: r[1])
    elastic_limit = FC*math.pi*D**3/32.
    assert moment > 1.1*elastic_limit
    assert .007 < curvature*D < .012
