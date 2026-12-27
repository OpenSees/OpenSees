"""Shear walls meshed with shell elements, against hand calculations.

Cantilever walls 9 m high, clamped at the base, with a rigid floor at the top
(rigidDiaphragm) whose rotation about the vertical axis is held, so the wall
bends without twisting. Straight, L-shaped and T-shaped walls; the legs of a
wall share their nodes along the junction, and every leg is meshed on its
centre line with ElasticMembranePlateSection shells 0.25 m wide and high.

Reference values (E = 32e6 kPa, nu = 0.2, t = 0.20 m, load 100 kN at the top):
  top displacement  bending of the whole thin-walled section, with its product
                    of inertia, plus shear in the legs parallel to the load:
                    straight 4 m wall 0.8132 mm; L of 3 m and 2 m legs
                    1.3104 mm (load along x) and 3.3071 mm (along y), and
                    1.1274 mm across the load in both cases (the L is
                    unsymmetric); T of a 3 m flange and a 2.5 m web 1.8163 mm
                    (x) and 1.2649 mm (y).
                    Approximations of the hand value: shear area 5/6 of the
                    legs parallel to the load, as for a rectangle (in a flanged
                    section the web shear is closer to uniform: about 1 % on
                    the displacement), and no restraint of the Poisson effect
                    by the clamped base. ShellMITC4, ASDShellQ4 and ShellDKGQ
                    are within 1.5 % at this mesh; the tolerance is 3 % of the
                    displacement along the load, for both components.
  forces on a cut   the end forces (eleForce) of the elements just above a
                    cut, on their nodes at the cut, summed at the section
                    centroid: -P along the load, moment -P(H - z) or +P(H - z)
                    about the other horizontal axis, nothing else, to 1e-6
                    (equilibrium). The torsion held by the floor is the same
                    on every cut.

The helpers handle straight legs parallel to x or y that meet at the end of at
least one of them; they refuse anything else.
"""
import math

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

E = 32.0e6
NU = 0.2
G = E / (2 * (1 + NU))
T = 0.20
H = 9.0
P = 100.0
MESH = 0.25

STRAIGHT = [(0.0, 0.0, 4.0, 0.0)]
L_SHAPE = [(0.0, 0.0, 3.0, 0.0), (0.0, 0.0, 0.0, 2.0)]
T_SHAPE = [(-1.5, 0.0, 1.5, 0.0), (0.0, 0.0, 0.0, 2.5)]
SHAPES = {"straight": STRAIGHT, "L": L_SHAPE, "T": T_SHAPE}
ELEMENTS = ["ShellMITC4", "ASDShellQ4", "ShellDKGQ"]


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def section(legs):
    """Thin-walled section on the centre lines: area, centroid, Ixx = sum y^2 dA,
    Iyy = sum x^2 dA, Ixy, and the area of the legs along x and along y."""
    parts = []                                      # (area, cx, cy, own Ixx, own Iyy)
    for x1, y1, x2, y2 in legs:
        assert (x1 == x2) != (y1 == y2), "legs must be parallel to x or y"
        L = math.hypot(x2 - x1, y2 - y1)
        along_x = abs(y2 - y1) < 1e-9
        parts.append((L * T, (x1 + x2) / 2, (y1 + y2) / 2,
                      L * T ** 3 / 12 if along_x else T * L ** 3 / 12,
                      T * L ** 3 / 12 if along_x else L * T ** 3 / 12))
    A = sum(p[0] for p in parts)
    cx = sum(p[0] * p[1] for p in parts) / A
    cy = sum(p[0] * p[2] for p in parts) / A
    Ixx = sum(p[3] + p[0] * (p[2] - cy) ** 2 for p in parts)
    Iyy = sum(p[4] + p[0] * (p[1] - cx) ** 2 for p in parts)
    Ixy = sum(p[0] * (p[1] - cx) * (p[2] - cy) for p in parts)
    Ax = sum(math.hypot(x2 - x1, y2 - y1) * T for x1, y1, x2, y2 in legs if abs(y2 - y1) < 1e-9)
    return A, cx, cy, Ixx, Iyy, Ixy, Ax, A - Ax


def hand(legs, Px, Py):
    """Top displacement (ux, uy) of the cantilever, rotation about z held at the top."""
    A, cx, cy, Ixx, Iyy, Ixy, Ax, Ay = section(legs)
    k = 3 * E / H ** 3
    a, b, d = k * Iyy, k * Ixy, k * Ixx             # bending stiffness [[a, b], [b, d]]
    det = a * d - b * b
    fxx, fxy, fyy = d / det, -b / det, a / det
    fxx += H / (G * 5 / 6 * Ax) if Ax else 0.0
    fyy += H / (G * 5 / 6 * Ay) if Ay else 0.0
    return fxx * Px + fxy * Py, fxy * Px + fyy * Py


def build(legs, element):
    """Mesh the legs, clamp the base, join the top to a rigid floor. Returns the
    floor node, the centroid, the nodes {(x, y, z): tag}, the elements
    [(tag, nodes, bottom z)] and the mesh levels."""
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.section("ElasticMembranePlateSection", 1, E, NU, T, 0.0)
    ends = [(x, y) for x1, y1, x2, y2 in legs for x, y in ((x1, y1), (x2, y2))]
    for i, (ax1, ay1, ax2, ay2) in enumerate(legs):  # legs that cross away from their ends share no node
        for bx1, by1, bx2, by2 in legs[i + 1:]:
            if (ay1 == ay2) != (by1 == by2):
                (hx1, hy, hx2, _), (vx, vy1, _, vy2) = sorted(
                    [(ax1, ay1, ax2, ay2), (bx1, by1, bx2, by2)], key=lambda leg: leg[1] != leg[3])
                inside_h = min(hx1, hx2) < vx < max(hx1, hx2)
                inside_v = min(vy1, vy2) < hy < max(vy1, vy2)
                assert not (inside_h and inside_v), "legs crossing away from their ends are not supported"
    rows = math.ceil(H / MESH - 1e-9)
    levels = [H * i / rows for i in range(rows + 1)]
    tags, elements = {}, []

    def node(x, y, z):
        key = (round(x, 6), round(y, 6), round(z, 6))
        if key not in tags:
            tags[key] = len(tags) + 1
            ops.node(tags[key], x, y, z)
        return tags[key]

    for x1, y1, x2, y2 in legs:
        L = math.hypot(x2 - x1, y2 - y1)
        cuts = {0.0, 1.0}
        for x, y in ends:                           # where another leg meets this one
            s = ((x - x1) * (x2 - x1) + (y - y1) * (y2 - y1)) / L ** 2
            if 0 < s < 1 and math.hypot(x1 + s * (x2 - x1) - x, y1 + s * (y2 - y1) - y) < 1e-6:
                cuts.add(s)
        cuts = sorted(cuts)
        stations = []
        for s0, s1 in zip(cuts, cuts[1:]):
            n = math.ceil((s1 - s0) * L / MESH - 1e-9)
            stations += [s0 + (s1 - s0) * i / n for i in range(n)]
        stations.append(1.0)
        points = [(x1 + s * (x2 - x1), y1 + s * (y2 - y1)) for s in stations]
        for (xa, ya), (xb, yb) in zip(points, points[1:]):
            for za, zb in zip(levels, levels[1:]):
                four = (node(xa, ya, za), node(xb, yb, za), node(xb, yb, zb), node(xa, ya, zb))
                elements.append((len(elements) + 1, four, za))
                ops.element(element, len(elements), *four, 1)
    for (x, y, z), tag in tags.items():
        if abs(z) < 1e-6:
            ops.fix(tag, 1, 1, 1, 1, 1, 1)
    cx, cy = section(legs)[1:3]
    floor = len(tags) + 1
    ops.node(floor, cx, cy, H)
    ops.fix(floor, 0, 0, 1, 1, 1, 1)                # rotation about z held: bending without twist
    ops.rigidDiaphragm(3, floor, *(tag for (x, y, z), tag in tags.items() if abs(z - H) < 1e-6))
    return floor, (cx, cy), tags, elements, levels


def solve(floor, Px, Py):
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(floor, Px, Py, 0.0, 0.0, 0.0, 0.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    return ops.nodeDisp(floor, 1), ops.nodeDisp(floor, 2)


def cut(tags, elements, z, centre):
    """End forces of the elements just above height z on their nodes at z,
    summed at the centroid (x, y) of the section at z: (Fx, Fy, Fz, Mx, My, Mz)."""
    coords = {tag: key for key, tag in tags.items()}
    total = [0.0] * 6
    for tag, four, bottom in elements:
        if abs(bottom - z) > 1e-9:
            continue
        forces = ops.eleForce(tag)
        for k, n in enumerate(four):
            x, y, zn = coords[n]
            if abs(zn - z) > 1e-9:
                continue
            f = forces[6 * k: 6 * k + 6]
            rx, ry = x - centre[0], y - centre[1]
            total[0] += f[0]
            total[1] += f[1]
            total[2] += f[2]
            total[3] += f[3] + ry * f[2]
            total[4] += f[4] - rx * f[2]
            total[5] += f[5] + rx * f[1] - ry * f[0]
    return total


CASES = [("straight", P, 0.0), ("L", P, 0.0), ("L", 0.0, P), ("T", P, 0.0), ("T", 0.0, P)]


@pytest.mark.parametrize("element", ELEMENTS)
@pytest.mark.parametrize("shape, Px, Py", CASES)
def test_top_displacement(element, shape, Px, Py):
    legs = SHAPES[shape]
    floor = build(legs, element)[0]
    found = solve(floor, Px, Py)
    expected = hand(legs, Px, Py)
    main = 0 if Px else 1
    tolerance = 0.03 * abs(expected[main])
    assert found[main] == pytest.approx(expected[main], abs=tolerance)
    assert found[1 - main] == pytest.approx(expected[1 - main], abs=tolerance)


@pytest.mark.parametrize("element", ELEMENTS)
@pytest.mark.parametrize("shape, Px, Py", CASES)
def test_forces_on_a_cut_balance_the_load(element, shape, Px, Py):
    floor, centre, tags, elements, levels = build(SHAPES[shape], element)
    solve(floor, Px, Py)
    z = levels[len(levels) // 2]
    arm = H - z
    found = cut(tags, elements, z, centre)
    expected = [-Px, -Py, 0.0, Py * arm, -Px * arm]
    for value, target in zip(found[:5], expected):
        assert value == pytest.approx(target, abs=1e-6 * P * H)
    lower = cut(tags, elements, levels[len(levels) // 4], centre)
    assert lower[5] == pytest.approx(found[5], abs=1e-6 * P * H)
