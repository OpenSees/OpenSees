"""Point and partial (trapezoidal) element loads on the elastic Timoshenko beams (issue #1612)."""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


# A short, deep member, so shear deformation matters: phi = 12 E I/(L^2 G Av)
# is 1.33 for bending about z and 0.56 for bending about y.
L = 1.5
E, G, A = 2.0e8, 8.0e7, 0.02
IZ, AVY = 4.0e-4, 0.004
IY, AVZ, J = 2.5e-4, 0.006, 6.0e-4


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def _close(actual, expected, rel=1.e-9):
    scale = max(abs(v) for v in expected) or 1.
    assert actual == pytest.approx(expected, rel=rel, abs=rel * scale)


def _moment(k, wa, wb, a, b):
    """Integral of the load w(x), linear from wa at x = a to wb at x = b, times x**k."""
    if a == b:
        return 0.
    slope = (wb - wa) / (b - a)
    return ((wa - slope * a) * (b**(k + 1) - a**(k + 1)) / (k + 1)
            + slope * (b**(k + 2) - a**(k + 2)) / (k + 2))


def _cantilever_tip(m0, m1, m2, m3, EI, GAv):
    """Tip deflection and rotation of a cantilever under the load moments m_k."""
    return (3. * L * m2 - m3) / (6. * EI) + m1 / GAv, m2 / (2. * EI)


def _fixed_end_reactions(m0, m1, m2, m3, EI, GAv):
    """Shear and moment reactions at I and J of a fixed-fixed Timoshenko beam.

    The end J of the cantilever is brought back to zero deflection and rotation
    with its flexibility; the reactions at I then follow from statics.
    """
    d0, r0 = _cantilever_tip(m0, m1, m2, m3, EI, GAv)
    f11, f12, f22 = L**3 / (3. * EI) + L / GAv, L**2 / (2. * EI), L / EI
    det = f11 * f22 - f12 * f12
    VJ = -(f22 * d0 - f12 * r0) / det
    MJ = -(f11 * r0 - f12 * d0) / det
    return -m0 - VJ, -MJ - VJ * L - m1, VJ, MJ


def _analyze():
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.integrator("LoadControl", 1.)
    ops.algorithm("Linear")
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    ops.reactions()


END_SUPPORTS = {"free": (0, 0, 0), "roller": (0, 1, 0), "clamped": (0, 1, 1)}


def _model2d(xs, end):
    """Elements between nodes at xs; node 1 at x = 0 fixed, the last node at x = L."""
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    tags = list(range(1, len(xs) + 1))
    for tag, x in zip(tags, xs):
        ops.node(tag, x, 0.)
    ops.fix(tags[0], 1, 1, 1)
    if any(END_SUPPORTS[end]):
        ops.fix(tags[-1], *END_SUPPORTS[end])
    ops.geomTransf("Linear", 1)
    for ele, (i, j) in enumerate(zip(tags[:-1], tags[1:]), 1):
        ops.element("ElasticTimoshenkoBeam", ele, i, j, E, G, A, IZ, AVY, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    return tags


def _results(tags):
    return (ops.nodeDisp(tags[-1]) + ops.nodeReaction(tags[0])
            + ops.nodeReaction(tags[-1]))


@pytest.mark.parametrize("end", ["free", "roller", "clamped"])
@pytest.mark.parametrize("aOverL", [.3, .7])
def test_2d_point_load_matches_nodal_load_on_split_member(end, aOverL):
    P, N = -12., 5.
    tags = _model2d([0., L], end)
    ops.eleLoad("-ele", 1, "-type", "-beamPoint", P, aOverL, N)
    _analyze()
    actual = _results(tags)

    ops.wipe()
    tags = _model2d([0., aOverL * L, L], end)
    ops.load(2, N, P, 0.)
    _analyze()
    _close(actual, _results(tags))


@pytest.mark.parametrize("end", ["free", "roller", "clamped"])
@pytest.mark.parametrize("a,b", [(.2, .7), (0., .5), (.4, 1.)])
def test_2d_partial_uniform_load_matches_uniform_load_on_split_member(end, a, b):
    w, wx = -8., 3.
    tags = _model2d([0., L], end)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", w, wx, a, b)
    _analyze()
    actual = _results(tags)

    ops.wipe()
    xs = sorted({0., a * L, b * L, L})
    tags = _model2d(xs, end)
    ops.eleLoad("-ele", xs.index(a * L) + 1, "-type", "-beamUniform", w, wx)
    _analyze()
    _close(actual, _results(tags))


@pytest.mark.parametrize("start,end", [(-3., -3.), (-3., 0.), (0., -3.), (-3., 2.)])
@pytest.mark.parametrize("a,b", [(0., 1.), (.2, .8), (.4, .4)])
def test_2d_cantilever_tip_matches_closed_form(start, end, a, b):
    axial = (1., -2.)
    tags = _model2d([0., L], "free")
    ops.eleLoad("-ele", 1, "-type", "-beamUniform",
                start, axial[0], a, b, end, axial[1])
    _analyze()
    m = [_moment(k, start, end, a * L, b * L) for k in range(4)]
    uy, rz = _cantilever_tip(*m, E * IZ, G * AVY)
    ux = _moment(1, *axial, a * L, b * L) / (E * A)
    _close(ops.nodeDisp(tags[-1]), [ux, uy, rz])


@pytest.mark.parametrize("start,end", [(-3., -3.), (-3., 0.), (0., -3.), (-3., 2.)])
@pytest.mark.parametrize("a,b", [(0., 1.), (.2, .8), (.1, .45)])
def test_2d_fixed_end_forces_match_closed_form(start, end, a, b):
    tags = _model2d([0., L], "clamped")
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", start, 0., a, b, end, 0.)
    _analyze()
    m = [_moment(k, start, end, a * L, b * L) for k in range(4)]
    VI, MI, VJ, MJ = _fixed_end_reactions(*m, E * IZ, G * AVY)
    _close(ops.nodeReaction(tags[0]) + ops.nodeReaction(tags[-1]),
           [0., VI, MI, 0., VJ, MJ])


def _model3d(end):
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0., 0., 0.)
    ops.node(2, L, 0., 0.)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    if end == "clamped":
        ops.fix(2, 0, 1, 1, 1, 1, 1)
    ops.geomTransf("Linear", 1, 0., 0., 1.)
    ops.element("ElasticTimoshenkoBeam", 1, 1, 2, E, G, A, J, IY, IZ, AVY, AVZ, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)


LOADS_3D = [
    # (wy at a, wz at a, wx at a, a, b, wy at b, wz at b, wx at b)
    (-3., 2., 1., 0., 1., -3., 2., 1.),
    (-3., 0., 1., .2, .8, 1., -4., -2.),
    (0., -3., 0., .1, .6, -5., 2., 3.),
]


def _load_moments_3d(load):
    wya, wza, wxa, a, b, wyb, wzb, wxb = load
    my = [_moment(k, wya, wyb, a * L, b * L) for k in range(4)]
    mz = [_moment(k, wza, wzb, a * L, b * L) for k in range(4)]
    mx = _moment(1, wxa, wxb, a * L, b * L)
    return my, mz, mx


@pytest.mark.parametrize("load", LOADS_3D)
def test_3d_cantilever_tip_matches_closed_form(load):
    _model3d("free")
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", *load)
    _analyze()
    my, mz, mx = _load_moments_3d(load)
    uy, rz = _cantilever_tip(*my, E * IZ, G * AVY)
    uz, ry = _cantilever_tip(*mz, E * IY, G * AVZ)
    _close(ops.nodeDisp(2), [mx / (E * A), uy, uz, 0., -ry, rz])


@pytest.mark.parametrize("load", LOADS_3D)
def test_3d_fixed_end_forces_match_closed_form(load):
    load = load[:2] + (0.,) + load[3:7] + (0.,)
    _model3d("clamped")
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", *load)
    _analyze()
    my, mz, _ = _load_moments_3d(load)
    VyI, MzI, VyJ, MzJ = _fixed_end_reactions(*my, E * IZ, G * AVY)
    VzI, MyI, VzJ, MyJ = _fixed_end_reactions(*mz, E * IY, G * AVZ)
    _close(ops.nodeReaction(1) + ops.nodeReaction(2),
           [0., VyI, VzI, 0., -MyI, MzI, 0., VyJ, VzJ, 0., -MyJ, MzJ])


@pytest.mark.parametrize("end", ["free", "clamped"])
@pytest.mark.parametrize("aOverL", [.25, .6])
def test_3d_point_load_matches_closed_form(end, aOverL):
    Py, Pz, N = -12., 7., 0. if end == "clamped" else 5.
    _model3d(end)
    ops.eleLoad("-ele", 1, "-type", "-beamPoint", Py, Pz, aOverL, N)
    _analyze()
    x = aOverL * L
    my = [Py * x**k for k in range(4)]
    mz = [Pz * x**k for k in range(4)]
    if end == "free":
        uy, rz = _cantilever_tip(*my, E * IZ, G * AVY)
        uz, ry = _cantilever_tip(*mz, E * IY, G * AVZ)
        _close(ops.nodeDisp(2), [N * x / (E * A), uy, uz, 0., -ry, rz])
    else:
        VyI, MzI, VyJ, MzJ = _fixed_end_reactions(*my, E * IZ, G * AVY)
        VzI, MyI, VzJ, MyJ = _fixed_end_reactions(*mz, E * IY, G * AVZ)
        _close(ops.nodeReaction(1) + ops.nodeReaction(2),
               [0., VyI, VzI, 0., -MyI, MzI, 0., VyJ, VzJ, 0., -MyJ, MzJ])


@pytest.mark.parametrize("ndm", [2, 3])
def test_full_length_partial_load_matches_uniform_load(ndm):
    results = []
    for partial in (False, True):
        ops.wipe()
        if ndm == 2:
            tags = _model2d([0., L], "free")
            uniform = (-4., 3.)
        else:
            _model3d("free")
            tags = [1, 2]
            uniform = (-4., 2., 3.)
        # The full extent with end values makes the command build a partial load.
        args = uniform + (0., 1.) + uniform if partial else uniform
        ops.eleLoad("-ele", 1, "-type", "-beamUniform", *args)
        _analyze()
        results.append(ops.nodeDisp(tags[-1]) + ops.eleForce(1))
    _close(results[1], results[0])
