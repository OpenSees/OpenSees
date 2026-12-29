"""BeamColumnJoint2d and 3d must not add mass or damping to the model.

getMass() and getDamp() used to return the stiffness matrix of the element.
"""
import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

# nodal mass of each free equation (x, y and rotation of nodes 2, 3 and 4)
MASS = [2.0, 2.0, 0.1] * 3


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def build_model(ndm):
    """A joint with its lower node fixed and a mass on the other three nodes"""
    ndf = 3 if ndm == 2 else 6
    ops.wipe()
    ops.model('basic', '-ndm', ndm, '-ndf', ndf)
    for tag, x, y in ((1, 0.0, -0.2), (2, 0.2, 0.0), (3, 0.0, 0.2), (4, -0.2, 0.0)):
        ops.node(tag, x, y, *([0.0] * (ndm - 2)))
    ops.fix(1, *([1] * ndf))
    for tag in (2, 3, 4):
        if ndm == 2:
            ops.mass(tag, 2.0, 2.0, 0.1)
        else:
            # the joint only has stiffness in its own plane
            ops.fix(tag, 0, 0, 1, 1, 1, 0)
            ops.mass(tag, 2.0, 2.0, 0.0, 0.0, 0.0, 0.1)

    for tag in range(1, 14):
        ops.uniaxialMaterial('Elastic', tag, 1.0e6 * (1.0 + 0.1 * tag))
    ops.element('beamColumnJoint', 1, 1, 2, 3, 4, *range(1, 14))


def setup_analysis(*integrator):
    ops.constraints('Plain')
    ops.numberer('Plain')
    ops.system('FullGeneral')
    ops.test('NormUnbalance', 1.0e-8, 10)
    ops.algorithm('Newton')
    ops.integrator(*integrator)
    ops.analysis('Transient')


def assembled_matrix(ndm, m, c, k):
    """Return m*M + c*C + k*K as a list of rows"""
    build_model(ndm)
    setup_analysis('GimmeMCK', m, c, k, 0.0)
    ops.analyze(1, 0.0)
    n = ops.systemSize()
    assert n == len(MASS)
    values = ops.printA('-ret')
    return [values[i * n:(i + 1) * n] for i in range(n)]


@pytest.mark.parametrize('ndm', [2, 3])
def test_mass_matrix_holds_only_the_nodal_masses(ndm):
    matrix = assembled_matrix(ndm, 1.0, 0.0, 0.0)
    for i, row in enumerate(matrix):
        expected = [MASS[i] if j == i else 0.0 for j in range(len(MASS))]
        assert row == pytest.approx(expected, abs=1e-12)


@pytest.mark.parametrize('ndm', [2, 3])
def test_damping_matrix_is_zero(ndm):
    for row in assembled_matrix(ndm, 0.0, 1.0, 0.0):
        assert row == pytest.approx([0.0] * len(MASS), abs=1e-12)


@pytest.mark.parametrize('ndm', [2, 3])
def test_first_mode_uses_the_nodal_masses(ndm):
    """K * phi = lambda * M * phi, with M from the nodal masses alone"""
    stiff = assembled_matrix(ndm, 0.0, 0.0, 1.0)
    build_model(ndm)
    eigenvalue = ops.eigen('-fullGenLapack', 1)[0]
    dofs = (1, 2, 3) if ndm == 2 else (1, 2, 6)
    phi = [ops.nodeEigenvector(node, 1, dof) for node in (2, 3, 4) for dof in dofs]
    elastic = [sum(k * p for k, p in zip(row, phi)) for row in stiff]
    inertia = [eigenvalue * m * p for m, p in zip(MASS, phi)]
    assert elastic == pytest.approx(inertia, rel=1e-6, abs=1e-6 * max(map(abs, inertia)))


@pytest.mark.parametrize('ndm', [2, 3])
def test_transient_analysis_converges(ndm):
    build_model(ndm)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    ops.load(3, 1.0e3, *([0.0] * (2 if ndm == 2 else 5)))
    setup_analysis('Newmark', 0.5, 0.25)
    assert ops.analyze(20, 0.001) == 0
