try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Internal DOFs of ASDShellQ4 (default element, without -noeas).
#
# Equilibrium: no load acts on the four internal DOFs of the membrane. So the section forces
# must be in equilibrium with them after every step, for every algorithm and every damping.
# For a rectangle, the sums of xi*n11, xi*n12, eta*n22 and eta*n12 over the Gauss points
# must be zero.

XI = [-1.0, 1.0, 1.0, -1.0]
ETA = [-1.0, -1.0, 1.0, 1.0]
DAMPING = {'no damping': (0.0, 0.0, 0.0, 0.0),
           'betaK': (0.0, 2.0e-4, 0.0, 0.0),
           'betaKinit': (0.0, 0.0, 2.0e-4, 0.0)}


@pytest.fixture(autouse=True)
def clean_model():
   ops.wipe()
   yield
   ops.wipe()


def define_model():
   """Two square shells in a row, fixed at one end and bent in their plane until they yield."""
   ops.wipe()
   ops.model('basic', '-ndm', 3, '-ndf', 6)
   for i in range(3):
      for j in range(2):
         node = 2*i + j + 1
         ops.node(node, float(i), float(j), 0.0)
         ops.fix(node, *([1]*6 if i == 0 else [0, 0, 1, 1, 1, 0]))
         ops.mass(node, 0.002, 0.002, 0.0, 0.0, 0.0, 1.0e-7)
   ops.nDMaterial('J2Plasticity', 1, 166667.0, 76923.0, 40.0, 40.0, 0.0, 20000.0)
   ops.nDMaterial('PlateFiber', 2, 1)
   ops.section('PlateFiber', 1, 2, 0.1)
   ops.element('ASDShellQ4', 1, 1, 3, 4, 2, 1)
   ops.element('ASDShellQ4', 2, 3, 5, 6, 4, 1)


def define_load(force, *series):
   ops.timeSeries(*series)
   ops.pattern('Plain', 1, 1)
   for node in (5, 6):
      ops.load(node, 0.0, force, 0.0, 0.0, 0.0, 0.0)


def define_analysis(kind, algorithm, *integrator):
   ops.wipeAnalysis()
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1.0e-10, 50)
   ops.algorithm(algorithm)
   ops.integrator(*integrator)
   ops.analysis(kind)


def section_response(name):
   return [ops.eleResponse(element, 'section', str(point), name)
           for element in (1, 2) for point in (1, 2, 3, 4)]


def internal_forces():
   """Forces on the internal DOFs of both shells, divided by the largest membrane force."""
   forces = section_response('force')
   largest = max(abs(n) for point in forces for n in point[:3])
   return [sum(c*point[k] for c, point in zip(coordinate, shell))/largest
           for shell in (forces[:4], forces[4:])
           for coordinate, k in ((XI, 0), (XI, 2), (ETA, 1), (ETA, 2))]


def vibrate(algorithm, damping):
   """Displacements and largest force on an internal DOF under a harmonic load."""
   define_model()
   ops.rayleigh(*DAMPING[damping])
   define_load(1.2, 'Trig', 1, 0.0, 100.0, 0.4)
   define_analysis('Transient', algorithm, 'Newmark', 0.5, 0.25)
   displacements = []
   largest = 0.0
   for _ in range(100):
      assert ops.analyze(1, 0.005) == 0
      displacements.append(ops.nodeDisp(5, 2))
      largest = max(largest, *map(abs, internal_forces()))
   return displacements, largest


@pytest.mark.parametrize('damping', DAMPING)
@pytest.mark.parametrize('algorithm', ['Newton', 'NewtonLineSearch', 'KrylovNewton'])
def test_equilibrium_of_internal_dofs(algorithm, damping):
   assert vibrate(algorithm, damping)[1] == pytest.approx(0.0, abs=1.0e-6)


def test_same_displacements_with_newton():
   expected = vibrate('KrylovNewton', 'no damping')[0]
   assert vibrate('Newton', 'no damping')[0] == pytest.approx(expected, rel=1.0e-7, abs=1.0e-9)
