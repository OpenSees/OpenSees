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
# The Aggregator is not a real shell section. It is used because its initial stiffness is not
# equal to its current stiffness. Its axes are rotated, otherwise the internal DOFs stay small.
#
# Failed step: the strains must be those of the last converged step again, and the analysis
# must go on as if the failed step had not been tried.
#
# Reset: the strains must be zero, and a second run must give the same displacements.

XI = [-1.0, 1.0, 1.0, -1.0]
ETA = [-1.0, -1.0, 1.0, 1.0]
DAMPING = {'no damping': (0.0, 0.0, 0.0, 0.0),
           'betaK': (0.0, 2.0e-4, 0.0, 0.0),
           'betaKinit': (0.0, 0.0, 2.0e-4, 0.0)}
SECTIONS = {'PlateFiber': (1.0, 0.0), 'Aggregator': (0.8, 0.6)}  # direction of the first axis
FAILED_STEPS = {'too few iterations': (2.0, 3), 'overflow': (1.0e200, 1)}  # load, iterations


@pytest.fixture(autouse=True)
def clean_model():
   ops.wipe()
   yield
   ops.wipe()


def define_model(hardening, *options, section='PlateFiber'):
   """Two square shells in a row, fixed at one end and bent in their plane until they yield."""
   ops.wipe()
   ops.model('basic', '-ndm', 3, '-ndf', 6)
   for i in range(3):
      for j in range(2):
         node = 2*i + j + 1
         ops.node(node, float(i), float(j), 0.0)
         ops.fix(node, *([1]*6 if i == 0 else [0, 0, 1, 1, 1, 0]))
         ops.mass(node, 0.002, 0.002, 0.0, 0.0, 0.0, 1.0e-7)
   if section == 'PlateFiber':
      ops.nDMaterial('J2Plasticity', 1, 166667.0, 76923.0, 40.0, 40.0, 0.0, hardening)
      ops.nDMaterial('PlateFiber', 2, 1)
      ops.section('PlateFiber', 1, 2, 0.1)
   else:
      # One spring for each of n11, n22 and n12, and elastic springs for bending and shear
      ops.uniaxialMaterial('Steel01', 1, 4.0, hardening, 0.1)
      ops.uniaxialMaterial('Steel01', 2, 2.3, 0.4*hardening, 0.1)
      ops.uniaxialMaterial('Elastic', 3, hardening)
      springs = [1, 1, 2, 3, 3, 3, 3, 3]
      ops.section('Aggregator', 1, *[value for spring in springs for value in (spring, 'P')])
   options = ['-local', *SECTIONS[section], 0.0, *options]
   ops.element('ASDShellQ4', 1, 1, 3, 4, 2, 1, *options)
   ops.element('ASDShellQ4', 2, 3, 5, 6, 4, 1, *options)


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


def strains():
   return [strain for point in section_response('deformation') for strain in point]


def internal_forces(section):
   """Forces on the internal DOFs of both shells, divided by the largest membrane force."""
   cos, sin = SECTIONS[section]
   # Membrane forces along the sides of the shells
   forces = [(cos*cos*n1 + sin*sin*n2 - 2.0*cos*sin*n12,
              sin*sin*n1 + cos*cos*n2 + 2.0*cos*sin*n12,
              cos*sin*(n1 - n2) + (cos*cos - sin*sin)*n12)
             for n1, n2, n12 in (point[:3] for point in section_response('force'))]
   largest = max(abs(n) for point in forces for n in point)
   return [sum(c*point[k] for c, point in zip(coordinate, shell))/largest
           for shell in (forces[:4], forces[4:])
           for coordinate, k in ((XI, 0), (XI, 2), (ETA, 1), (ETA, 2))]


def vibrate(algorithm, damping, *options, section='PlateFiber'):
   """Displacements and largest force on an internal DOF under a harmonic load."""
   define_model(20000.0, *options, section=section)
   ops.rayleigh(*DAMPING[damping])
   define_load(1.2, 'Trig', 1, 0.0, 100.0, 0.4)
   define_analysis('Transient', algorithm, 'Newmark', 0.5, 0.25)
   displacements = []
   largest = 0.0
   for _ in range(100):
      assert ops.analyze(1, 0.005) == 0
      displacements.append(ops.nodeDisp(5, 2))
      largest = max(largest, *map(abs, internal_forces(section)))
   return displacements, largest


@pytest.mark.parametrize('damping', DAMPING)
@pytest.mark.parametrize('algorithm', ['Newton', 'NewtonLineSearch', 'KrylovNewton'])
def test_equilibrium_of_internal_dofs(algorithm, damping):
   assert vibrate(algorithm, damping)[1] == pytest.approx(0.0, abs=1.0e-6)


@pytest.mark.parametrize('options', [[], ['-corotational']], ids=['default', 'corotational'])
@pytest.mark.parametrize('algorithm', ['Newton', 'NewtonLineSearch', 'KrylovNewton'])
def test_equilibrium_with_different_initial_stiffness(algorithm, options):
   largest = vibrate(algorithm, 'betaKinit', *options, section='Aggregator')[1]
   assert largest == pytest.approx(0.0, abs=1.0e-6)


def test_same_displacements_with_newton():
   expected = vibrate('KrylovNewton', 'no damping')[0]
   assert vibrate('Newton', 'no damping')[0] == pytest.approx(expected, rel=1.0e-7, abs=1.0e-9)


def push(options, failed_step):
   """Loads for given displacements, with or without a failed step before."""
   define_model(2000.0, *options)
   define_load(1.0, 'Linear', 1)
   define_analysis('Static', 'KrylovNewton', 'LoadControl', 0.1)
   assert ops.analyze(4) == 0
   if failed_step:
      expected = strains()
      load, iterations = failed_step
      ops.integrator('LoadControl', load)
      ops.test('NormDispIncr', 1.0e-10, iterations)
      assert ops.analyze(1) != 0
      assert strains() == pytest.approx(expected, rel=1.0e-12, abs=1.0e-15)
   define_analysis('Static', 'KrylovNewton', 'DisplacementControl', 5, 2, 2.0e-4)
   loads = []
   for _ in range(10):
      assert ops.analyze(1) == 0
      loads.append(ops.getLoadFactor(1))
   return loads


@pytest.mark.parametrize('failed_step', FAILED_STEPS)
@pytest.mark.parametrize('options', [[], ['-corotational']], ids=['default', 'corotational'])
def test_failed_step(options, failed_step):
   assert push(options, FAILED_STEPS[failed_step]) == pytest.approx(push(options, None), rel=1.0e-7)


def test_reset():
   define_model(20000.0)
   define_load(0.1, 'Linear', 1)
   define_analysis('Static', 'Newton', 'LoadControl', 1.0)
   runs = []
   for _ in range(2):
      runs.append([])
      for _ in range(15):
         assert ops.analyze(1) == 0
         runs[-1].append(ops.nodeDisp(5, 2))
      ops.reset()
      assert all(strain == 0.0 for strain in strains())
   assert runs[1] == pytest.approx(runs[0], rel=1.0e-12)
