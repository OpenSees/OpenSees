try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Ground motion load -M R a of plane and shell elements that have a mass.
#
# The ground moves under one element that has no supports. No force acts on this
# element, so it stays at rest. A UniformExcitation gives accelerations relative
# to the ground, so every node must have the acceleration -a in every direction,
# at every step. The ground accelerations are different in each direction, so that
# a value taken from another direction is seen. Several steps are needed, because
# the relative accelerations are still zero when the first load is formed.

GROUND_ACCELERATIONS = [2.0, -3.0, 4.0]
NUM_STEPS = 3

# corners, middle of the sides and center of a rectangle
POINTS = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0),
          (1.0, 0.0), (2.0, 0.5), (1.0, 1.0), (0.0, 0.5), (1.0, 0.5)]

# number of nodes, and the arguments after the node tags
PLANE_ELEMENTS = {
   'quad': (4, (1.0, 'PlaneStrain', 1)),
   'tri31': (3, (1.0, 'PlaneStrain', 1)),
   'bbarQuad': (4, (1.0, 1)),
   'enhancedQuad': (4, (1.0, 'PlaneStrain', 1)),
   'nineNodeMixedQuad': (9, (1,)),
}
SHELL_ELEMENTS = {
   'ShellMITC4': 4,
   'ShellDKGQ': 4,
   'ShellDKGT': 3,
   'ShellNLDKGT': 3,
   'ShellNLDKGTThermal': 3,
}


@pytest.fixture(autouse=True)
def clean_model():
   ops.wipe()
   yield
   ops.wipe()


def check_free_element(num_nodes, num_directions):
   accelerations = GROUND_ACCELERATIONS[:num_directions]
   for direction, acceleration in enumerate(accelerations, start=1):
      ops.timeSeries('Constant', direction, '-factor', acceleration)
      ops.pattern('UniformExcitation', direction, direction, '-accel', direction)

   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1.0e-12, 20)
   ops.algorithm('Newton')
   ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis('Transient')

   expected = [-acceleration for acceleration in accelerations]
   for step in range(1, NUM_STEPS + 1):
      assert ops.analyze(1, 0.01) == 0
      for node in range(1, num_nodes + 1):
         computed = ops.nodeAccel(node)[:num_directions]
         assert computed == pytest.approx(expected, rel=1.0e-8), \
            f'step {step}, node {node}'


@pytest.mark.parametrize('element', PLANE_ELEMENTS)
def test_free_plane_element_stays_at_rest(element):
   num_nodes, arguments = PLANE_ELEMENTS[element]
   ops.model('basic', '-ndm', 2, '-ndf', 2)
   for tag, (x, y) in enumerate(POINTS[:num_nodes], start=1):
      ops.node(tag, x, y)
   ops.nDMaterial('ElasticIsotropic', 1, 1000.0, 0.25, 0.8)
   ops.element(element, 1, *range(1, num_nodes + 1), *arguments)

   check_free_element(num_nodes, 2)


@pytest.mark.parametrize('element', SHELL_ELEMENTS)
def test_free_shell_element_stays_at_rest(element):
   num_nodes = SHELL_ELEMENTS[element]
   ops.model('basic', '-ndm', 3, '-ndf', 6)
   for tag, (x, y) in enumerate(POINTS[:num_nodes], start=1):
      ops.node(tag, x, y, 0.0)
      ops.fix(tag, 0, 0, 0, 1, 1, 1)   # these elements have no rotational mass
   ops.section('ElasticMembranePlateSection', 1, 1000.0, 0.25, 0.1, 0.8)
   ops.element(element, 1, *range(1, num_nodes + 1), 1)

   check_free_element(num_nodes, 3)
