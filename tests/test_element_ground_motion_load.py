try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Ground motion load -M R a of plane and shell elements that have a mass.
#
# The ground moves under one element that can move freely in every direction (only
# the rotations of the shells are fixed). No force acts on this element, so it stays
# at rest. A UniformExcitation gives accelerations relative to the ground, so every
# node must have the acceleration -a in every direction, at every step. The ground
# accelerations are different in each direction, so that a value taken from another
# direction is seen. Several steps are needed, because the relative accelerations
# are still zero when the first load is formed.
#
# The nonlinear shells form the mass with the displacements of the last commit. If
# the load of the ground motion is formed with older ones, the response depends on
# whether the forces of the element are read between the steps.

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
   'ShellNLDKGQ': 4,
   'ShellNLDKGQThermal': 4,
   'ShellNLDKGT': 3,
   'ShellNLDKGTThermal': 3,
}
# acceleration of node 2 after the last step, if only this node can move, and only in
# direction 1: from a separate Newmark calculation of this one degree of freedom
NONLINEAR_SHELLS = {
   'ShellNLDKGQ': -1.479439253572,
   'ShellNLDKGQThermal': -1.479439253572,
   'ShellNLDKGT': 0.484101813064,
   'ShellNLDKGTThermal': 0.484101813064,
}


@pytest.fixture(autouse=True)
def clean_model():
   ops.wipe()
   yield
   ops.wipe()


def set_up_analysis(accelerations):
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


def check_free_element(num_nodes, num_directions):
   accelerations = GROUND_ACCELERATIONS[:num_directions]
   set_up_analysis(accelerations)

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


@pytest.mark.parametrize('element', NONLINEAR_SHELLS)
def test_reading_forces_does_not_change_response(element):
   def last_acceleration(read_forces):
      # node 2 can move in direction 1, so the area of the element changes
      num_nodes = SHELL_ELEMENTS[element]
      ops.wipe()
      ops.model('basic', '-ndm', 3, '-ndf', 6)
      for tag, (x, y) in enumerate(POINTS[:num_nodes], start=1):
         ops.node(tag, x, y, 0.0)
         ops.fix(tag, int(tag != 2), 1, 1, 1, 1, 1)
      ops.section('ElasticMembranePlateSection', 1, 1000.0, 0.25, 0.1, 0.8)
      ops.element(element, 1, *range(1, num_nodes + 1), 1)

      set_up_analysis(GROUND_ACCELERATIONS[:1])
      for _ in range(NUM_STEPS):
         assert ops.analyze(1, 0.01) == 0
         if read_forces:
            ops.eleForce(1)
      return ops.nodeAccel(2, 1)

   expected = pytest.approx(NONLINEAR_SHELLS[element], rel=1.0e-9)
   assert last_acceleration(False) == expected
   assert last_acceleration(True) == expected
