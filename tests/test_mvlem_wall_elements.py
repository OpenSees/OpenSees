try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Two MVLEM walls on top of each other.
#
# Mass: the walls are computed twice, with the mass in the elements and with the same
# mass at the nodes. These elements have a lumped mass, so the two models are equal.
# Every step must give the same displacements and the same reactions, for a force at the
# top and for a ground motion. The ground also rotates, and the 3D walls are not parallel
# to a global axis. So the nodes of an element have different ground accelerations, and
# the test fails if an element uses the acceleration of the wrong node.
#
# Local forces: the forces at the bottom of each wall must balance the loads above it.
#
# The loads are small. Under larger loads, rounding errors can change the response of the
# concrete in the SFI walls.

WALLS_3D = ['MVLEM_3D', 'SFI_MVLEM_3D', 'E_SFI_MVLEM_3D']
WALLS = ['MVLEM', 'SFI_MVLEM', 'E_SFI'] + WALLS_3D

# Amplitudes of the translations, then of the rotations
GROUND_ACCELERATIONS = {2: [0.010, -0.015, 0.006],
                        3: [0.010, -0.015, 0.020, 0.006, -0.004, 0.005]}
FORCE = [0.005, 0.003, 0.002]
DENSITY = 0.8
HEIGHT = 1.0
WIDTHS = [1.0, 1.0]
THICKNESSES = [0.2, 0.2]
NUM_STEPS = 60


@pytest.fixture(autouse=True)
def clean_model():
   ops.wipe()
   yield
   ops.wipe()


def define_walls(name, walls, density):
   options = ['-thick', *THICKNESSES, '-width', *WIDTHS]
   if 'SFI' in name:
      # The 2D elements take the density from the material
      ops.uniaxialMaterial('SteelMPF', 1, 60.0, 60.0, 29000.0, 0.02, 0.02, 20.0, 0.925, 0.15)
      ops.uniaxialMaterial('ConcreteCM', 2, -6.2, -0.0021, 4500.0, 7.0, 1.035,
                           0.3, 0.00008, 1.2, 10000.0)
      ops.nDMaterial('FSAM', 3, 0.0 if name in WALLS_3D else density,
                     1, 1, 2, 0.0073, 0.0606, 0.1, 0.01)
      options += ['-mat', 3, 3]
   else:
      ops.uniaxialMaterial('Elastic', 1, 200.0)
      options += ['-rho', 0.01, 0.01, '-matConcrete', 1, 1, '-matSteel', 1, 1, '-matShear', 1]

   for tag, nodes in enumerate(walls, start=1):
      if name in WALLS_3D:
         ops.element(name, tag, *nodes, 2, *options, '-Density', density)
      elif name == 'MVLEM':
         ops.element(name, tag, density, *nodes, 2, 0.4, *options)
      else:
         ops.element(name, tag, *nodes, 2, 0.4, *options)


def define_model(name, mass_in_elements):
   ops.wipe()
   ndm, points = (3, [(0.0, 0.0), (1.6, 1.2)]) if name in WALLS_3D else (2, [(0.0,)])
   ndf = 3*(ndm - 1)
   ops.model('basic', '-ndm', ndm, '-ndf', ndf)

   # Nodes at the bottom, between the walls, and at the top
   levels = [[len(points)*level + i for i in range(1, len(points) + 1)] for level in range(3)]
   for level, nodes in enumerate(levels):
      for node, point in zip(nodes, points):
         ops.node(node, *point, level*HEIGHT)
   for node in levels[0]:
      ops.fix(node, *[1]*ndf)

   walls = [[*below, *reversed(above)] for below, above in zip(levels, levels[1:])]
   define_walls(name, walls, DENSITY if mass_in_elements else 0.0)
   if not mass_in_elements:
      area = sum(width*thickness for width, thickness in zip(WIDTHS, THICKNESSES))
      for nodes in walls:
         for node in nodes:
            mass = ops.nodeMass(node, 1) + DENSITY*area*HEIGHT/len(nodes)
            ops.mass(node, *[mass]*ndm, *[0.0]*(ndf - ndm))
   return ndm, levels


def define_analysis(name, *integrator):
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1.0e-13, 50)
   ops.algorithm('ModifiedNewton', '-initial')
   ops.integrator(*integrator)
   ops.analysis(name)


def dynamic_response(name, load, mass_in_elements):
   ndm, levels = define_model(name, mass_in_elements)
   if load == 'ground motion':
      for direction, amplitude in enumerate(GROUND_ACCELERATIONS[ndm], start=1):
         ops.timeSeries('Trig', direction, 0.0, 10.0, 0.25, '-factor', amplitude)
         ops.pattern('UniformExcitation', direction, direction, '-accel', direction)
   else:
      ops.timeSeries('Trig', 1, 0.0, 10.0, 0.25)
      ops.pattern('Plain', 1, 1)
      ops.load(levels[2][0], *FORCE[:ndm], *[0.0]*(2*ndm - 3))

   define_analysis('Transient', 'Newmark', 0.5, 0.25)
   displacements, reactions = [], []
   for _ in range(NUM_STEPS):
      assert ops.analyze(1, 0.01) == 0
      ops.reactions('-dynamic')
      for direction in range(1, ndm + 1):
         displacements += [ops.nodeDisp(node, direction) for node in levels[1] + levels[2]]
         reactions += [ops.nodeReaction(node, direction) for node in levels[0]]
   return displacements, reactions


@pytest.mark.parametrize('load', ['force', 'ground motion'])
@pytest.mark.parametrize('name', WALLS)
def test_element_mass_equals_nodal_mass(name, load):
   element_mass = dynamic_response(name, load, True)
   nodal_mass = dynamic_response(name, load, False)

   for values, expected in zip(element_mass, nodal_mass):
      largest = max(abs(value) for value in expected)
      assert largest > 1.0e-6
      assert values == pytest.approx(expected, rel=0.0, abs=1.0e-8*largest)


@pytest.mark.parametrize('name', WALLS_3D)
def test_local_forces_balance_the_loads(name):
   _, levels = define_model(name, False)
   ops.timeSeries('Constant', 1)
   ops.pattern('Plain', 1, 1)
   for nodes in levels[1:]:
      ops.load(nodes[0], *FORCE, 0.0, 0.0, 0.0)
   define_analysis('Static', 'LoadControl', 1.0)
   assert ops.analyze(1) == 0

   # Loads along the wall, upwards, and out of the plane of the wall
   load = [0.8*FORCE[0] + 0.6*FORCE[1], FORCE[2], 0.6*FORCE[0] - 0.8*FORCE[1]]
   for wall, num_loads in ((1, 2), (2, 1)):
      forces = ops.eleResponse(wall, 'localForce')
      bottom = [forces[i] + forces[i + 6] for i in range(3)]
      assert bottom == pytest.approx([-num_loads*value for value in load], abs=1.0e-9)


@pytest.mark.parametrize('name', WALLS)
def test_dynamic_force_recorders(name):
   # With no damping or base motion, resisting force = applied force - mass * acceleration.
   # Query the same state after computing dynamic reactions and after reading eleForce.
   ndm, levels = define_model(name, True)
   node = levels[2][0]
   ops.timeSeries('Trig', 1, 0.0, 10.0, 0.25)
   ops.pattern('Plain', 1, 1)
   ops.load(node, *FORCE[:ndm], *[0.0]*(2*ndm - 3))
   define_analysis('Transient', 'Newmark', 0.5, 0.25)
   assert ops.analyze(4, 0.01) == 0

   area = sum(w*t for w, t in zip(WIDTHS, THICKNESSES))
   mass = DENSITY*area*HEIGHT/(2*len(levels[2]))
   expected = [ops.getLoadFactor(1)*FORCE[i] - mass*ops.nodeAccel(node, i+1)
               for i in range(ndm)]
   # The 3D elements reorder the top two nodes internally.
   start = 3*(ndm - 1)*list(ops.eleNodes(2)).index(node)
   checks = [('globalForce', expected)]
   if ndm == 3:
      x, y, z = expected
      checks.append(('localForce', [0.8*x + 0.6*y, z, 0.6*x - 0.8*y]))

   for channel, target in checks:
      ops.reactions('-dynamic')
      recorded = ops.eleResponse(2, channel)
      ops.eleForce(2)
      refreshed = ops.eleResponse(2, channel)
      assert recorded[start:start+ndm] == pytest.approx(target, rel=0.0, abs=1.0e-9)
      assert recorded == pytest.approx(refreshed, rel=0.0, abs=1.0e-12)


@pytest.mark.parametrize('name', ['SFI_MVLEM', 'E_SFI', 'SFI_MVLEM_3D', 'E_SFI_MVLEM_3D'])
def test_global_force_without_damping_force(name):
   # The mass is at the nodes only. So damping is the only difference between the dynamic
   # force and the resisting force of the wall.
   ndm, levels = define_model(name, False)
   ops.rayleigh(0.0, 0.0, 0.01, 0.0)
   ops.timeSeries('Trig', 1, 0.0, 10.0, 0.25)
   ops.pattern('Plain', 1, 1)
   ops.load(levels[2][0], *FORCE[:ndm], *[0.0]*(2*ndm - 3))
   define_analysis('Transient', 'Newmark', 0.5, 0.25)
   assert ops.analyze(4, 0.01) == 0

   dynamic = ops.eleDynamicalForce(2)
   recorded = ops.eleResponse(2, 'globalForce')
   resisting = ops.eleForce(2)[:len(recorded)]
   assert max(abs(a - b) for a, b in zip(dynamic, resisting)) > 1.0e-4
   assert recorded == pytest.approx(resisting, rel=0.0, abs=1.0e-12)
