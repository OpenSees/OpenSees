try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Ground motion load -M R a of beam-column elements that have a mass.
#
# The same cantilever is computed twice under a ground motion in every direction:
# with the mass in the elements, and with the same mass at the nodes. These elements
# have a lumped mass, so the two models are equal. Every step must give the same
# displacements at the free nodes and the same reactions at the support.
#
# The cantilever is inclined and the ground also rotates. So the two ends of an
# element have different ground accelerations in every direction, and the test fails
# if an element uses the acceleration of the wrong node.

ELEMENTS_2D = ['forceBeamColumn', 'forceBeamColumnCBDI', 'forceBeamColumnCSBDI',
               'forceBeamColumnThermal', 'elasticForceBeamColumn', 'mixedBeamColumn']
ELEMENTS_3D = ELEMENTS_2D + ['mixedBeamColumnAsym']
CASES = [(name, 2) for name in ELEMENTS_2D] + [(name, 3) for name in ELEMENTS_3D]

# Amplitudes of the translations, then of the rotations
GROUND_ACCELERATIONS = {2: [2.0, -3.0, 0.5],
                        3: [2.0, -3.0, 4.0, 0.4, -0.2, 0.5]}
MASS_PER_LENGTH = 0.8
ELEMENT_LENGTH = 1.5
NUM_NODES = 3
NUM_STEPS = 50


@pytest.fixture(autouse=True)
def clean_model():
   ops.wipe()
   yield
   ops.wipe()


def define_section(name, ndm):
   if name == 'forceBeamColumnThermal':
      ops.uniaxialMaterial('ElasticThermal', 1, 1000.0, 1.0e-5)
      ops.section('FiberThermal', 1, *(['-GJ', 600.0] if ndm == 3 else []))
      ops.patch('rect', 1, 2, 2, -0.5, -0.5, 0.5, 0.5)
   elif name == 'mixedBeamColumnAsym':
      ops.uniaxialMaterial('Elastic', 1, 1000.0)
      ops.section('FiberAsym', 1, 0.0, 0.0, '-GJ', 600.0)
      ops.patch('rect', 1, 4, 4, -0.5, -0.5, 0.5, 0.5)
   elif ndm == 2:
      ops.section('Elastic', 1, 1000.0, 1.0, 0.1)
   else:
      ops.section('Elastic', 1, 1000.0, 1.0, 0.1, 0.07, 400.0, 0.15)


def cantilever_response(name, ndm, mass_in_elements):
   ndf = 3 if ndm == 2 else 6
   ops.wipe()
   ops.model('basic', '-ndm', ndm, '-ndf', ndf)
   for tag in range(1, NUM_NODES + 1):
      s = (tag - 1)*ELEMENT_LENGTH
      ops.node(tag, *[0.6*s, 0.8*s, 0.0][:ndm])
   ops.fix(1, *[1]*ndf)

   define_section(name, ndm)
   ops.beamIntegration('Lobatto', 1, 1, 3)
   ops.geomTransf('Linear', 1, *([0.0, 0.0, 1.0] if ndm == 3 else []))
   for tag in range(1, NUM_NODES):
      ops.element(name, tag, tag, tag + 1, 1, 1,
                  *(['-mass', MASS_PER_LENGTH] if mass_in_elements else []))
      if not mass_in_elements:
         half = 0.5*MASS_PER_LENGTH*ELEMENT_LENGTH
         for node in (tag, tag + 1):
            mass = ops.nodeMass(node, 1) + half
            ops.mass(node, *[mass]*ndm, *[0.0]*(ndf - ndm))

   for direction, amplitude in enumerate(GROUND_ACCELERATIONS[ndm], start=1):
      ops.timeSeries('Trig', direction, 0.0, 10.0, 0.25, '-factor', amplitude)
      ops.pattern('UniformExcitation', direction, direction, '-accel', direction)

   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1.0e-12, 20)
   ops.algorithm('Newton')
   ops.integrator('Newmark', 0.5, 0.25)
   ops.analysis('Transient')

   displacements, reactions = [], []
   for _ in range(NUM_STEPS):
      assert ops.analyze(1, 0.01) == 0
      ops.reactions('-dynamic')
      for direction in range(1, ndm + 1):
         displacements += [ops.nodeDisp(node, direction) for node in (2, 3)]
         reactions.append(ops.nodeReaction(1, direction))
   return displacements, reactions


@pytest.mark.parametrize('name,ndm', CASES)
def test_element_mass_equals_nodal_mass(name, ndm):
   element_mass = cantilever_response(name, ndm, True)
   nodal_mass = cantilever_response(name, ndm, False)

   for values, expected in zip(element_mass, nodal_mass):
      largest = max(abs(value) for value in expected)
      assert largest > 1.0e-3
      assert values == pytest.approx(expected, rel=0.0, abs=1.0e-9*largest)
