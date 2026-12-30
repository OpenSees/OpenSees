try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Local end forces of the 3D force-based beam-columns.
#
# A cantilever of two elements has forces and moments at the tip and a uniform load on
# element 1. Its local axes are the global axes, so equilibrium gives the 12 end forces
# of element 1 in the order N, Vy, Vz, T, My, Mz at each end. The result must not
# depend on the element whose global forces were read before.

ELEMENT_LENGTH = 1.5
TIP_LOAD = [0.7, 0.22, -0.35, 0.05, 0.1, 0.01]
UNIFORM_LOAD = [0.2, -0.4, 0.1]   # wy, wz, wx
END_FORCES = [-0.85, -0.52, 0.95, -0.05, -1.6, -0.895,
              0.7, 0.22, -0.35, 0.05, 0.625, 0.34]


@pytest.fixture(autouse=True)
def clean_model():
   ops.wipe()
   yield
   ops.wipe()


@pytest.mark.parametrize('name', ['forceBeamColumn', 'forceBeamColumnCBDI',
                                  'forceBeamColumnCSBDI'])
def test_local_force(name):
   ops.model('basic', '-ndm', 3, '-ndf', 6)
   for tag in (1, 2, 3):
      ops.node(tag, (tag - 1)*ELEMENT_LENGTH, 0.0, 0.0)
   ops.fix(1, 1, 1, 1, 1, 1, 1)

   ops.section('Elastic', 1, 1000.0, 1.0, 0.1, 0.07, 400.0, 0.15)
   ops.beamIntegration('Lobatto', 1, 1, 3)
   ops.geomTransf('Linear', 1, 0.0, 0.0, 1.0)
   for tag in (1, 2):
      ops.element(name, tag, tag, tag + 1, 1, 1)

   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(3, *TIP_LOAD)
   ops.eleLoad('-ele', 1, '-type', '-beamUniform', *UNIFORM_LOAD)

   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1.0e-12, 20)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0)
   ops.analysis('Static')
   assert ops.analyze(1) == 0

   for tag in (1, 2):
      ops.eleForce(tag)
      forces = ops.eleResponse(1, 'localForce')
      assert forces == pytest.approx(END_FORCES, rel=0.0, abs=1.0e-10)
