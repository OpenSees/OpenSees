try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Temperature load of the thermal shell elements (eleLoad -shellThermal).
#
# A plate that can expand freely has no stress. A uniform temperature T moves every
# node by alpha*T times its distance from the fixed corner. A temperature that is
# linear over the thickness bends the plate to the curvature alpha*(T2 - T1)/h in
# both directions. An element shows this only if the temperature reaches all of its
# integration points. The temperatures are small, because these elements follow the
# change of the geometry.

E, NU, ALPHA = 2.0e11, 0.3, 1.0e-5
THICKNESS = 0.1
POINTS = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0)]

# number of nodes
ELEMENTS = {'ShellMITC4Thermal': 4, 'ShellNLDKGQThermal': 4, 'ShellNLDKGTThermal': 3}


@pytest.fixture(autouse=True)
def clean_model():
   ops.wipe()
   yield
   ops.wipe()


@pytest.mark.parametrize('bottom, top', [(1.0, 1.0), (-1.0, 1.0)], ids=['uniform', 'linear'])
@pytest.mark.parametrize('element', ELEMENTS)
def test_free_plate_expands_and_bends(element, bottom, top):
   num_nodes = ELEMENTS[element]
   ops.model('basic', '-ndm', 3, '-ndf', 6)
   for tag, (x, y) in enumerate(POINTS[:num_nodes], start=1):
      ops.node(tag, x, y, 0.0)

   # no rigid body motion, and no rotation about the normal, for which one
   # element alone has no stiffness
   ops.fix(1, 1, 1, 1, 1, 1, 1)
   ops.fix(2, 0, 1, 0, 0, 0, 1)
   for tag in range(3, num_nodes + 1):
      ops.fix(tag, 0, 0, 0, 0, 0, 1)

   ops.nDMaterial('ElasticIsotropic3DThermal', 1, E, NU, 0.0, ALPHA)
   ops.nDMaterial('PlateFiberThermal', 2, 1)
   ops.section('LayeredShellThermal', 1, 4, *(2, THICKNESS/4)*4)
   ops.element(element, 1, *range(1, num_nodes + 1), 1)

   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.eleLoad('-ele', 1, '-type', '-shellThermal', bottom, -THICKNESS/2, top, THICKNESS/2)

   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1.0e-12, 20)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 1.0)
   ops.analysis('Static')
   assert ops.analyze(1) == 0

   strain = ALPHA*(bottom + top)/2
   curvature = ALPHA*(top - bottom)/THICKNESS
   for tag, (x, y) in enumerate(POINTS[1:num_nodes], start=2):
      expected = [strain*x, strain*y, -curvature*(x*x + y*y)/2]
      tolerance = 1.0e-3*max(map(abs, expected))
      assert ops.nodeDisp(tag)[:3] == pytest.approx(expected, abs=tolerance), f'node {tag}'
