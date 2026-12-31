try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# One FSAM panel of reinforced concrete, 1.0 wide and 1.0 high, with given strains.
#
# Reset: after reset(), the panel must not have any cracks. So a second run must give the same
# results as the first one.
#
# Stiffness: forming the initial stiffness must not change the current stiffness. The current
# stiffness must agree with the change of the forces.
#
# Wall: near zero displacement, the horizontal and the vertical strain can both be zero while
# the shear strain is not. Then the stiffness must still be the one of the start.

# Number of cracks and strains (horizontal, vertical, shear) at the end of each part of a run
RUNS = {1: [(0.00005, -0.0005, 0.0), (0.0, 0.0005, 0.0001), (0.0, -0.0005, 0.0002)],
        2: [(0.00005, -0.0005, 0.0), (0.0, 0.0005, 0.0001), (0.0008, 0.0002, -0.0003),
            (0.0, -0.001, 0.0005)]}
STEPS = 8
OUTPUTS = ['panel_strain', 'panel_stress', 'panel_stress_concrete', 'panel_stress_steel',
           'strain_stress_steelX', 'strain_stress_steelY',
           'strain_stress_concrete1', 'strain_stress_concrete2',
           'strain_stress_interlock1', 'strain_stress_interlock2', 'cracking_angles']


@pytest.fixture(autouse=True)
def clean_model():
   ops.wipe()
   yield
   ops.wipe()


def define_material():
   ops.uniaxialMaterial('SteelMPF', 1, 60.0, 60.0, 29000.0, 0.02, 0.02, 20.0, 0.925, 0.15)
   ops.uniaxialMaterial('ConcreteCM', 2, -6.2, -0.0021, 4500.0, 7.0, 1.035,
                        0.3, 0.00008, 1.2, 10000.0)
   ops.nDMaterial('FSAM', 3, 0.0, 1, 1, 2, 0.0073, 0.0606, 0.1, 0.01)


def define_panel(strains):
   ops.wipe()
   ops.model('basic', '-ndm', 2, '-ndf', 2)
   for node, point in enumerate([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)], start=1):
      ops.node(node, *point)
   ops.fix(1, 1, 1)
   ops.fix(2, 0, 1)
   define_material()
   ops.element('quad', 1, 1, 2, 3, 4, 1.0, 'PlaneStress', 3)

   # Displacements of the nodes for these strains
   x, y, shear = zip((0.0, 0.0, 0.0), *strains)
   displacements = {(2, 1): x, (3, 1): [a + b for a, b in zip(x, shear)], (4, 1): shear,
                    (3, 2): y, (4, 2): y}
   for tag, ((node, dof), values) in enumerate(displacements.items(), start=1):
      ops.timeSeries('Path', tag, '-dt', 1.0, '-values', *values, '-useLast')
      ops.pattern('Plain', tag, tag)
      ops.sp(node, dof, 1.0)

   # A free spring, because the analysis needs at least one unknown displacement
   ops.node(5, 0.0, 0.0)
   ops.fix(5, 0, 1)
   ops.uniaxialMaterial('Elastic', 4, 1.0)
   ops.element('zeroLength', 2, 1, 5, '-mat', 4, '-dir', 1)

   ops.constraints('Transformation')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.algorithm('Linear')
   ops.integrator('LoadControl', 1.0/STEPS)
   ops.analysis('Static')


def outputs():
   return [value for name in OUTPUTS for value in ops.eleResponse(1, 'material', '1', name)]


def run(strains):
   """Returns all outputs of the material at the start and after every step."""
   history = outputs()
   for _ in range(STEPS*len(strains)):
      assert ops.analyze(1) == 0
      history += outputs()
   return history


@pytest.mark.parametrize('cracks', RUNS)
def test_second_run_after_reset(cracks):
   define_panel(RUNS[cracks])
   first = run(RUNS[cracks])
   assert sum(angle < 10.0 for angle in outputs()[-2:]) == cracks  # 10.0 means no crack
   ops.reset()
   assert run(RUNS[cracks]) == pytest.approx(first, rel=1.0e-9, abs=1.0e-9)


def damping_force(betaK, betaKinit):
   """With this part of the current and of the initial stiffness."""
   ops.rayleigh(0.0, betaK, betaKinit, 0.0)
   return [f - f_static for f, f_static in zip(ops.eleDynamicalForce(1), ops.eleForce(1))]


@pytest.mark.parametrize('cracks', RUNS)
def test_current_stiffness_after_initial_stiffness(cracks):
   define_panel(RUNS[cracks])
   run(RUNS[cracks])
   ops.setNodeVel(3, 1, 1.0)
   ops.setNodeVel(3, 2, 1.0)
   current = damping_force(1.0, 0.0)
   initial = damping_force(0.0, 1.0)
   assert max(abs(f - f0) for f, f0 in zip(current, initial)) > 0.1*max(map(abs, initial))
   assert damping_force(1.0, 0.0) == pytest.approx(current, rel=1.0e-9, abs=1.0e-9)


# The last two cases have equal horizontal and vertical strains. They are powers of 2 to avoid
# rounding, so that both strains are exactly equal in several points of the panel.
@pytest.mark.parametrize('strains', [(0.00001, -0.00002, 0.00003), (-0.00002, 0.00001, -0.00003),
                                     (-2.0**-16, -2.0**-16, 0.0),
                                     (-2.0**-16, -2.0**-16, 2.0**-15)])
def test_stiffness_of_uncracked_panel(strains):
   change = 1.0e-9
   # Displacements of the nodes for a horizontal, a vertical and a shear strain of 1.0
   for i, displacements in enumerate([[(2, 1), (3, 1)], [(3, 2), (4, 2)], [(3, 1), (4, 1)]]):
      forces = []
      for sign in [1.0, -1.0, 0.0]:
         changed = [strain + sign*change*(i == j) for j, strain in enumerate(strains)]
         define_panel([changed])
         run([changed])
         forces.append(ops.eleForce(1))
      expected = [(f1 - f2)/(2.0*change) for f1, f2 in zip(*forces[:2])]
      for node, dof in displacements:
         ops.setNodeVel(node, dof, 1.0)
      assert damping_force(1.0, 0.0) == pytest.approx(expected, rel=0.0, abs=0.01*4500.0)


def test_stiffness_of_wall_near_zero_displacement():
   ops.model('basic', '-ndm', 2, '-ndf', 3)
   ops.node(1, 0.0, 0.0)
   ops.node(2, 0.0, 1.0)
   ops.fix(1, 1, 1, 1)
   ops.fix(2, 0, 1, 1)
   define_material()
   ops.element('E_SFI', 1, 1, 2, 1, 0.4, '-thick', 0.2, '-width', 1.0, '-mat', 3)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(2, 1.0, 0.0, 0.0)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.algorithm('Linear')
   ops.integrator('DisplacementControl', 2, 1, 1.0e-20)
   ops.analysis('Static')
   assert ops.analyze(1) == 0
   assert ops.eleResponse(1, 'RCPanel', '1', 'panel_strain')[:2] == [0.0, 0.0]
   for dof in [1, 2, 3]:
      ops.setNodeVel(2, dof, 1.0)
   assert damping_force(1.0, 0.0) == pytest.approx(damping_force(0.0, 1.0), rel=1.0e-9)
