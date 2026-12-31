try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# One MVLEM wall, 1.0 high and 2.0 wide, with nonlinear materials and fixed at the bottom.
#
# Period: a small gravity load hardly changes the stiffness. So the first eigenvalue must
# stay the same, no matter how often the stiffness was assembled before.
#
# Damping matrix: if the only damping is 1.0 times the current stiffness or 1.0 times the
# stiffness of the last committed step, then the damping matrix must be the stiffness
# matrix, also after the stiffness has changed. After reset(), the damping must be the same
# as at the start, so that a second run is equal to the first one. This is also checked with
# a material that starts beyond yield, and with one that restores its tangent only in the
# next update.
#
# Spring: a wall whose top can only move horizontally is a spring with the material of its
# shear spring. So a yielding wall must move like a zeroLength element with this material.

WALLS_3D = ['MVLEM_3D', 'SFI_MVLEM_3D', 'E_SFI_MVLEM_3D']
WALLS = ['MVLEM', 'SFI_MVLEM', 'E_SFI'] + WALLS_3D
RAYLEIGH = {'current stiffness': [0.0, 1.0, 0.0, 0.0],
            'committed stiffness': [0.0, 0.0, 0.0, 1.0]}
MASS = 0.16


@pytest.fixture(autouse=True)
def clean_model():
   ops.wipe()
   yield
   ops.wipe()


def define_materials():
   ops.uniaxialMaterial('Steel01', 1, 0.1, 200.0, 0.05)
   ops.uniaxialMaterial('SteelMPF', 2, 60.0, 60.0, 29000.0, 0.02, 0.02, 20.0, 0.925, 0.15)
   ops.uniaxialMaterial('ConcreteCM', 3, -6.2, -0.0021, 4500.0, 7.0, 1.035,
                        0.3, 0.00008, 1.2, 10000.0)
   ops.nDMaterial('FSAM', 4, 0.0, 2, 2, 3, 0.0073, 0.0606, 0.1, 0.01)
   ops.uniaxialMaterial('InitStrainMaterial', 5, 1, 0.001)
   ops.uniaxialMaterial('Steel4', 6, 0.1, 200.0, '-kin', 0.05, 20.0, 0.9, 0.15)


def define_wall(name, free_direction=None, material=1):
   """Returns the number of dimensions and the nodes at the top."""
   ops.wipe()
   if name in WALLS_3D:
      ndm, bottom, top = 3, [1, 2], [3, 4]
      points = [(0.0, 0.0, 0.0), (2.0, 0.0, 0.0), (2.0, 0.0, 1.0), (0.0, 0.0, 1.0)]
   else:
      ndm, bottom, top = 2, [1], [2]
      points = [(0.0, 0.0), (0.0, 1.0)]
   ndf = 3*(ndm - 1)
   ops.model('basic', '-ndm', ndm, '-ndf', ndf)
   for node, point in enumerate(points, start=1):
      ops.node(node, *point)
   for node in bottom:
      ops.fix(node, *[1]*ndf)
   for node in top:
      ops.mass(node, *[MASS/len(top)]*ndm, *[0.0]*(ndf - ndm))

   # The whole top moves in this direction only: 1 horizontally, ndm vertically
   if free_direction is not None:
      for node in top:
         ops.fix(node, *[int(dof != free_direction) for dof in range(1, ndf + 1)])
      if ndm == 3:
         ops.equalDOF(*top, free_direction)

   define_materials()
   options = ['-thick', 0.2, 0.2, '-width', 1.0, 1.0]
   if 'SFI' in name:
      options += ['-mat', 4, 4]
   else:
      options += ['-rho', 0.01, 0.01, '-matConcrete', material, material,
                  '-matSteel', material, material, '-matShear', material]
   if ndm == 3:
      ops.element(name, 1, *bottom, *top, 2, *options)
   elif name == 'MVLEM':
      ops.element(name, 1, 0.0, *bottom, *top, 2, 0.4, *options)
   else:
      ops.element(name, 1, *bottom, *top, 2, 0.4, *options)
   return ndm, top


def define_analysis(name, *integrator, algorithm='Newton'):
   ops.wipeAnalysis()
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1.0e-12, 50)
   ops.algorithm(algorithm)
   ops.integrator(*integrator)
   ops.analysis(name)


def define_load(ndm, top, direction, force):
   ops.pattern('Plain', 1, 1)
   for node in top:
      load = [0.0]*(3*(ndm - 1))
      load[direction - 1] = force/len(top)
      ops.load(node, *load)


@pytest.mark.parametrize('name', WALLS)
def test_period_after_gravity_analysis(name):
   ndm, top = define_wall(name)
   ops.timeSeries('Linear', 1)
   define_load(ndm, top, ndm, -0.01)
   define_analysis('Static', 'LoadControl', 0.1)
   before = ops.eigen('-fullGenLapack', 1)[0]
   assert ops.analyze(10) == 0
   after = [ops.eigen('-fullGenLapack', 1)[0] for _ in range(4)]
   assert after[0] == pytest.approx(before, rel=0.01)
   assert after[1:] == pytest.approx([after[0]]*3, rel=1.0e-9)


def assembled_matrix(mass, damping, stiffness):
   define_analysis('Transient', 'GimmeMCK', mass, damping, stiffness, algorithm='Linear')
   assert ops.analyze(1, 0.0) == 0
   return ops.printA('-ret')


def shorten_wall(ndm, top):
   """By 0.001, which changes the stiffness."""
   ops.timeSeries('Linear', 1)
   define_load(ndm, top, ndm, -1.0)
   define_analysis('Static', 'DisplacementControl', top[0], ndm, -0.00025)
   assert ops.analyze(4) == 0


@pytest.mark.parametrize('damping', RAYLEIGH)
@pytest.mark.parametrize('name', WALLS)
def test_damping_matrix(name, damping):
   ndm, top = define_wall(name, free_direction=3 if name in WALLS_3D else 2)
   ops.rayleigh(*RAYLEIGH[damping])
   initial = assembled_matrix(0.0, 0.0, 1.0)
   shorten_wall(ndm, top)
   stiffness = assembled_matrix(0.0, 0.0, 1.0)
   assert max(abs(k - k0) for k, k0 in zip(stiffness, initial)) > 0.1*max(map(abs, initial))
   assert assembled_matrix(0.0, 1.0, 0.0) == pytest.approx(stiffness, rel=1.0e-9, abs=1.0e-9)


def damping_force(ndm, top):
   """If the top has the vertical velocity 1.0."""
   for node in top:
      ops.setNodeVel(node, ndm, 1.0)
   force = [f - f_static for f, f_static in zip(ops.eleDynamicalForce(1), ops.eleForce(1))]
   for node in top:
      ops.setNodeVel(node, ndm, 0.0)
   return force


@pytest.mark.parametrize('name, material', [(name, 1) for name in WALLS] + [
   ('MVLEM', 5), ('MVLEM', 6), ('MVLEM_3D', 5), ('MVLEM_3D', 6)])
def test_damping_force_after_reset(name, material):
   ndm, top = define_wall(name, 3 if name in WALLS_3D else 2, material)
   ops.rayleigh(*RAYLEIGH['committed stiffness'])
   initial = damping_force(ndm, top)
   shorten_wall(ndm, top)
   changed = damping_force(ndm, top)
   assert max(abs(f - f0) for f, f0 in zip(changed, initial)) > 0.1*max(map(abs, initial))
   ops.reset()
   assert damping_force(ndm, top) == pytest.approx(initial, rel=1.0e-9, abs=1.0e-9)


def run(node, steps):
   """Returns the horizontal displacements of a node."""
   history = []
   for _ in range(steps):
      assert ops.analyze(1, 0.005) == 0
      history.append(ops.nodeDisp(node, 1))
   return history


@pytest.mark.parametrize('name', ['MVLEM', 'MVLEM_3D'])
def test_second_run_after_reset(name):
   ndm, top = define_wall(name, free_direction=1)
   ops.rayleigh(0.0, 0.0, 0.0, 0.01)
   ops.timeSeries('Constant', 1)
   define_load(ndm, top, 1, 0.3)
   define_analysis('Transient', 'Newmark', 0.5, 0.25)
   first = run(top[0], 10)
   assert first[-1] > 0.1/200.0  # the wall yields
   ops.reset()
   assert run(top[0], 10) == pytest.approx(first, rel=1.0e-9, abs=1.0e-12)


def displacements(name, ops_rayleigh):
   """Of the top under a horizontal force that makes the wall yield."""
   if name == 'zeroLength':
      ndm, top = 2, [2]
      ops.wipe()
      ops.model('basic', '-ndm', 2, '-ndf', 3)
      define_materials()
      ops.node(1, 0.0, 0.0)
      ops.node(2, 0.0, 0.0)
      ops.fix(1, 1, 1, 1)
      ops.fix(2, 0, 1, 1)
      ops.mass(2, MASS, MASS, 0.0)
      ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1, '-doRayleigh', 1)
   else:
      ndm, top = define_wall(name, free_direction=1)
   ops.rayleigh(*ops_rayleigh)
   ops.timeSeries('Trig', 1, 0.0, 10.0, 0.5)
   define_load(ndm, top, 1, 0.3)
   define_analysis('Transient', 'Newmark', 0.5, 0.25)
   return run(top[0], 200)


@pytest.mark.parametrize('name', ['MVLEM', 'MVLEM_3D'])
def test_damping_of_yielding_wall(name):
   rayleigh = [0.0, 0.0, 0.0, 0.01]
   expected = displacements('zeroLength', rayleigh)
   assert max(map(abs, expected)) > 10*0.1/200.0
   assert displacements(name, rayleigh) == pytest.approx(expected, rel=1.0e-9, abs=1.0e-12)
