try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# DDM response sensitivity with respect to loads and masses, compared with
# central finite differences at every step of the analysis.
#
# The first five tests use masses in a row that are connected by linear springs.
# Each of them covers one term of the sensitivity equation:
#
#  - the factor of the ground motion of a UniformExcitation, -M R da/dh
#  - a nodal mass and a UniformExcitation with -fact, -(dM/dh) R a, where the
#    influence vector R contains the factor
#  - a nodal mass and mass-proportional damping, -(dC/dh) v with C = alphaM M
#  - a nodal load in a static analysis, lambda dP/dh with the load factor lambda
#  - the factor of the time series of that load, P dlambda/dh
#
# The other tests use the same terms with several excitations at a time, with
# the mass of elements and with a load that is held constant with loadConst.

DT = 0.01
NUM_STEPS = 50
ACCELERATIONS = [0.0, 3.0, -2.0, 4.0, -1.0, 2.0, 0.0, 0.0]

# Relative perturbation for the central finite differences and allowed
# difference relative to the largest finite difference of the history
FD_STEP = 1.0e-4
TOLERANCE = 1.0e-6


def assert_ddm_matches_finite_differences(history, value):
   # history(value, sensitivity) runs the analysis for one value of the parameter
   h = FD_STEP*abs(value)
   up = history(value + h, False)
   down = history(value - h, False)
   fd = [(u - d)/(2.0*h) for u, d in zip(up, down)]
   ddm = history(value, True)

   scale = max(abs(f) for f in fd)
   assert scale > 0.0
   for step, (d, f) in enumerate(zip(ddm, fd)):
      assert abs(d - f) <= TOLERANCE*scale, \
         f'step {step + 1}: DDM {d}, finite difference {f}'


def define_analysis(static=False):
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('BandGeneral')
   ops.test('NormDispIncr', 1.0e-12, 20)
   ops.algorithm('Newton')
   if static:
      ops.integrator('LoadControl', 0.1)
      ops.analysis('Static')
   else:
      ops.integrator('Newmark', 0.5, 0.25)
      ops.analysis('Transient')


def response(node, dof, sensitivity):
   # displacement, or its derivative with respect to parameter 1
   return ops.sensNodeDisp(node, dof, 1) if sensitivity else ops.nodeDisp(node, dof)


def transient_history(node, dof, sensitivity):
   define_analysis()
   if sensitivity:
      ops.sensitivityAlgorithm('-computeAtEachStep')

   history = []
   for _ in range(NUM_STEPS):
      assert ops.analyze(1, DT) == 0
      history.append(response(node, dof, sensitivity))
   return history


def row_of_masses(last_mass=1.0):
   # node 1 is the support, the masses are at the nodes 2 and 3
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.uniaxialMaterial('Elastic', 1, 100.0)
   ops.node(1, 0.0)
   ops.fix(1, 1)
   for tag, mass in ((2, 1.0), (3, last_mass)):
      ops.node(tag, 0.0)
      ops.mass(tag, mass)
      ops.element('zeroLength', tag - 1, tag - 1, tag, '-mat', 1, '-dir', 1)


def ground_motion(tag, direction, factor=1.0, *options):
   ops.timeSeries('Path', tag, '-dt', 0.1, '-values', *ACCELERATIONS, '-factor', factor)
   ops.pattern('UniformExcitation', tag, direction, '-accel', tag, *options)


def test_factor_of_uniform_excitation():
   def history(factor, sensitivity):
      row_of_masses()
      ground_motion(1, 1, factor)
      ops.parameter(1, 'loadPattern', 1, 'factor')
      return transient_history(3, 1, sensitivity)

   assert_ddm_matches_finite_differences(history, 1.5)


def test_nodal_mass_with_factor_of_uniform_excitation():
   def history(mass, sensitivity):
      row_of_masses(last_mass=mass)
      ground_motion(1, 1, 1.0, '-fact', 2.0)
      ops.parameter(1, 'node', 3, 'mass', 1)
      return transient_history(3, 1, sensitivity)

   assert_ddm_matches_finite_differences(history, 1.0)


def test_nodal_mass_with_mass_proportional_damping():
   def history(mass, sensitivity):
      row_of_masses(last_mass=mass)
      ground_motion(1, 1)
      ops.rayleigh(0.5, 0.0, 0.0, 0.0)
      ops.parameter(1, 'node', 3, 'mass', 1)
      return transient_history(3, 1, sensitivity)

   assert_ddm_matches_finite_differences(history, 1.0)


def test_nodal_load_in_static_analysis():
   def history(load, sensitivity):
      row_of_masses()
      ops.timeSeries('Linear', 1)
      ops.pattern('Plain', 1, 1)
      ops.load(3, load)
      ops.parameter(1, 'loadPattern', 1, 'loadAtNode', 3, 1)

      define_analysis(static=True)
      if sensitivity:
         ops.sensitivityAlgorithm('-computeAtEachStep')

      displacements = []
      for step in range(1, 6):
         assert ops.analyze(1) == 0
         displacements.append(response(3, 1, sensitivity))
         # the applied load is still that of the step
         assert ops.nodeUnbalance(3, 1) == pytest.approx(0.1*step*load)
      return displacements

   assert_ddm_matches_finite_differences(history, 12.0)


def test_factor_of_time_series_in_static_analysis():
   def history(factor, sensitivity):
      row_of_masses()
      ops.timeSeries('Linear', 1, '-factor', factor)
      ops.pattern('Plain', 1, 1)
      ops.load(3, 12.0)
      ops.parameter(1, 'loadPattern', 1, 'timeSeries', 'factor')

      define_analysis(static=True)
      if sensitivity:
         ops.sensitivityAlgorithm('-computeAtEachStep')

      displacements = []
      for _ in range(5):
         assert ops.analyze(1) == 0
         displacements.append(response(3, 1, sensitivity))
      return displacements

   assert_ddm_matches_finite_differences(history, 2.0)


# A beam and a truss, both inclined, meet at node 2. The ground moves in both
# directions and rotates. Every excitation has its own influence vectors, and
# the inertia loads come from the node and from the two elements.
FRAME = {
   'horizontal motion': 1.5,
   'vertical motion': 0.8,
   'rotation': 0.3,
   'mass of the node': 0.5,
   'mass of the beam': 0.2,
   'mass of the truss': 0.1,
}
FRAME_PARAMETERS = {
   'horizontal motion': ('loadPattern', 1, 'factor'),
   'vertical motion': ('loadPattern', 2, 'factor'),
   'rotation': ('loadPattern', 3, 'factor'),
   'mass of the node': ('node', 2, 'mass', 'xy'),
   'mass of the beam': ('element', 1, 'rho'),
   'mass of the truss': ('element', 2, 'rho'),
}


@pytest.mark.parametrize('mass_matrix', ['lumped', 'consistent'])
@pytest.mark.parametrize('parameter', FRAME)
def test_several_excitations_and_element_mass(parameter, mass_matrix):
   def history(value, sensitivity):
      values = dict(FRAME)
      values[parameter] = value
      consistent = mass_matrix == 'consistent'

      ops.wipe()
      ops.model('basic', '-ndm', 2, '-ndf', 3)
      ops.node(1, 0.0, 0.0)
      ops.node(2, 3.0, 4.0)
      ops.node(3, 5.0, 0.0)
      ops.fix(1, 1, 1, 1)
      ops.fix(3, 1, 1, 1)
      ops.mass(2, values['mass of the node'], values['mass of the node'], 0.0)

      ops.section('Elastic', 1, 1000.0, 1.0, 1.0)
      ops.geomTransf('Linear', 1)
      ops.beamIntegration('Lobatto', 1, 1, 3)
      ops.element('dispBeamColumn', 1, 1, 2, 1, 1, '-mass', values['mass of the beam'],
                  *(['-cMass'] if consistent else []))
      ops.uniaxialMaterial('Elastic', 1, 200.0)
      ops.element('truss', 2, 3, 2, 1.0, 1, '-rho', values['mass of the truss'],
                  '-cMass', 1 if consistent else 0, '-doRayleigh', 1)

      ground_motion(1, 1, values['horizontal motion'], '-fact', 2.0)
      ground_motion(2, 2, values['vertical motion'], '-fact', -0.5)
      ground_motion(3, 3, values['rotation'], '-fact', 0.4)
      ops.rayleigh(0.5, 0.0, 0.0, 0.0)
      ops.parameter(1, *FRAME_PARAMETERS[parameter])
      return transient_history(2, 1, sensitivity)

   assert_ddm_matches_finite_differences(history, FRAME[parameter])


# A cantilever of one elastic beam, whose mass is the only one
@pytest.mark.parametrize('mass_matrix', ['lumped', 'consistent'])
@pytest.mark.parametrize('ndm', [2, 3])
def test_mass_of_elastic_beam(ndm, mass_matrix):
   def history(rho, sensitivity):
      ndf = 3*(ndm - 1)

      ops.wipe()
      ops.model('basic', '-ndm', ndm, '-ndf', ndf)
      ops.node(1, *[0.0]*ndm)
      ops.node(2, *[0.0]*(ndm - 1), 3.0)
      ops.fix(1, *[1]*ndf)

      if ndm == 2:
         ops.geomTransf('Linear', 1)
         section = (1.0, 1000.0, 1.0)
      else:
         ops.geomTransf('Linear', 1, 0.0, 1.0, 0.0)
         section = (1.0, 1000.0, 400.0, 1.0, 1.0, 1.0)
      ops.element('elasticBeamColumn', 1, 1, 2, *section, 1, '-mass', rho,
                  *(['-cMass'] if mass_matrix == 'consistent' else []))

      ground_motion(1, 1)
      ops.rayleigh(0.5, 0.0, 0.0, 0.0)
      ops.parameter(1, 'element', 1, 'rho')
      return transient_history(2, 1, sensitivity)

   assert_ddm_matches_finite_differences(history, 0.8)


# A load that is held at a load factor of 0.4 with loadConst and a second load
# that increases
STATIC_LOADS = {'held': 12.0, 'increasing': -8.0}


@pytest.mark.parametrize('parameter', STATIC_LOADS)
def test_static_analysis_after_loadconst(parameter):
   def history(value, sensitivity):
      loads = dict(STATIC_LOADS)
      loads[parameter] = value

      row_of_masses()
      define_analysis(static=True)
      if sensitivity:
         ops.sensitivityAlgorithm('-computeAtEachStep')

      ops.timeSeries('Linear', 1)
      ops.pattern('Plain', 1, 1)
      ops.load(3, loads['held'])
      if parameter == 'held':
         ops.parameter(1, 'loadPattern', 1, 'loadAtNode', 3, 1)
      assert ops.analyze(4) == 0
      ops.loadConst('-time', 0.0)

      ops.pattern('Plain', 2, 1)
      ops.load(2, loads['increasing'])
      if parameter == 'increasing':
         ops.parameter(1, 'loadPattern', 2, 'loadAtNode', 2, 1)

      displacements = []
      for _ in range(5):
         assert ops.analyze(1) == 0
         displacements.append(response(3, 1, sensitivity))
      return displacements

   assert_ddm_matches_finite_differences(history, STATIC_LOADS[parameter])
