try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Stress of StainlessECThermal against EN 1993-1-2, Annex C.
#
# A beam fixed at both ends is heated uniformly, so its mechanical strain is minus
# the thermal elongation, and its axial force divided by the area is the stress.

E, AREA = 200.0e9, 0.02
STRENGTH = {
   'Grade14301': (210.0e6, 520.0e6),
   'Grade14404': (240.0e6, 530.0e6),
   'Grade14571': (240.0e6, 540.0e6),
   'Grade14003': (280.0e6, 450.0e6),
   'Grade14462': (460.0e6, 660.0e6),
}

# grade, temperature in degrees C, and at that temperature, from tables C.1 and C.2
# (linear between the rows): k_E, k_0.2p, k_u, k_Ect and the ultimate strain
CASES = [
   ('Grade14404', 60.0, 0.98, 0.94, 0.965, 0.0495, 0.40),
   ('Grade14404', 1100.0, 0.10, 0.05, 0.04, 0.02, 0.20),
   ('Grade14301', 1150.0, 0.05, 0.015, 0.015, 0.02, 0.20),
   ('Grade14404', 1150.0, 0.05, 0.025, 0.02, 0.02, 0.20),
   ('Grade14571', 1150.0, 0.05, 0.0375, 0.0275, 0.02, 0.20),
   ('Grade14003', 1150.0, 0.05, 0.0175, 0.0225, 0.03, 0.15),
   ('Grade14462', 1150.0, 0.05, 0.0075, 0.01, 0.025, 0.15),
   ('Grade14462', 60.0, 0.98, 0.955, 0.965, 0.085, 0.20),
   ('Grade14462', 400.0, 0.84, 0.72, 0.82, 0.033, 0.20),
   ('Grade14462', 550.0, 0.78, 0.605, 0.64, 0.030, 0.20),
]


def elongation(temp):
   return (16 + 4.79e-3*temp - 1.243e-6*temp**2)*(temp - 20)*1.0e-6


def annex_c_stress(strain, Ea, fp, fu, Ect, eu):
   ec = fp/Ea + 0.002
   if strain <= ec:
      b = (1 - ec*Ect/fp)*Ea*ec/((Ea*ec/fp - 1)*fp)
      a = (Ea*ec - fp)/(fp*ec**b)
      return Ea*strain/(1 + a*strain**b)
   e = (fu - fp)**2/((eu - ec)*Ect - 2*(fu - fp))
   c2 = (eu - ec)*(eu - ec + e/Ect)
   d2 = e*(eu - ec)*Ect + e**2
   return fp - e + (d2/c2*(c2 - (eu - strain)**2))**0.5


def heated_beam_stress(grade, temp):
   ops.wipe()
   ops.model('basic', '-ndm', 2, '-ndf', 3)
   for tag in (1, 2, 3):
      ops.node(tag, float(tag), 0.0)
   ops.fix(1, 1, 1, 1)
   ops.fix(2, 1, 1, 1)
   # a loaded spring, because the analysis needs a free degree of freedom
   ops.fix(3, 0, 1, 1)
   ops.uniaxialMaterial('Elastic', 2, 1.0)
   ops.element('truss', 2, 2, 3, 1.0, 2)

   fy, fu = STRENGTH[grade]
   ops.uniaxialMaterial('StainlessECThermal', 1, grade, fy, E, fu)
   ops.section('FiberThermal', 1)
   for y in (-0.05, 0.05):
      ops.fiber(y, 0.0, AREA/2, 1)
   ops.geomTransf('Linear', 1)
   ops.beamIntegration('Lobatto', 1, 1, 3)
   ops.element('dispBeamColumnThermal', 1, 1, 2, 1, 1)

   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   ops.load(3, 1.0, 0.0, 0.0)
   # the load is the rise above 20 degrees C
   ops.eleLoad('-ele', 1, '-type', '-beamThermal', temp - 20, -0.1, temp - 20, 0.1)

   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.algorithm('Linear')
   ops.integrator('LoadControl', 1.0)
   ops.analysis('Static')
   assert ops.analyze(1) == 0
   # compression is positive here
   stress = ops.eleForce(1)[0]/AREA
   ops.wipe()
   return stress


@pytest.mark.parametrize('grade, temp, kE, kp, ku, kEct, eu', CASES)
def test_stress_follows_annex_c(grade, temp, kE, kp, ku, kEct, eu):
   fy, fu = STRENGTH[grade]
   expected = annex_c_stress(elongation(temp), kE*E, kp*fy, ku*fu, kEct*E, eu)
   assert heated_beam_stress(grade, temp) == pytest.approx(expected, rel=1.0e-4)


@pytest.mark.parametrize('grade', STRENGTH)
def test_no_strength_at_1200_degrees(grade):
   assert heated_beam_stress(grade, 1200.0) == pytest.approx(0.0, abs=1.0)
