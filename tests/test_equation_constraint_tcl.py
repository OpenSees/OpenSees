"""equationConstraint in the Tcl executable. Set OPENSEES_TCL to its path.

Springs k2, k3, k4 hold nodes 2, 3, 4 in the second direction, and 2 u4 - u2 - 3 u3 = 0. A force P on
node 4 gives, with r2 = 1/2 and r3 = 3/2 the parts of u2 and u3 in u4:

   u4 = P/(k4 + 1/(r2^2/k2 + r3^2/k3)),   u2 = r2 S/k2,   u3 = r3 S/k3,   S = P - k4 u4

The first direction has no equation, so there node 4 moves alone.
"""
import os
import subprocess

import pytest

EXECUTABLE = os.environ.get('OPENSEES_TCL')
pytestmark = pytest.mark.skipif(not EXECUTABLE, reason='set OPENSEES_TCL to test the Tcl executable')

K = {2: 100.0, 3: 250.0, 4: 40.0}
P = 12.0

MODEL = f"""
proc build {{}} {{
   model basic -ndm 2 -ndf 2
   foreach {{tag k}} {{2 {K[2]} 3 {K[3]} 4 {K[4]}}} {{
      node $tag $tag 0.0
      node 1$tag $tag 0.0
      fix 1$tag 1 1
      uniaxialMaterial Elastic $tag $k
      element zeroLength $tag 1$tag $tag -mat $tag $tag -dir 1 2
   }}
   timeSeries Linear 1
   pattern Plain 1 1 {{load 4 {P} {P}}}
}}
proc solve {{handler}} {{
   eval constraints $handler
   numberer Plain
   system FullGeneral
   test NormDispIncr 1e-12 10
   algorithm Newton
   integrator LoadControl 1.0
   analysis Static
   if {{[analyze 1] != 0}} {{error "analyze failed"}}
   puts "u [nodeDisp 2 2] [nodeDisp 3 2] [nodeDisp 4 2] [nodeDisp 2 1] [nodeDisp 3 1] [nodeDisp 4 1]"
}}
"""


def run(tmp_path, text):
   script = tmp_path / 'equation.tcl'
   script.write_text(MODEL + text + '\nputs finished\n')
   result = subprocess.run([EXECUTABLE, str(script)], capture_output=True, text=True, cwd=tmp_path)
   lines = (result.stdout + result.stderr).splitlines()
   assert 'finished' in lines, '\n'.join(lines[-5:])
   return lines


def displacements(lines):
   return [[float(word) for word in line.split()[1:]] for line in lines if line.startswith('u ')]


def by_hand():
   r2, r3 = 0.5, 1.5
   u4 = P/(K[4] + 1.0/(r2**2/K[2] + r3**2/K[3]))
   S = P - K[4]*u4
   return [r2*S/K[2], r3*S/K[3], u4, 0.0, 0.0, P/K[4]]


@pytest.mark.parametrize('handler, tolerance', [('Lagrange', 1e-10), ('Penalty 1e9 1e9', 1e-5)])
def test_displacements(tmp_path, handler, tolerance):
   lines = run(tmp_path, f"""
build
equationConstraint 4 2 2.0  2 2 -1.0  3 2 -3.0
solve {{{handler}}}
""")
   (u,) = displacements(lines)
   assert u == pytest.approx(by_hand(), rel=tolerance, abs=1e-12)


@pytest.mark.parametrize('handler, tolerance', [('Lagrange', 1e-10), ('Penalty 1e9 1e9', 1e-5)])
def test_one_retained_node(tmp_path, handler, tolerance):
   # u4 = u2: the two springs share the force
   lines = run(tmp_path, f"""
build
equationConstraint 4 2 1.0  2 2 -1.0
solve {{{handler}}}
""")
   (u,) = displacements(lines)
   together = P/(K[2] + K[4])
   assert u == pytest.approx([together, 0.0, together, 0.0, 0.0, P/K[4]], rel=tolerance, abs=1e-12)


@pytest.mark.parametrize('words', ['', '4 2 2.0', '4 2 2.0 2 2', 'x 2 2.0 2 2 -1.0', '4 2 0.0 2 2 -1.0',
                                   '4 2 2.0 2 x -1.0',
                                   '4 2 2.0 99 2 -1.0', '99 2 2.0 4 2 -1.0'])
def test_errors(tmp_path, words):
   # too few numbers, no number, a coefficient of zero, a node that does not exist
   lines = run(tmp_path, f"""
build
puts "known [info commands equationConstraint]"
puts "error [catch {{equationConstraint {words}}}]"
solve Lagrange
""")
   assert 'known equationConstraint' in lines
   assert 'error 1' in lines
   # nothing was added
   (u,) = displacements(lines)
   assert u[:3] == pytest.approx([0.0, 0.0, P/K[4]], rel=1e-10, abs=1e-12)
