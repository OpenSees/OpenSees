import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# Nodes 1, 2 and 3 each on a spring K with a load P. Tied by u2 = 0.8 u1 + 0.5 u3 (or u2 = 0.8 u1),
# the load at node 2 and its spring act at the retained nodes. By hand:
K = 20.0
P = 10.0
FREE = [P/K, P/K, P/K]
ONE_TERM = [1.8*P/(1.64*K), 0.8*1.8*P/(1.64*K), P/K]
TWO_TERMS = [1.65*P/(1.89*K), (0.8*1.65 + 0.5*1.74)*P/(1.89*K), 1.74*P/(1.89*K)]


def model():
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(0, 0.0)
   ops.fix(0, 1)
   ops.uniaxialMaterial('Elastic', 1, K)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   for node in (1, 2, 3):
      ops.node(node, 0.0)
      ops.element('zeroLength', node, 0, node, '-mat', 1, '-dir', 1)
      ops.load(node, P)


def tie(terms):
   ops.equationConstraint(2, 1, 1.0, 1, 1, -0.8, *((3, 1, -0.5) if terms == 2 else ()))


def solve(steps):
   # each step adds half of the load
   ops.wipeAnalysis()
   ops.constraints('Lagrange')
   ops.numberer('Plain')
   ops.system('FullGeneral')
   ops.test('NormDispIncr', 1e-12, 10)
   ops.algorithm('Newton')
   ops.integrator('LoadControl', 0.5)
   ops.analysis('Static', '-noWarnings')
   if steps > 0:
      assert ops.analyze(steps) == 0
   return [ops.nodeDisp(node, 1) for node in (1, 2, 3)]


@pytest.fixture(autouse=True)
def clean():
   ops.wipe()
   yield
   ops.wipe()


def test_wipe_removes_the_constraint():
   model()
   tie(1)
   assert solve(2) == pytest.approx(ONE_TERM, rel=1e-12)

   model()
   assert solve(2) == pytest.approx(FREE, rel=1e-12)

   model()
   tie(2)
   assert solve(2) == pytest.approx(TWO_TERMS, rel=1e-12)


@pytest.mark.parametrize('into', ['empty domain', 'defined model'])
@pytest.mark.parametrize('free_steps', [0, 1])  # steps before the nodes are tied: the constraint starts from their displacements
@pytest.mark.parametrize('terms, tied', [(1, ONE_TERM), (2, TWO_TERMS)])
def test_restore(tmp_path, terms, tied, free_steps, into):
   model()
   solve(free_steps)
   tie(terms)
   solve(1)
   ops.database('File', str(tmp_path / 'db'))
   ops.save(1)

   if into == 'defined model':
      model()
      tie(terms)
   else:
      ops.wipe()
      ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.database('File', str(tmp_path / 'db'))
   ops.restore(1)

   exact = [free_steps*0.5*u0 + u for u0, u in zip(FREE, tied)]
   assert solve(1) == pytest.approx(exact, rel=1e-12)
