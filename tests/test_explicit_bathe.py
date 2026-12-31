try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
from math import isclose
import pytest

# Python numbers reach the OPS_ parsers as text through OPS_GetString(), as
# they do in Tcl. Checked with the optional arguments of the ExplicitBathe
# integrator, with setParameter and with ASDEmbeddedNodeElement, whose
# parsers all read strings.

p = 0.54

# optional arguments after p, critical-timestep flag, -lnvd alpha
OPTIONS = [
   ((), 0, 0.0),
   ((0,), 0, 0.0),
   ((1,), 1, 0.0),
   ((True,), 1, 0.0),
   ((False,), 0, 0.0),
   ((1.0,), 1, 0.0),
   ((0.0,), 0, 0.0),
   (('1',), 1, 0.0),
   (('-lnvd', 0.05), 0, 0.05),
   ((0, '-lnvd', 0.05), 0, 0.05),
   ((1, '-lnvd', 0.05), 1, 0.05),
   (('-lnvd', 0.05, 1), 1, 0.05),
]

def unit_brick(E):
   ops.wipe()
   ops.model('basic','-ndm',3,'-ndf',3)

   corners = [(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)]
   for tag,(x,y,z) in enumerate(corners,1):
      ops.node(tag,float(x),float(y),float(z))
      ops.fix(tag,1,1,1 if z == 0 else 0)

   ops.nDMaterial('ElasticIsotropic',1,E,0.0,1.0)
   ops.element('stdBrick',1,*range(1,9),1)

   ops.timeSeries('Constant',1)
   ops.pattern('Plain',1,1)
   for tag in range(5,9):
      ops.load(tag,0.0,0.0,0.25)

@pytest.mark.parametrize('options,flag,alpha',OPTIONS)
def test_options(options,flag,alpha,capfd):
   ops.wipe()
   ops.model('basic','-ndm',1,'-ndf',1)
   capfd.readouterr()

   ops.integrator('ExplicitBathe',p,*options)

   err = capfd.readouterr().err
   assert 'WARNING' not in err
   assert f'p = {p}, compute_critical_timestep = {flag}' in err
   assert (f'alpha = {alpha}' in err) == (alpha > 0.0)

def test_unknown_option(capfd):
   ops.wipe()
   ops.model('basic','-ndm',1,'-ndf',1)
   capfd.readouterr()

   ops.integrator('ExplicitBathe',p,'-foo',1)

   err = capfd.readouterr().err
   assert 'unknown option -foo ignored' in err
   assert 'compute_critical_timestep = 1' in err

def test_analysis_runs_quietly(capfd):
   unit_brick(100.0)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('Diagonal')
   ops.algorithm('Linear')
   ops.integrator('ExplicitBathe',p)
   ops.analysis('Transient','-noWarnings')
   capfd.readouterr()

   assert ops.analyze(5,1.0e-3) == 0
   assert ops.nodeDisp(5,3) > 0.0
   assert capfd.readouterr().err == ''

@pytest.mark.parametrize('form',[str,int])
def test_set_parameter_point_number(form):
   # doubling E at all eight integration points halves the displacement
   unit_brick(100.0)
   for i in range(1,9):
      ops.setParameter('-val',200.0,'-ele',1,'material',form(i),'E')

   ops.analysis('Static','-noWarnings')
   assert ops.analyze(1) == 0
   assert isclose(ops.nodeDisp(5,3),1.0/200.0,rel_tol=1e-9)

@pytest.mark.parametrize('form',[str,int])
def test_embedded_node_fourth_retained_node(form):
   # the optional fourth retained node (tetrahedron) is read as a string
   ops.wipe()
   ops.model('basic','-ndm',3,'-ndf',3)
   corners = [(0,0,0),(1,0,0),(0,1,0),(0,0,1),(0.2,0.2,0.2)]
   for tag,(x,y,z) in enumerate(corners,1):
      ops.node(tag,float(x),float(y),float(z))

   ops.element('ASDEmbeddedNodeElement',1,5,1,2,3,form(4))

   assert ops.eleNodes(1) == [5,1,2,3,4]
