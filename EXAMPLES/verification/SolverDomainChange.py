# Linear solvers must give correct results after the domain changes more than
# once (elements and nodes removed between analysis steps), since each change
# calls setSize() again on the same system of equations.
# (Python version of SolverDomainChange.tcl)
#
# Model: node 1 (fixed) -- three parallel trusses -- node 2 (loaded) -- node 3 -- node 4
# Exact result: displacement of node 2 = P / (n E), n = number of parallel trusses
# (A = L = 1).

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

from verify import assert_close, report

print("SolverDomainChange.py: Verification of linear solvers after repeated domain changes")

E = 100.0
P = 10.0

for system in ["UmfPack", "SparseGeneral", "FullGeneral", "BandGeneral"]:

    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    for tag in range(1, 5):
        ops.node(tag, tag - 1.0)
    ops.fix(1, 1)
    ops.uniaxialMaterial("Elastic", 1, E)
    for tag in (1, 2, 3):
        ops.element("truss", tag, 1, 2, 1.0, 1)
    ops.element("truss", 4, 2, 3, 1.0, 1)
    ops.element("truss", 5, 3, 4, 1.0, 1)

    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, P)

    ops.system(system)
    ops.numberer("RCM")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")

    # initial system, then two domain changes (each resizes the system of equations)
    stages = [
        ("initial", [], 3),
        ("first change", [("element", 3), ("element", 5), ("node", 4)], 2),
        ("second change", [("element", 2), ("element", 4), ("node", 3)], 1),
    ]
    for stage, removals, nTruss in stages:
        for r in removals:
            ops.remove(*r)
        assert_close(ops.analyze(1), 0, f"{system} {stage}: analyze")
        assert_close(ops.nodeDisp(2, 1), P / (nTruss * E), f"{system} {stage}: node 2 disp")
    print(f"  {system} done")

ops.wipe()
report("SolverDomainChange.py")
