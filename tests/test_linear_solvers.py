"""The linear system solvers (the system command) against BandGeneral.

Every solver must give the same answer as BandGeneral on:
  - a plane-stress quad mesh: symmetric positive definite, solved linearly and
    with a nonlinear (J2, Newton) material, by every solver;
  - blocks sliding on frictional contact elements: the tangent is unsymmetric,
    solved by the solvers for general matrices;
  - a truss with constraints Lagrange: symmetric with zeros on the diagonal,
    solved by the solvers that pivot;
  - a linear transient analysis (and an explicit one for Diagonal);
  - no system command: the default, SparseDirect -symm;
  - system AMG (iterative): also on a 3D brick block and a 2D frame, large
    enough for a multigrid hierarchy (AMGCL solves under 3000 unknowns directly),
    and on u-p (pore pressure) element meshes, 3D brickUP and 2D quadUP, solved
    with its Schur complement pressure correction (system AMG -preconditioner schur).

Solvers not in the build (Mumps without MUMPS, AMG without AMGCL, UmfPack once
removed, Itpack, which CMake does not build) are skipped. Not covered: PFEM, PythonSparse and
the parallel solvers (Petsc, MPIDiagonal, ParallelProfileSPD; OpenSeesSP/MP).

system SparseDirect <-unsymm|-symm|-spd> <-backend accelerate|pardiso|mumps|superlu> <-reuse>
hands the system to the platform sparse direct solver (Apple Accelerate on macOS,
Intel oneMKL PARDISO on x86-64 when built with MKL, sequential MUMPS) and falls
back to SuperLU.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


def _amg(solver="cg", precond="amg", smoother="chebyshev", *extra):
    # system AMG: the solver, preconditioner and smoother must all be given
    return ("AMG", "-solver", solver, "-preconditioner", precond, "-smoother", smoother) + extra


# solvers for symmetric positive definite matrices: every solver.
# (args, rtol): SProfileSPD works in single precision, Itpack is iterative
SPD_SOLVERS = [
    (("BandSPD",), 1.0e-9),
    (("ProfileSPD",), 1.0e-9),
    (("SProfileSPD",), 1.0e-3),
    (("SparseSYM",), 1.0e-9),
    (("SparseSPD",), 1.0e-9),
    (("SuperLU",), 1.0e-9),
    (("SparseGeneral",), 1.0e-9),
    (("UmfPack",), 1.0e-9),
    (("FullGeneral",), 1.0e-9),
    (("SparseDirect",), 1.0e-9),
    (("SparseDirect", "-unsymm"), 1.0e-9),
    (("SparseDirect", "-symm"), 1.0e-9),
    (("SparseDirect", "-spd"), 1.0e-9),
    (("SparseDirect", "-backend", "superlu"), 1.0e-9),
    (("SparseDirect", "-backend", "mumps"), 1.0e-9),
    (("SparseDirect", "-backend", "mumps", "-spd"), 1.0e-9),
    (("Mumps",), 1.0e-9),
    (("Mumps", "-symm"), 1.0e-9),
    (("Mumps", "-spd"), 1.0e-9),
    (("Itpack", 1, "-iter", 2000, "-zeta", 1.0e-12), 1.0e-6),
    (_amg(), 1.0e-6),
    (_amg("cg", "amg", "chebyshev", "-noRigid"), 1.0e-6),
    (_amg("cg", "amg", "ilu0"), 1.0e-6),
    (_amg("bicgstab"), 1.0e-6),
    (_amg("gmres"), 1.0e-6),
]

# solvers for general (unsymmetric) matrices
GENERAL_SOLVERS = [
    ("SuperLU",),
    ("UmfPack",),
    ("FullGeneral",),
    ("SparseDirect",),
    ("SparseDirect", "-unsymm"),
    ("SparseDirect", "-backend", "superlu"),
    ("SparseDirect", "-backend", "mumps"),
    ("Mumps",),
    ("Mumps", "-unsymm"),
]


def _ids(cases):
    return [" ".join(str(a) for a in (c[0] if isinstance(c[0], tuple) else c)) for c in cases]


def _quad_mesh(nx=12, ny=8, nonlinear=False):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    L, H = 6.0, 2.0
    for j in range(ny + 1):
        for i in range(nx + 1):
            ops.node(j*(nx + 1) + i + 1, i*L/nx, j*H/ny)
    for j in range(ny + 1):
        ops.fix(j*(nx + 1) + 1, 1, 1)
    if nonlinear:
        ops.nDMaterial("J2Plasticity", 1, 1.67e5, 7.7e4, 250.0, 250.0, 0.0, 1.0e3)
        ops.nDMaterial("PlaneStress", 2, 1)
        mat = 2
    else:
        ops.nDMaterial("ElasticIsotropic", 1, 2.0e5, 0.3)
        mat = 1
    for j in range(ny):
        for i in range(nx):
            n1 = j*(nx + 1) + i + 1
            ops.element("quad", j*nx + i + 1, n1, n1 + 1, n1 + nx + 2, n1 + nx + 1,
                        0.1, "PlaneStress", mat)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    tip = [j*(nx + 1) + nx + 1 for j in range(ny + 1)]
    for n in tip:
        ops.load(n, 0.0, -40.0/len(tip))
    return tip


def _available(args):
    # a solver not in this build is an error in the system command
    _quad_mesh()
    try:
        ops.system(*args)
        return True
    except Exception:
        return False


def _need(args):
    if not _available(args):
        pytest.skip(f"system {' '.join(str(a) for a in args)}: not in this build")


def _static(system_args, nonlinear=False, steps=1):
    tip = _quad_mesh(nonlinear=nonlinear)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system(*system_args)
    if nonlinear:
        ops.test("NormDispIncr", 1.0e-10, 30, 0)
        ops.algorithm("Newton")
    else:
        ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0/steps)
    ops.analysis("Static")
    assert ops.analyze(steps) == 0
    return [ops.nodeDisp(n, 2) for n in tip]


def _close(a, b, rtol=1.0e-9):
    scale = max(abs(x) for x in b)
    assert scale > 0.0
    for x, y in zip(a, b):
        assert abs(x - y) <= rtol*scale


# --- every solver on the symmetric positive definite quad mesh

@pytest.mark.parametrize("args, rtol", SPD_SOLVERS, ids=_ids(SPD_SOLVERS))
def test_linear_matches_bandgeneral(args, rtol):
    _need(args)
    ref = _static(("BandGeneral",))
    _close(_static(args), ref, rtol=rtol)


@pytest.mark.parametrize("args, rtol",
                         [c for c in SPD_SOLVERS if c[1] <= 1.0e-9] + [
                             (("SparseDirect", "-unsymm", "-reuse"), 1.0e-9),
                             (("SparseDirect", "-symm", "-reuse"), 1.0e-9),
                         ],
                         ids=_ids([c for c in SPD_SOLVERS if c[1] <= 1.0e-9]) +
                             ["SparseDirect -unsymm -reuse", "SparseDirect -symm -reuse"])
def test_nonlinear_matches_bandgeneral(args, rtol):
    # (not the single precision and iterative solvers: Newton's 1e-10 test)
    _need(args)
    ref = _static(("BandGeneral",), nonlinear=True, steps=10)
    _close(_static(args, nonlinear=True, steps=10), ref, rtol=1.0e-7)


def test_bad_backend_is_an_error():
    _quad_mesh()
    with pytest.raises(Exception):
        ops.system("SparseDirect", "-backend", "nosuchsolver")


def test_unknown_system_is_an_error():
    _quad_mesh()
    with pytest.raises(Exception):
        ops.system("NoSuchSolver")


# --- frictional contact: once the blocks slide the tangent has mu*Kn in one
# triangle only, so the matrix is unsymmetric

def _sliding_blocks(system_args, n=3):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.uniaxialMaterial("Elastic", 1, 50.0)
    ops.uniaxialMaterial("Elastic", 2, 1.0e4)
    for i in range(n):
        ops.node(1 + i, float(i), 0.0)    # ground
        ops.fix(1 + i, 1, 1)
        ops.node(11 + i, float(i), 0.0)   # block
        ops.node(21 + i, float(i), 0.0)   # spring anchor
        ops.fix(21 + i, 1, 1)
        ops.element("zeroLengthContact2D", 1 + i, 11 + i, 1 + i, 1.0e5, 1.0e5, 0.3,
                    "-normal", 0.0, 1.0)
        ops.element("zeroLength", 100 + i, 21 + i, 11 + i, "-mat", 1, 1, "-dir", 1, 2)
    for i in range(n - 1):
        ops.element("twoNodeLink", 200 + i, 11 + i, 12 + i, "-mat", 2, 2, "-dir", 1, 2)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for i in range(n):
        ops.load(11 + i, 0.0, -100.0)
    ops.constraints("Plain")
    ops.numberer("RCM")
    if system_args is not None:
        ops.system(*system_args)
    ops.test("NormDispIncr", 1.0e-12, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.5)
    ops.analysis("Static")
    assert ops.analyze(2) == 0
    ops.loadConst("-time", 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(11, 1.0, 0.0)
    ops.integrator("LoadControl", 10.0)
    assert ops.analyze(15) == 0
    return [ops.nodeDisp(11 + i, j) for i in range(n) for j in (1, 2)]


@pytest.mark.parametrize("args", GENERAL_SOLVERS, ids=_ids(GENERAL_SOLVERS))
def test_unsymmetric_matches_bandgeneral(args):
    _need(args)
    ref = _sliding_blocks(("BandGeneral",))
    assert ref[0] > 0.1   # the blocks slid
    _close(_sliding_blocks(args), ref, rtol=1.0e-10)


def _have_backend(name, capfd):
    # a backend not in the build falls back to the default with a warning
    _quad_mesh()
    capfd.readouterr()
    ops.system("SparseDirect", "-backend", name)
    return "not available" not in capfd.readouterr().err


def test_unavailable_backend_falls_back():
    # every name is accepted by every build, so scripts are portable
    for name in ("accelerate", "pardiso", "mumps", "superlu", "auto"):
        _quad_mesh()
        ops.system("SparseDirect", "-backend", name)


def test_symm_on_unsymmetric_matrix_warns(capfd):
    if not any(_have_backend(n, capfd) for n in ("accelerate", "pardiso", "mumps")):
        pytest.skip("no Accelerate, PARDISO or MUMPS in this build (SuperLU fallback)")
    capfd.readouterr()
    _sliding_blocks(("SparseDirect", "-symm"))
    assert "declared symmetric is not" in capfd.readouterr().err


# --- constraints Lagrange: symmetric, zeros on the diagonal; fine with a pivoting
# (general or symmetric indefinite) solve, fails without pivoting (SPD)

def _lagrange_truss(system_args):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.node(1, 0.0, 0.0); ops.node(2, 1.0, 0.0); ops.node(3, 2.0, 0.0)
    ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.fix(3, 0, 1)
    ops.uniaxialMaterial("Elastic", 1, 100.0)
    ops.element("truss", 1, 1, 2, 1.0, 1)
    ops.element("truss", 2, 2, 3, 1.0, 1)
    ops.equalDOF(2, 3, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 10.0, 0.0)
    ops.constraints("Lagrange")
    ops.numberer("Plain")
    if system_args is not None:
        ops.system(*system_args)
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    return ops.analyze(1)


LAGRANGE_SOLVERS = [(a, True) for a in [("BandGeneral",)] + GENERAL_SOLVERS] + [
    (("SparseDirect", "-symm"), True),
    (("Mumps", "-symm"), True),
    (("Mumps", "-spd"), False),       # an ignored flag would solve fine
    (("Mumps", "-matrixType", 1), False),
    (("Mumps", "-ICNTL14", 30, "-spd"), False),
]


@pytest.mark.parametrize("args, ok", LAGRANGE_SOLVERS, ids=_ids(LAGRANGE_SOLVERS))
def test_lagrange_indefinite(args, ok):
    _need(args)
    assert (_lagrange_truss(args) == 0) == ok
    if ok:
        assert abs(ops.nodeDisp(3, 1) - 0.1) < 1.0e-12


# --- no system command: the default is SparseDirect -symm

def test_default_system_is_sparsedirect_symm():
    # ProfileSPD (the default before) cannot factor the zero diagonal of the
    # Lagrange truss; SparseDirect -symm pivots
    assert _lagrange_truss(None) == 0
    assert abs(ops.nodeDisp(3, 1) - 0.1) < 1.0e-12


def test_default_system_warns_on_unsymmetric(capfd):
    if not any(_have_backend(n, capfd) for n in ("accelerate", "pardiso", "mumps")):
        pytest.skip("no Accelerate, PARDISO or MUMPS in this build (SuperLU fallback)")
    capfd.readouterr()
    _sliding_blocks(None)
    err = capfd.readouterr().err
    assert "declared symmetric is not" in err and "SparseDirect -unsymm" in err


# --- system Mumps options

@pytest.mark.parametrize("args", [
    ("Mumps", "-matrixType", 2),
    ("Mumps", "-unsymm"),
    ("Mumps", "-ICNTL7", 5, "-ICNTL14", 40),
    ("Mumps", "-ICNTL7", 5, "-symm"),
])
def test_mumps_options_match_bandgeneral(args):
    _need(args)
    ref = _static(("BandGeneral",), nonlinear=True, steps=10)
    _close(_static(args, nonlinear=True, steps=10), ref, rtol=1.0e-7)


def test_mumps_option_needs_value():
    _need(("Mumps",))
    _quad_mesh()
    with pytest.raises(Exception):
        ops.system("Mumps", "-ICNTL14")


# --- transient: linear elastic, constant dt, so the effective stiffness never
# changes (SparseDirect -reuse factors it once)

def _transient(system_args, steps=20):
    tip = _quad_mesh()
    for n in range(1, 13*9 + 1):
        ops.mass(n, 1.0e-3, 1.0e-3)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system(*system_args)
    ops.test("NormDispIncr", 1.0e-10, 10, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    out = []
    for _ in range(steps):
        assert ops.analyze(1, 0.01) == 0
        out.append(ops.nodeDisp(tip[0], 2))
    return out


TRANSIENT_SOLVERS = [c[0] for c in SPD_SOLVERS if c[1] <= 1.0e-9] + [
    ("SparseDirect", "-reuse"),
    ("SparseDirect", "-spd", "-reuse"),
    ("SparseDirect", "-symm", "-reuse"),
]


@pytest.mark.parametrize("args", TRANSIENT_SOLVERS, ids=_ids(TRANSIENT_SOLVERS))
def test_transient_matches_bandgeneral(args):
    _need(args)
    ref = _transient(("BandGeneral",))
    _close(_transient(args), ref)


# --- system AMG: iterative, so to a tolerance (the relative residual, 1e-10)

@pytest.mark.parametrize("args", [_amg(), _amg("cg", "amg", "chebyshev", "-reuse")],
                         ids=["AMG", "AMG -reuse"])
def test_amg_nonlinear_and_transient(args):
    _need(args)
    ref = _static(("BandGeneral",), nonlinear=True, steps=10)
    _close(_static(args, nonlinear=True, steps=10), ref, rtol=1.0e-6)
    ref = _transient(("BandGeneral",))
    _close(_transient(args), ref, rtol=1.0e-6)


def _brick_block(system_args, n=10):
    # n x n x n stdBricks, fixed at the base: 3*n*(n+1)^2 equations
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    tag = lambda i, j, k: 1 + i + (n + 1)*(j + (n + 1)*k)
    for k in range(n + 1):
        for j in range(n + 1):
            for i in range(n + 1):
                ops.node(tag(i, j, k), float(i), float(j), float(k))
                if k == 0:
                    ops.fix(tag(i, j, k), 1, 1, 1)
    ops.nDMaterial("ElasticIsotropic", 1, 1000.0, 0.25)
    e = 1
    for k in range(n):
        for j in range(n):
            for i in range(n):
                ops.element("stdBrick", e, tag(i, j, k), tag(i+1, j, k), tag(i+1, j+1, k),
                            tag(i, j+1, k), tag(i, j, k+1), tag(i+1, j, k+1),
                            tag(i+1, j+1, k+1), tag(i, j+1, k+1), 1)
                e += 1
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for j in range(n + 1):
        for i in range(n + 1):
            ops.load(tag(i, j, n), 1.0, 0.5, -1.0)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system(*system_args)
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    return [ops.nodeDisp(tag(n, n, n), d) for d in (1, 2, 3)] + \
           [ops.nodeDisp(tag(0, n//2, n//2), d) for d in (1, 2, 3)]


def _frame2d(system_args, stories=15, bays=60):
    # 2D frame, 3 DOFs (two translations and the rotation) at each node
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    tag = lambda i, k: 1 + i + (bays + 1)*k
    for k in range(stories + 1):
        for i in range(bays + 1):
            ops.node(tag(i, k), 6.0*i, 3.5*k)
            if k == 0:
                ops.fix(tag(i, k), 1, 1, 1)
    ops.geomTransf("Linear", 1)
    e = 1
    for k in range(stories + 1):
        for i in range(bays + 1):
            if k < stories:
                ops.element("elasticBeamColumn", e, tag(i, k), tag(i, k+1), 0.1, 2.0e8, 1.0e-3, 1)
                e += 1
            if k > 0 and i < bays:
                ops.element("elasticBeamColumn", e, tag(i, k), tag(i+1, k), 0.1, 2.0e8, 2.0e-3, 1)
                e += 1
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for k in range(1, stories + 1):
        ops.load(tag(0, k), 10.0, 0.0, 0.0)
        for i in range(bays + 1):
            ops.load(tag(i, k), 0.0, -20.0, 0.0)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system(*system_args)
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    top = tag(bays, stories)
    return [ops.nodeDisp(top, d) for d in (1, 2, 3)]


AMG_LARGE = [_amg(), _amg("cg", "amg", "chebyshev", "-noRigid"), _amg("cg", "amg", "ilu0"),
             _amg("gmres")]


@pytest.mark.parametrize("args", AMG_LARGE, ids=_ids(AMG_LARGE))
def test_amg_brick_block_matches_direct(args):
    _need(args)
    ref = _brick_block(("SparseDirect", "-spd"))
    _close(_brick_block(args), ref, rtol=1.0e-6)


@pytest.mark.parametrize("args", AMG_LARGE, ids=_ids(AMG_LARGE))
def test_amg_frame_matches_direct(args):
    _need(args)
    ref = _frame2d(("SparseDirect", "-spd"))
    _close(_frame2d(args), ref, rtol=1.0e-6)


@pytest.mark.parametrize("args", [
    _amg("nosuch"),
    _amg("cg", "amg", "nosuch"),
    _amg("cg", "nosuch"),
    ("AMG", "-solver", "cg", "-smoother", "chebyshev", "-preconditioner"),
    _amg("cg", "amg", "chebyshev", "-tol"),
    _amg("cg", "amg", "chebyshev", "-tol", "abc"),
    _amg("cg", "amg", "chebyshev", "-tol", -1.0),
    _amg("cg", "amg", "chebyshev", "-maxIter", 0),
    _amg("cg", "amg", "chebyshev", "-maxIter", 2.5),
    _amg("cg", "amg", "chebyshev", "-maxIter"),
    _amg("cg", "amg", "chebyshev", "-nosuchoption"),
    # the solver, preconditioner and smoother must be given
    ("AMG",),
    ("AMG", "-solver", "cg", "-preconditioner", "amg"),
    ("AMG", "-preconditioner", "amg", "-smoother", "chebyshev"),
    ("AMG", "-solver", "cg", "-smoother", "chebyshev"),
])
def test_amg_bad_option_is_an_error(args):
    _need(_amg())
    _quad_mesh()
    with pytest.raises(Exception):
        ops.system(*args)


def test_amg_not_converged_fails(capfd):
    # 2 iterations cannot reach 1e-10 (on 3630 equations, so with a multigrid
    # hierarchy, not the direct solve of a small system): the analysis fails
    _need(_amg())
    _brick_block(_amg())
    ops.wipeAnalysis()
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system(*_amg("cg", "amg", "chebyshev", "-maxIter", 2))
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    capfd.readouterr()
    assert ops.analyze(1) != 0
    assert "not converged" in capfd.readouterr().err


# --- system AMG -preconditioner schur on u-p elements: saddle point systems
# (displacements and pore pressures), solved with the Schur complement pressure
# correction. Given by the user: the solver does not look at the elements

def _up_transient(system_args, three_d=True, n=10):
    ops.wipe()
    if three_d:
        ops.model("basic", "-ndm", 3, "-ndf", 4)
        tag = lambda i, j, k: 1 + i + (n + 1)*(j + (n + 1)*k)
        for k in range(n + 1):
            for j in range(n + 1):
                for i in range(n + 1):
                    t = tag(i, j, k)
                    ops.node(t, float(i), float(j), float(k))
                    if k == 0:
                        ops.fix(t, 1, 1, 1, 0)
                    if k == n:
                        ops.fix(t, 0, 0, 0, 1)        # drained top
        ops.nDMaterial("ElasticIsotropic", 1, 1.0e5, 0.3, 1.8)
        e = 1
        for k in range(n):
            for j in range(n):
                for i in range(n):
                    ops.element("brickUP", e, tag(i, j, k), tag(i+1, j, k), tag(i+1, j+1, k),
                                tag(i, j+1, k), tag(i, j, k+1), tag(i+1, j, k+1),
                                tag(i+1, j+1, k+1), tag(i, j+1, k+1),
                                1, 2.2e6, 1.0, 1.0e-5, 1.0e-5, 1.0e-5)
                    e += 1
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        for j in range(n//2 + 1):
            for i in range(n//2 + 1):
                ops.load(tag(i, j, n), 0.0, 0.0, -10.0, 0.0)
        out = [(tag(0, 0, n), 3), (tag(n, n, n//2), 1), (tag(0, 0, n//2), 4), (tag(n, 0, 1), 4)]
    else:
        nx, ny = 6*n, 3*n
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        tag = lambda i, j: 1 + i + (nx + 1)*j
        for j in range(ny + 1):
            for i in range(nx + 1):
                t = tag(i, j)
                ops.node(t, 0.5*i, 0.5*j)
                if j == 0:
                    ops.fix(t, 1, 1, 0)
                if j == ny:
                    ops.fix(t, 0, 0, 1)
        ops.nDMaterial("ElasticIsotropic", 1, 1.0e5, 0.3, 1.8)
        e = 1
        for j in range(ny):
            for i in range(nx):
                ops.element("quadUP", e, tag(i, j), tag(i+1, j), tag(i+1, j+1), tag(i, j+1),
                            1.0, 1, 2.2e6, 1.0, 1.0e-5, 1.0e-5)
                e += 1
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        for i in range(nx//3):
            ops.load(tag(i, ny), 0.0, -10.0, 0.0)
        out = [(tag(0, ny), 2), (tag(nx, ny//2), 1), (tag(0, ny//2), 3), (tag(nx//2, 1), 3)]
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system(*system_args)
    ops.test("NormDispIncr", 1.0e-8, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.6, 0.3025)
    ops.analysis("Transient")
    assert ops.analyze(2, 0.01) == 0
    return [ops.nodeDisp(t, d) for t, d in out]


def _close_each(a, b, rtol):
    # displacements and pressures differ in scale: compare each to itself
    for x, y in zip(a, b):
        assert abs(x - y) <= rtol*abs(y) + 1.0e-14


SCHUR = _amg("gmres", "schur")


@pytest.mark.parametrize("three_d", [True, False], ids=["brickUP", "quadUP"])
@pytest.mark.parametrize("args", [SCHUR, _amg("bicgstab", "schur"), SCHUR + ("-reuse",)],
                         ids=["schur", "schur bicgstab", "schur -reuse"])
def test_amg_up_matches_direct(args, three_d):
    _need(args)
    ref = _up_transient(("SparseDirect", "-symm"), three_d)
    _close_each(_up_transient(args, three_d), ref, rtol=1.0e-6)


def test_amg_schur_with_cg_is_an_error():
    # the Schur complement pressure correction is not symmetric: no CG
    _need(_amg())
    _quad_mesh()
    with pytest.raises(Exception):
        ops.system(*_amg("cg", "schur"))


def test_amg_schur_without_pressures_fails(capfd):
    # schur on a model with no node of ndm+1 DOFs: an error, with a message
    _need(_amg())
    capfd.readouterr()
    ok, _ = _tied_top("Transformation", SCHUR)
    assert ok != 0
    assert "no pressure DOFs" in capfd.readouterr().err


def _tied_top(constraints, system_args, n=8):
    # brick block whose top is tied to its corner node by equalDOF
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    tag = lambda i, j, k: 1 + i + (n + 1)*(j + (n + 1)*k)
    for k in range(n + 1):
        for j in range(n + 1):
            for i in range(n + 1):
                ops.node(tag(i, j, k), float(i), float(j), float(k))
                if k == 0:
                    ops.fix(tag(i, j, k), 1, 1, 1)
    ops.nDMaterial("ElasticIsotropic", 1, 1000.0, 0.25)
    e = 1
    for k in range(n):
        for j in range(n):
            for i in range(n):
                ops.element("stdBrick", e, tag(i, j, k), tag(i+1, j, k), tag(i+1, j+1, k),
                            tag(i, j+1, k), tag(i, j, k+1), tag(i+1, j, k+1),
                            tag(i+1, j+1, k+1), tag(i, j+1, k+1), 1)
                e += 1
    m = tag(n, n, n)
    for j in range(n + 1):
        for i in range(n + 1):
            if tag(i, j, n) != m:
                ops.equalDOF(m, tag(i, j, n), 1, 2, 3)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(m, 50.0, 0.0, -100.0)
    ops.constraints(constraints)
    ops.numberer("RCM")
    ops.system(*system_args)
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    ok = ops.analyze(1)
    return ok, [ops.nodeDisp(m, 1), ops.nodeDisp(m, 3), ops.nodeDisp(tag(n//2, 0, n//2), 3)]


def test_amg_transformation_matches_direct():
    _need(_amg())
    ok, ref = _tied_top("Transformation", ("SparseDirect", "-symm"))
    assert ok == 0
    ok, res = _tied_top("Transformation", _amg())
    assert ok == 0
    _close(res, ref, rtol=1.0e-6)


def test_amg_lagrange_is_an_error(capfd):
    # the pressure correction does not converge with Lagrange multipliers:
    # AMG says so (use Transformation or a direct solver)
    _need(_amg())
    capfd.readouterr()
    ok, _ = _tied_top("Lagrange", _amg())
    assert ok != 0
    assert "constraints Lagrange" in capfd.readouterr().err
