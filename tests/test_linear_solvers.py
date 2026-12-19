"""The linear system solvers (the system command) against BandGeneral.

Every solver must give the same answer as BandGeneral on:
  - a plane-stress quad mesh: symmetric positive definite, solved linearly and
    with a nonlinear (J2, Newton) material, by every solver;
  - blocks sliding on frictional contact elements: the tangent is unsymmetric,
    solved by the solvers for general matrices;
  - a truss with constraints Lagrange: symmetric with zeros on the diagonal,
    solved by the solvers that pivot;
  - a linear transient analysis (and an explicit one for Diagonal).

Solvers not in the build (Mumps without MUMPS, UmfPack once removed, Itpack,
which CMake does not build) are skipped. Not covered: PFEM, PythonSparse and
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


# --- explicit: lumped mass and central difference, so the system is diagonal

def _explicit(system_args, steps=200):
    tip = _quad_mesh()
    for n in range(1, 13*9 + 1):
        ops.mass(n, 1.0e-3, 1.0e-3)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system(*system_args)
    ops.algorithm("Linear")
    ops.integrator("CentralDifference")
    ops.analysis("Transient")
    out = []
    for _ in range(steps):
        assert ops.analyze(1, 1.0e-5) == 0
        out.append(ops.nodeDisp(tip[0], 2))
    return out


@pytest.mark.parametrize("args", [("Diagonal",), ("Diagonal", "-lumped")])
def test_diagonal_explicit_matches_bandgeneral(args):
    _need(args)
    ref = _explicit(("BandGeneral",))
    assert max(abs(x) for x in ref) > 0.0
    _close(_explicit(args), ref)
