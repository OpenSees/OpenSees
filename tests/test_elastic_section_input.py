"""Input of the elastic sections: product of inertia and shear shape factors.

3D: tag, E, A, Iz, Iy, G, J, <alphaY, alphaZ>, <-Izy, Izy>
2D: tag, E, A, Iz, <G, alphaY>

Any other order or number of arguments is an error. alphaY without alphaZ, G without
alphaY in 2D and arguments left over were ignored without a message. The constructors
of the 3D sections report a bending stiffness that is not positive definite if Izy is
not zero.

Cantilever along x with a tip load P in y or in z. With D = Iz Iy - Izy^2 and
c = P L^3/(3 E D):

   load in y:   uy = c Iy + P L/(alphaY G A),   uz = c Izy
   load in z:   uy = c Izy,                     uz = c Iz + P L/(alphaZ G A)
"""
import os
import subprocess

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

EXECUTABLE = os.environ.get("OPENSEES_TCL")

E, A, IZ, IY, G, J, IZY = 2.0e8, 0.01, 2.0e-4, 1.0e-4, 8.0e7, 1.0e-5, 5.0e-5
ALPHA_Y, ALPHA_Z = 0.6, 0.9
LIMIT = (IZ * IY) ** 0.5
L, P = 3.0, 10.0
LOADS = {"y": (P, 0.0), "z": (0.0, P)}

BASE = [1, E, A, IZ, IY, G, J]
SHEAR = [ALPHA_Y, ALPHA_Z]
OPTION = ["-Izy", IZY]

# arguments, product of inertia, shear flexibility
ACCEPTED = {
    "no Izy": (BASE, 0.0, False),
    "no Izy, shear": (BASE + SHEAR, 0.0, True),
    "Izy": (BASE + OPTION, IZY, False),
    "Izy after alpha": (BASE + SHEAR + OPTION, IZY, True),
    "negative Izy": (BASE + ["-Izy", -IZY], -IZY, False),
    "negative Izy after alpha": (BASE + SHEAR + ["-Izy", -IZY], -IZY, True),
    "Izy close to the limit": (BASE + SHEAR + ["-Izy", 0.99 * LIMIT], 0.99 * LIMIT, True),
    "Izy = 0": (BASE + SHEAR + ["-Izy", 0.0], 0.0, True),
    "Ixy": (BASE + ["-Ixy", IZY], IZY, False),
    "Ixy after alpha": (BASE + SHEAR + ["-Ixy", IZY], IZY, True),
}
REJECTED = {
    "no value": BASE + ["-Izy"],
    "no value after alpha": BASE + SHEAR + ["-Izy"],
    "value is not a number": BASE + ["-Izy", "alphaY"],
    "given twice": BASE + SHEAR + OPTION + OPTION,
    "Izy before alpha": BASE + OPTION + SHEAR,
    "Ixy before alpha": BASE + ["-Ixy", IZY] + SHEAR,
    "J is missing": BASE[:6] + OPTION,
    "Izy after the tag": BASE[:1] + OPTION + BASE[1:],
    "Izy after the tag, shear": BASE[:1] + OPTION + BASE[1:] + SHEAR,
    "Izy before J": BASE[:6] + OPTION + BASE[6:],
    "Izy between alphas": BASE + SHEAR[:1] + OPTION + SHEAR[1:],
    "only alphaY": BASE + SHEAR[:1],
    "only alphaY, then Izy": BASE + SHEAR[:1] + OPTION,
    "Izy, then only alphaY": BASE + OPTION + SHEAR[:1],
    "unknown option": BASE + ["-Iyz", IZY],
    "unknown option after alpha": BASE + SHEAR + ["-Iyz", IZY],
    "third number after J": BASE + SHEAR + [ALPHA_Y],
    "number after Izy": BASE + SHEAR + OPTION + [ALPHA_Y],
    "empty string after J": BASE + [""],
    "empty string after alpha": BASE + SHEAR + [""],
    "empty string after Izy": BASE + SHEAR + OPTION + [""],
}
BASE_2D = [1, E, A, IZ]
REJECTED_2D = {
    "Iz is missing": BASE_2D[:3],
    "G without alphaY": BASE_2D + [G],
    "number after alphaY": BASE_2D + [G, ALPHA_Y, ALPHA_Z],
    "3D input": BASE,
    "3D input, shear": BASE + SHEAR,
    "Izy": BASE_2D + OPTION,
    "Izy after alphaY": BASE_2D + [G, ALPHA_Y] + OPTION,
    "empty string after alphaY": BASE_2D + [G, ALPHA_Y, ""],
}
# the section is defined, its constructor reports the bending stiffness
MESSAGE = "bending stiffness is not positive definite"
EQUAL = [1, E, A, 1.0, 1.0, G, J]
NEGATIVE = [1, E, A, -IZ, -IY, G, J]
REPORTED = {
    "Izy above the limit": BASE + ["-Izy", 1.01 * LIMIT],
    "Izy above the limit, shear": BASE + SHEAR + ["-Izy", 1.01 * LIMIT],
    "Izy below the negative limit": BASE + ["-Izy", -1.01 * LIMIT],
    "Izy below the negative limit, shear": BASE + SHEAR + ["-Izy", -1.01 * LIMIT],
    "Izy at the limit": EQUAL + ["-Izy", 1.0],
    "Izy at the limit, shear": EQUAL + SHEAR + ["-Izy", 1.0],
    "Izy at the negative limit": EQUAL + ["-Izy", -1.0],
    "Izy at the negative limit, shear": EQUAL + SHEAR + ["-Izy", -1.0],
    "negative Iz and Iy": NEGATIVE + OPTION,
    "negative Iz and Iy, shear": NEGATIVE + SHEAR + OPTION,
}


def expected(izy, shear, load):
    c = P * L**3 / (3.0 * E * (IZ * IY - izy**2))
    if load == "y":
        return c * IY + (P * L / (ALPHA_Y * G * A) if shear else 0.0), c * izy
    return c * izy, c * IZ + (P * L / (ALPHA_Z * G * A) if shear else 0.0)


def analyze():
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0


@pytest.mark.parametrize("load", LOADS)
@pytest.mark.parametrize("case", ACCEPTED)
def test_cantilever(case, load):
    args, izy, shear = ACCEPTED[case]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.section("Elastic", *args)
    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
    ops.beamIntegration("Lobatto", 1, 1, 3)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, *LOADS[load], 0.0, 0.0, 0.0)
    analyze()
    uy, uz = expected(izy, shear, load)
    assert ops.nodeDisp(2, 2) == pytest.approx(uy, rel=1e-9, abs=1e-12)
    assert ops.nodeDisp(2, 3) == pytest.approx(uz, rel=1e-9, abs=1e-12)
    ops.wipe()


@pytest.mark.parametrize("case", REJECTED)
def test_wrong_input_is_rejected(case):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    with pytest.raises(Exception):
        ops.section("Elastic", *REJECTED[case])
    ops.wipe()


@pytest.mark.parametrize("case", REJECTED_2D)
def test_wrong_input_is_rejected_2d(case):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    with pytest.raises(Exception):
        ops.section("Elastic", *REJECTED_2D[case])
    ops.wipe()


def messages(args, capfd):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    capfd.readouterr()
    ops.section("Elastic", *args)
    err = capfd.readouterr().err
    ops.wipe()
    return err


@pytest.mark.parametrize("case", REPORTED)
def test_constructor_reports_bending_stiffness(case, capfd):
    err = messages(REPORTED[case], capfd)
    name = "ElasticShearSection3d" if case.endswith("shear") else "ElasticSection3d"
    assert MESSAGE in err and f"{name}::{name}" in err


@pytest.mark.parametrize("case", ACCEPTED)
def test_no_message_for_admissible_input(case, capfd):
    assert MESSAGE not in messages(ACCEPTED[case][0], capfd)


def test_no_message_without_izy(capfd):
    assert MESSAGE not in messages(NEGATIVE, capfd)


@pytest.mark.parametrize("shear", [False, True])
def test_2d(shear):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.section("Elastic", *BASE_2D, *([G, ALPHA_Y] if shear else []))
    ops.geomTransf("Linear", 1)
    ops.beamIntegration("Lobatto", 1, 1, 3)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, P, 0.0)
    analyze()
    uy = P * L**3 / (3.0 * E * IZ) + (P * L / (ALPHA_Y * G * A) if shear else 0.0)
    assert ops.nodeDisp(2, 2) == pytest.approx(uy, rel=1e-9)
    ops.wipe()


def tcl(args):
    return "section Elastic " + " ".join("{}" if a == "" else str(a) for a in args)


@pytest.mark.skipif(not EXECUTABLE, reason="set OPENSEES_TCL to test the Tcl executable")
def test_tcl(tmp_path):
    solutions = []
    lines = []
    for args, izy, shear in ACCEPTED.values():
        for load, (py, pz) in LOADS.items():
            solutions.append(expected(izy, shear, load))
            lines += [
                "wipe", "model basic -ndm 3 -ndf 6",
                "node 1 0.0 0.0 0.0", f"node 2 {L} 0.0 0.0", "fix 1 1 1 1 1 1 1",
                tcl(args),
                "geomTransf Linear 1 0.0 0.0 1.0",
                "element forceBeamColumn 1 1 2 3 1 1",
                f"pattern Plain 1 Linear {{load 2 0.0 {py} {pz} 0.0 0.0 0.0}}",
                "constraints Plain", "numberer Plain", "system FullGeneral", "algorithm Linear",
                "integrator LoadControl 1.0", "analysis Static", "analyze 1",
                'puts "RESULT [nodeDisp 2 2] [nodeDisp 2 3]"',
            ]
    for word, model, cases in (("REJECTED", "-ndm 3 -ndf 6", REJECTED),
                               ("REJECTED", "-ndm 2 -ndf 3", REJECTED_2D),
                               ("REPORTED", "-ndm 3 -ndf 6", REPORTED)):
        for args in cases.values():
            lines += ["wipe", f"model basic {model}", f'puts "{word} [catch {{{tcl(args)}}}]"']
    script = tmp_path / "izy.tcl"
    script.write_text("\n".join(lines) + "\nexit\n")
    run = subprocess.run([EXECUTABLE, str(script)], capture_output=True, text=True, timeout=60)
    output = (run.stdout + run.stderr).splitlines()
    results = [line.split()[1:] for line in output if line.startswith("RESULT")]
    assert len(results) == len(solutions), "\n".join(output[-20:])
    for result, solution in zip(results, solutions):
        assert [float(u) for u in result] == pytest.approx(solution, rel=1e-4, abs=1e-12)
    rejected = [line for line in output if line.startswith("REJECTED")]
    assert rejected == ["REJECTED 1"] * (len(REJECTED) + len(REJECTED_2D))
    reported = [line for line in output if line.startswith("REPORTED")]
    assert reported == ["REPORTED 0"] * len(REPORTED)
    assert sum(MESSAGE in line for line in output) == len(REPORTED)
