"""Input of the elastic sections: product of inertia and shear shape factors.

-Izy is the last argument, after the required ones (tag, E, A, Iz, Iy, G, J) and after
alphaY and alphaZ if they are given. Any other position is an error. alphaY without
alphaZ is an error; it was ignored, and the section had no shear flexibility. The same
holds for G without alphaY in 2D. The constructors report Izy^2 >= Iz Iy, for which the
bending stiffness is not positive definite.

Cantilever with a tip load P in y. With D = Iz Iy - Izy^2 and one shear stiffness
alpha G A for both directions:

   uy = P L^3/(3E) Iy/D + P L/(alpha G A),   |uz| = P L^3/(3E) |Izy|/D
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
ALPHA = 0.8
LIMIT = (IZ * IY) ** 0.5
L, P = 3.0, 10.0

BASE = [1, E, A, IZ, IY, G, J]
SHEAR = [ALPHA, ALPHA]
OPTION = ["-Izy", IZY]

# arguments, product of inertia, shear flexibility
ACCEPTED = {
    "no Izy": (BASE, 0.0, False),
    "no Izy, shear": (BASE + SHEAR, 0.0, True),
    "Izy": (BASE + OPTION, IZY, False),
    "Izy after alpha": (BASE + SHEAR + OPTION, IZY, True),
    "negative Izy": (BASE + SHEAR + ["-Izy", -IZY], -IZY, True),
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
    "Izy between alphas": BASE + [ALPHA] + OPTION + [ALPHA],
    "only alphaY": BASE + [ALPHA],
    "only alphaY, then Izy": BASE + [ALPHA] + OPTION,
    "Izy, then only alphaY": BASE + OPTION + [ALPHA],
    "unknown option": BASE + ["-Iyz", IZY],
    "unknown option after alpha": BASE + SHEAR + ["-Iyz", IZY],
    "third number after J": BASE + SHEAR + [ALPHA],
    "number after Izy": BASE + SHEAR + OPTION + [ALPHA],
}
# the section is defined, its constructor reports the bending stiffness
MESSAGE = "bending stiffness is not positive definite"
EQUAL = [1, E, A, 1.0e-4, 1.0e-4, G, J]
REPORTED = {
    "Izy above the limit": BASE + ["-Izy", 1.01 * LIMIT],
    "Izy above the limit, shear": BASE + SHEAR + ["-Izy", 1.01 * LIMIT],
    "Izy below the negative limit": BASE + ["-Izy", -1.01 * LIMIT],
    "Izy below the negative limit, shear": BASE + SHEAR + ["-Izy", -1.01 * LIMIT],
    "Izy at the limit": EQUAL + ["-Izy", 1.0e-4],
    "Izy at the limit, shear": EQUAL + SHEAR + ["-Izy", 1.0e-4],
}


def expected(izy, shear):
    det = IZ * IY - izy**2
    bending = P * L**3 / (3.0 * E)
    uy = bending * IY / det + (P * L / (ALPHA * G * A) if shear else 0.0)
    return uy, bending * abs(izy) / det


@pytest.mark.parametrize("case", ACCEPTED)
def test_position_of_izy(case):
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
    ops.load(2, 0.0, P, 0.0, 0.0, 0.0, 0.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    uy, uz = expected(izy, shear)
    assert ops.nodeDisp(2, 2) == pytest.approx(uy, rel=1e-9)
    assert abs(ops.nodeDisp(2, 3)) == pytest.approx(uz, rel=1e-9, abs=1e-12)
    ops.wipe()


@pytest.mark.parametrize("case", REJECTED)
def test_wrong_input_is_rejected(case):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    with pytest.raises(Exception):
        ops.section("Elastic", *REJECTED[case])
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
def test_constructor_reports_indefinite_bending_stiffness(case, capfd):
    err = messages(REPORTED[case], capfd)
    name = "ElasticShearSection3d" if len(REPORTED[case]) == 11 else "ElasticSection3d"
    assert MESSAGE in err and f"{name}::{name}" in err


@pytest.mark.parametrize("case", ACCEPTED)
def test_no_message_for_admissible_input(case, capfd):
    assert MESSAGE not in messages(ACCEPTED[case][0], capfd)


@pytest.mark.parametrize("shear", [False, True])
def test_2d(shear):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.section("Elastic", 1, E, A, IZ, *([G, ALPHA] if shear else []))
    ops.geomTransf("Linear", 1)
    ops.beamIntegration("Lobatto", 1, 1, 3)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, P, 0.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    uy = P * L**3 / (3.0 * E * IZ) + (P * L / (ALPHA * G * A) if shear else 0.0)
    assert ops.nodeDisp(2, 2) == pytest.approx(uy, rel=1e-9)
    ops.wipe()


def test_2d_shear_modulus_without_alpha_is_rejected():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    with pytest.raises(Exception):
        ops.section("Elastic", 1, E, A, IZ, G)
    ops.wipe()


@pytest.mark.skipif(not EXECUTABLE, reason="set OPENSEES_TCL to test the Tcl executable")
def test_tcl(tmp_path):
    lines = ["model basic -ndm 3 -ndf 6"]
    for name, (args, _, _) in ACCEPTED.items():
        lines += [
            "wipe", "model basic -ndm 3 -ndf 6",
            "node 1 0.0 0.0 0.0", f"node 2 {L} 0.0 0.0", "fix 1 1 1 1 1 1 1",
            "section Elastic " + " ".join(map(str, args)),
            "geomTransf Linear 1 0.0 0.0 1.0",
            "element forceBeamColumn 1 1 2 3 1 1",
            f"pattern Plain 1 Linear {{load 2 0.0 {P} 0.0 0.0 0.0 0.0}}",
            "constraints Plain", "numberer Plain", "system FullGeneral", "algorithm Linear",
            "integrator LoadControl 1.0", "analysis Static", "analyze 1",
            'puts "RESULT [nodeDisp 2 2] [nodeDisp 2 3]"',
        ]
    for args in REJECTED.values():
        lines += ["wipe", "model basic -ndm 3 -ndf 6",
                  f'puts "REJECTED [catch {{section Elastic {" ".join(map(str, args))}}}]"']
    for args in REPORTED.values():
        lines += ["wipe", "model basic -ndm 3 -ndf 6",
                  f'puts "REPORTED [catch {{section Elastic {" ".join(map(str, args))}}}]"']
    lines += ["wipe", "model basic -ndm 2 -ndf 3",
              f'puts "REJECTED [catch {{section Elastic 1 {E} {A} {IZ} {G}}}]"']
    script = tmp_path / "izy.tcl"
    script.write_text("\n".join(lines) + "\nexit\n")
    run = subprocess.run([EXECUTABLE, str(script)], capture_output=True, text=True, timeout=60)
    output = (run.stdout + run.stderr).splitlines()
    results = [line.split()[1:] for line in output if line.startswith("RESULT")]
    assert len(results) == len(ACCEPTED), "\n".join(output[-20:])
    for (uy, uz), (_, izy, shear) in zip(results, ACCEPTED.values()):
        expected_uy, expected_uz = expected(izy, shear)
        assert float(uy) == pytest.approx(expected_uy, rel=1e-4)
        assert abs(float(uz)) == pytest.approx(expected_uz, rel=1e-4, abs=1e-12)
    assert [line for line in output if line.startswith("REJECTED")] == ["REJECTED 1"] * (len(REJECTED) + 1)
    assert [line for line in output if line.startswith("REPORTED")] == ["REPORTED 0"] * len(REPORTED)
    assert sum(MESSAGE in line for line in output) == len(REPORTED)
