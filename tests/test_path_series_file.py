"""A Path time series that reads times and values from one file (-file).

Each line of the file is a time and a value. The vectors used to have half the
needed size, and reading the file wrote past their end, which crashed the
interpreter.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def _displacements(series_args, step, num_steps):
    """Displacement of a spring with k = 1 under a unit load, which is the load
    factor, at times step, 2*step, ..."""
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0)
    ops.fix(1, 1)
    ops.uniaxialMaterial("Elastic", 1, 1.0)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)

    ops.timeSeries("Path", 1, *series_args)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)

    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.integrator("LoadControl", step)
    ops.algorithm("Linear")
    ops.analysis("Static")

    result = []
    for _ in range(num_steps):
        assert ops.analyze(1) == 0
        result.append(ops.nodeDisp(2, 1))
    return result


# an even and an odd number of points, and a file of a realistic length
@pytest.mark.parametrize("num_points", [2, 3, 4, 5, 1000])
def test_all_points_are_read(num_points, tmp_path):
    path = tmp_path / "series.txt"
    path.write_text("".join(f"{i} {i * i + 1}\n" for i in range(num_points)))

    # the middle of each interval, and one time after the last point
    num_steps = 2 * num_points
    factors = _displacements(["-file", str(path)], 0.5, num_steps)

    expected = [(i * i + 1 + (i + 1) ** 2 + 1) / 2 for i in range(num_points - 1)]
    assert factors[0 : 2 * (num_points - 1) : 2] == pytest.approx(expected)
    assert factors[-1] == 0.0


def test_factor_and_use_last(tmp_path):
    path = tmp_path / "series.txt"
    path.write_text("0 0\n1 3\n2 5\n")

    args = ["-file", str(path), "-factor", -2.0, "-useLast"]
    assert _displacements(args, 0.6, 5) == pytest.approx([-3.6, -6.8, -9.2, -10.0, -10.0])


def test_last_number_without_a_pair_is_ignored(tmp_path):
    path = tmp_path / "series.txt"
    path.write_text("0 0\n1 3\n2 5\n3\n")

    factors = _displacements(["-file", str(path)], 0.6, 5)
    assert factors == pytest.approx([1.8, 3.4, 4.6, 0.0, 0.0])
