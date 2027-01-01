"""The -useLast option of the Path time series.

After the last point the load factor is zero, or the last value of the path if
-useLast is given. The option used to be ignored when the times of the points
were given, with -time and -values or with -fileTime and -filePath.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

TIMES = [0.0, 1.0, 2.0]
VALUES = [0.0, 3.0, 5.0]


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def _write(path, numbers):
    path.write_text("\n".join(str(x) for x in numbers) + "\n")
    return str(path)


def _series_args(form, tmp_path):
    if form == "dt-values":
        return ["-dt", 1.0, "-values", *VALUES]
    if form == "dt-filePath":
        return ["-dt", 1.0, "-filePath", _write(tmp_path / "values.txt", VALUES)]
    if form == "time-values":
        return ["-time", *TIMES, "-values", *VALUES]
    return [
        "-fileTime", _write(tmp_path / "times.txt", TIMES),
        "-filePath", _write(tmp_path / "values.txt", VALUES),
    ]


def _displacements(series_args):
    """Displacement of a spring with k = 1 under a unit load, which is the load
    factor, at times 0.6, 1.2, ..., 3.6 (the last point is at 2)."""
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
    ops.integrator("LoadControl", 0.6)
    ops.algorithm("Linear")
    ops.analysis("Static")

    result = []
    for _ in range(6):
        assert ops.analyze(1) == 0
        result.append(ops.nodeDisp(2, 1))
    return result


@pytest.mark.parametrize("factor", [1.0, -2.0])
@pytest.mark.parametrize("use_last", [False, True])
@pytest.mark.parametrize(
    "form", ["dt-values", "dt-filePath", "time-values", "fileTime-filePath"]
)
def test_factor_after_the_last_point(form, use_last, factor, tmp_path):
    args = _series_args(form, tmp_path) + ["-factor", factor]
    if use_last:
        args.append("-useLast")

    end = 5.0 if use_last else 0.0
    expected = [1.8, 3.4, 4.6, end, end, end]

    assert _displacements(args) == pytest.approx([factor * x for x in expected])
