"""
verify.py - helpers for the verification scripts (same functions as verify.tcl)

    isclose(a, b, rel_tol, abs_tol)
        math.isclose
    assert_close(actual, expected, label, rel_tol=1e-6, abs_tol=1e-10)
        compares a single value or a list of values; a failure is recorded
        (and printed by report) but does not stop the script
    report(name)
        prints PASSED or FAILED, appends "PASSED : name" or "FAILED : name" to
        results.out, clears the recorded failures, and returns True or False
"""

from math import isclose

_failures = []


def assert_close(actual, expected, label="", rel_tol=1e-6, abs_tol=1e-10):
    a = list(actual) if isinstance(actual, (list, tuple)) else [actual]
    e = list(expected) if isinstance(expected, (list, tuple)) else [expected]
    if len(a) != len(e):
        _failures.append(f"{label}: {len(a)} values, expected {len(e)}")
        return
    for i, (x, y) in enumerate(zip(a, e)):
        if not isclose(x, y, rel_tol=rel_tol, abs_tol=abs_tol):
            where = f"{label}[{i}]" if len(e) > 1 else label
            _failures.append(f"{where}: {x} != {y}")


def report(name):
    ok = not _failures
    for f in _failures:
        print(f"  failed {f}")
    status = "PASSED" if ok else "FAILED"
    print(f"\n{status} Verification Test {name}\n")
    with open("results.out", "a") as fh:
        fh.write(f"{status} : {name}\n")
    _failures.clear()
    return ok
