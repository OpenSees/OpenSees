"""Concrete04 with the cyclic rules of Martinez-Rueda and Elnashai ('-cyclic', 'MartinezRueda').

J.E. Martinez-Rueda and A.S. Elnashai, "Confined concrete model under cyclic load",
Materials and Structures 30 (1997) 139-147. Equation numbers are those of the paper.

The class Paper below is written from the equations, independently of the C++ code: it
builds the curve that the material follows after each reversal. Its strains and
stresses are positive in compression.

Run as a script, the file restores a saved model (used by the save and restore test).
"""
import csv
import json
import math
import os
import random
import struct
import subprocess
import sys
from statistics import NormalDist

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

RULE = ("-cyclic", "MartinezRueda")

# fcc, ecc, ecu, Ec, ft
UNCONFINED = (30.0, 0.002, 0.010, 27386.0, 2.2)
CONFINED = (39.0, 0.005, 0.040, 27386.0, 2.2)
HIGH_STRENGTH = (60.0, 0.0025, 0.0075, 38730.0, 3.5)
STRONGLY_CONFINED = (60.0, 0.012, 0.080, 27386.0, 2.2)
# Ec close to fcc/ecc: a steep curve after the peak, the only case that needs the limit of
# the line from eun to ere by the envelope
STEEP = (60.0, 0.0025, 0.0075, 24500.0, 3.5)
CONCRETES = [UNCONFINED, CONFINED, HIGH_STRENGTH, STRONGLY_CONFINED, STEEP]


@pytest.fixture(autouse=True)
def _wipe():
    ops.wipe()
    yield
    ops.wipe()


def material(c, etu=0.0, beta=0.1, options=RULE, tag=1):
    fc, ec, ecu, Ec, ft = c
    ops.uniaxialMaterial("Concrete04", tag, -fc, -ec, -ecu, Ec, ft, etu, beta, *options)
    ops.testUniaxialMaterial(tag)


def point(strain):
    """Commit a strain and return the stress"""
    ops.setStrain(strain)
    return ops.getStress()


def line(a, b, n):
    return [a + (b - a) * i / n for i in range(1, n + 1)]


def history(targets, n=40, start=0.0):
    out = []
    for t in targets:
        out += line(start, t, n)
        start = t
    return out


def white_noise(seed, amplitude, mean=0.0, steps=25, pulses=200, ramp=50):
    """Strain history of https://openseesdigital.com/white-noise/uniaxial/ (M. H. Scott): normally distributed
    pulses with a trapezoidal envelope, the largest pulse equal to the amplitude. The mean strain is optional"""
    rng = random.Random(seed)
    x = [NormalDist().inv_cdf(rng.random()) * min(1.0, i / ramp, (pulses - i) / ramp) for i in range(1, pulses + 1)]
    top = max(abs(v) for v in x)
    return history([amplitude * v / top + mean * min(1.0, i / ramp) for i, v in enumerate(x, 1)], steps)


# ---------------------------------------------------------------------------
# Reference
# ---------------------------------------------------------------------------
class Paper:
    def __init__(self, c, etu=0.0, beta=0.1):
        self.fc, self.ec, self.ecu, self.Ec, self.ft = c
        self.etu, self.beta = etu, beta
        self.r = self.Ec / (self.Ec - self.fc / self.ec)
        a, b = 0.0, self.ec
        while b - a > 1e-17:
            m = (a + b) / 2
            if m in (a, b):
                break
            a, b = (m, b) if self.env(m) < 0.35 * self.fc else (a, m)
        self.e35 = b
        self.e = 0.0                # current strain
        self.eun = 0.0              # largest strain
        self.wmax = 0.0             # largest crack strain from epl
        self.crushed = False
        self.loading = self.env     # curve for a larger strain
        self.end = 0.0              # strain at which 'loading' joins the envelope
        self.stress_at_eun = 0.0
        self.unloading = None

    def env(self, e, s=1.0):
        x = e / (s * self.ec)
        return s * self.fc * x * self.r / (self.r - 1 + x ** self.r)

    def mander(self, e):
        a = max(self.ec / (self.ec + e), 0.09 * e / self.ec)
        ea = a * math.sqrt(e * self.ec)
        f = self.env(e)
        return e - (e + ea) * f / (f + self.Ec * ea)

    def epl(self, e):
        if e == 0:
            return 0.0
        low = min(e, self.e35)
        low -= self.env(low) / self.Ec                              # (29)
        if e <= self.e35:
            return low
        ecr = 2.5 * self.ec
        if e <= ecr:
            return max(low, self.mander(e))                         # (30)
        # line through the focal point and (e, env(e)), eqs. (31) to (33)
        fcr, pcr = self.env(ecr), self.mander(ecr)
        ef = -fcr * pcr / (self.Ec * (ecr - pcr) - fcr)
        ff = self.Ec * ef
        return e - self.env(e) * (e - ef) / (self.env(e) - ff)

    def tension(self, w):
        k = 1 - self.epl(self.eun) / self.ec                        # (25)
        et = self.ft / self.Ec
        if k <= 0 or self.ft == 0:
            return 0.0

        def backbone(v):
            if v <= et:
                return self.Ec * v
            if v <= self.etu:
                return self.ft * self.beta ** ((v - et) / (self.etu - et))
            return 0.0
        m = max(w, self.wmax)
        return -k * backbone(m) * (w / m if m > 0 else 0.0)

    def go(self, e):
        """Move to the strain e and return the stress"""
        if self.crushed:
            return 0.0
        pl = self.epl(self.eun)
        if e < self.e:                                              # unloading
            if self.unloading is None:
                eu, fu = self.e, self.f
                self.unloading = lambda s: fu * ((s - pl) / (eu - pl)) ** 2   # (35)
            f = self.unloading(e) if e > pl else self.tension(pl - e)
            if e <= pl:
                self.wmax = max(self.wmax, pl - e)
        elif e == self.e:
            f = self.f
        elif e <= pl:                                               # tension, crack closes
            f = self.tension(pl - e)
        else:                                                       # compression
            if self.unloading is not None or self.e < pl or (self.e == pl and pl > 0):
                self.reload(max(self.e, pl), self.f if self.e > pl else 0.0, pl)
            self.unloading = None
            if e > self.ecu:
                self.crushed = True
                f = 0.0
            else:
                f = self.env(e) if e >= self.end else min(self.loading(e), self.env(e))
                if e > self.eun:
                    self.eun = e
                    self.stress_at_eun = f
        self.e, self.f = e, f
        return f

    f = 0.0

    def reload(self, ero, fro, pl):
        eun = self.eun
        if eun <= ero:              # no compression yet, or no stress left on a steep envelope
            return
        share = ((eun - ero) / (eun - pl)) ** 2
        loss = (self.env(eun) - self.env(eun, 0.9)) * share         # (36) to (39)
        fnew = min(self.stress_at_eun, self.env(eun) - loss)
        full = (eun + (0.00273 + 1.2651 * eun / self.ec) * self.ec) / 2     # (40) to (43)
        end = max(self.end, eun, eun + (full - eun) * share)
        fre = self.env(end)

        def curve(s):
            if s <= eun:
                return fro + (fnew - fro) * (s - ero) / (eun - ero)
            return fnew + (fre - fnew) * (s - eun) / (end - eun)
        self.loading, self.end, self.stress_at_eun = curve, end, fnew


def compare(c, strains, **tension):
    """Strains positive in compression"""
    material(c, **tension)
    ref = Paper(c, **tension)
    for i, e in enumerate(strains):
        assert -point(-e) == pytest.approx(ref.go(e), rel=1e-9, abs=1e-9 * c[0]), (i, e)


# ---------------------------------------------------------------------------
# Response
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("c", CONCRETES)
def test_monotonic_response_is_the_envelope(c):
    fc, ec, ecu, Ec, ft = c
    ref = Paper(c)
    material(c)
    for e in line(0.0, ecu, 300):
        assert -point(-e) == pytest.approx(ref.env(e), rel=1e-12)
    assert point(-1.0001 * ecu) == 0.0


@pytest.mark.parametrize("c", CONCRETES)
def test_full_cycles_in_all_strain_ranges(c):
    """Complete unloading and reloading to 1.6 times the last strain, from 0.05*ecc to ecu"""
    fc, ec, ecu, Ec, ft = c
    targets, e = [], 0.05 * ec
    while e < 0.95 * ecu:
        targets += [e, 0.0]
        e *= 1.6
    compare(c, history(targets))


def test_values_by_hand():
    """One cycle from the peak of the unconfined concrete, computed with a calculator"""
    fc, ec, Ec = 30.0, 0.002, 30000.0            # r = 2
    ops.uniaxialMaterial("Concrete04", 1, -fc, -ec, -0.01, Ec, *RULE)
    ops.testUniaxialMaterial(1)
    assert point(-ec) == pytest.approx(-30.0, rel=1e-12)
    # a = 0.5, ea = 0.001, epl = 0.002 - 0.003*30/(30 + 30) = 0.0005
    assert point(-0.00125) == pytest.approx(-30.0 * 0.25, rel=1e-12)
    assert point(-0.0005) == pytest.approx(0.0, abs=1e-12)
    # x = 1/0.9: fnew = 27*2x/(1 + x^2) = 26.850828729...
    fnew = 27.0 * 2.0 / 0.9 / (1.0 + 1.0 / 0.81)
    assert point(-0.00125) == pytest.approx(-fnew / 2, rel=1e-12)
    assert point(-0.002) == pytest.approx(-fnew, rel=1e-12)
    # returns to the envelope at (0.002 + (0.00273 + 1.2651)*0.002)/2 = 0.00226783
    xre = 0.00226783 / 0.002
    fre = 30.0 * 2.0 * xre / (1.0 + xre * xre)
    assert point(-(0.002 + 0.00226783) / 2) == pytest.approx(-(fnew + fre) / 2, rel=1e-12)
    assert point(-0.003) == pytest.approx(-30.0 * 3.0 / 3.25, rel=1e-12)


def test_stiffness_degrades_at_all_strains_as_in_figures_4_and_5():
    """Secant stiffness of unloading (45) and reloading (44): no increase at large strains, which is the
    purpose of the model. The values are read by eye from the solid lines, hence the tolerance."""
    fc, ec, Ec = 30.0, 0.002, 27386.0
    ref = Paper((fc, ec, 1.0, Ec, 0.0))
    unloading, reloading = {}, {}
    for x in (0.1, 0.5, 1, 2, 2.5, 3, 4, 6, 8, 10):
        ops.wipe()
        material((fc, ec, 1.0, Ec, 0.0))
        epl = ref.epl(x * ec)
        unloading[x] = -point(-x * ec) / (x * ec - epl) / Ec
        assert point(-epl) == pytest.approx(0.0, abs=1e-9)
        reloading[x] = -point(-x * ec) / (x * ec - epl) / Ec
    for k in (unloading, reloading):
        v = list(k.values())
        assert all(a > b > 0.0 for a, b in zip(v, v[1:]))
    assert [unloading[x] for x in (2, 4, 6, 10)] == pytest.approx([0.35, 0.14, 0.08, 0.04], abs=0.02)
    assert [reloading[x] for x in (2, 4, 6, 10)] == pytest.approx([0.29, 0.11, 0.07, 0.03], abs=0.02)


@pytest.mark.parametrize("etu,beta", [(0.0, 0.1), (0.001, 0.1), (0.0004, 0.5)])
@pytest.mark.parametrize("c", CONCRETES)
def test_random_histories_follow_the_reference(c, etu, beta):
    rng = random.Random(7)
    for size in (0.1, 0.5, 2.0):
        ops.wipe()
        e, strains = 0.0, []
        for i in range(1500):
            drift = i / 1500 * min(4.0, 0.9 * c[2] / c[1]) * c[1]
            e = min(c[2], max(-0.002, 0.7 * e + 0.3 * drift * rng.random() + rng.gauss(0, size * 0.2 * c[1])))
            strains.append(e)
        compare(c, strains, etu=etu, beta=beta)


@pytest.mark.parametrize("c", CONCRETES)
def test_inelastic_strain_is_continuous_and_does_not_decrease(c):
    """epl is read from the parabola: f/k = (e - epl)/2 just below the reversal"""
    fc, ec, ecu, Ec, ft = c
    ref, last = Paper(c), 0.0
    fine = [ref.e35 * (1 - 1e-7), ref.e35 * (1 + 1e-7), 2.5 * ec * (1 - 1e-7), 2.5 * ec * (1 + 1e-7)]
    for eun in sorted([x for x in fine if x < ecu] + line(0.0, ecu, 200)):
        if ref.env(eun) < 1e-6 * fc:
            break                   # epl cannot be read from a stress of zero
        ops.wipe()
        material(c)
        point(-eun)
        e = eun * (1 - 1e-6)
        ops.setTrialStrain(-e)
        epl = e - 2 * -ops.getStress() / ops.getTangent()
        assert epl == pytest.approx(ref.epl(eun), abs=1e-9 * ec)
        assert last - 1e-9 * ec <= epl < eun
        if fine[0] == eun or fine[2] == eun:
            before = epl
        elif fine[1] == eun or fine[3] == eun:
            assert epl == pytest.approx(before, abs=1e-5 * ec)
        last = epl


# ---------------------------------------------------------------------------
# Tension
# ---------------------------------------------------------------------------
def test_tension_is_brittle_as_in_the_paper():
    fc, ec, ecu, Ec, ft = CONFINED
    et = ft / Ec
    material(CONFINED)
    assert point(0.999 * et) == pytest.approx(0.999 * ft, rel=1e-12)
    assert ops.getTangent() == pytest.approx(Ec)
    assert point(-0.1 * et) < 0.0
    assert point(1.001 * et) == 0.0
    for e in (0.5 * et, 0.0, 0.9 * et, 3 * et):
        assert point(e) == 0.0
    # the crack stays after compression, and compression is not affected
    ref = Paper(CONFINED)
    assert -point(-ec) == pytest.approx(ref.env(ec), rel=1e-12)
    for e in line(-ref.epl(ec) + 1e-9, 0.001, 20):
        assert point(e) == 0.0


@pytest.mark.parametrize("eun", [0.3, 0.8, 1.5, 2.5])
def test_tension_starts_at_the_inelastic_strain(eun):
    """Eqs. (25) to (28): reduced strength and stiffness, same cracking strain"""
    fc, ec, ecu, Ec, ft = CONFINED
    ref = Paper(CONFINED)
    epl = ref.epl(eun * ec)
    k = max(0.0, 1 - epl / ec)
    et = ft / Ec
    material(CONFINED)
    point(-eun * ec)
    assert point(-epl) == pytest.approx(0.0, abs=1e-9)
    assert point(-epl + 0.99 * et) == pytest.approx(0.99 * k * ft, rel=1e-9, abs=1e-9)
    assert ops.getTangent() == pytest.approx(k * Ec, rel=1e-9)
    assert point(-epl + 1.01 * et) == 0.0


def test_softening_with_etu_and_beta():
    fc, ec, ecu, Ec, ft = CONFINED
    etu, beta, et = 0.001, 0.1, ft / Ec
    material(CONFINED, etu, beta)
    w = 0.5 * (et + etu)
    assert point(w) == pytest.approx(ft * math.sqrt(beta), rel=1e-12)
    assert point(0.5 * w) == pytest.approx(0.5 * ft * math.sqrt(beta), rel=1e-12)
    assert point(w) == pytest.approx(ft * math.sqrt(beta), rel=1e-12)
    assert point(etu * (1 - 1e-12)) == pytest.approx(beta * ft, rel=1e-6)
    assert point(1.0001 * etu) == 0.0
    assert point(0.5 * etu) == 0.0


def test_no_tension_without_ft():
    ops.uniaxialMaterial("Concrete04", 1, -30.0, -0.002, -0.01, 30000.0, *RULE)
    ops.testUniaxialMaterial(1)
    for e in history([0.001, -0.001, 0.001, -0.003, 0.001]):
        assert point(e) <= 0.0


# ---------------------------------------------------------------------------
# Robustness
# ---------------------------------------------------------------------------
def _random_strain(rng, c):
    return -rng.uniform(-0.3, min(3.5, c[2] / c[1])) * c[1]


@pytest.mark.parametrize("etu", [0.0, 0.001])
@pytest.mark.parametrize("c", CONCRETES)
def test_tangent_is_the_derivative(c, etu):
    rng = random.Random(3)
    material(c, etu)
    h, checked = 1e-6 * c[1], 0
    for _ in range(1500):
        point(_random_strain(rng, c))
        e = _random_strain(rng, c)
        s = []
        for x in (e - h, e + h, e):
            ops.setTrialStrain(x)
            s.append(ops.getStress())
        k = ops.getTangent()
        left, right = (s[2] - s[0]) / h, (s[1] - s[2]) / h
        if abs(left - right) < 1e-3 * c[3]:       # not at a kink
            checked += 1
            assert k == pytest.approx((left + right) / 2, abs=2e-3 * c[3])
    assert checked > 1450


@pytest.mark.parametrize("etu", [0.0, 0.001])
@pytest.mark.parametrize("c", CONCRETES)
def test_one_large_step_equals_many_small_steps(c, etu):
    rng = random.Random(5)
    targets = [_random_strain(rng, c) for _ in range(60)]
    results = []
    for n in (1, 37):
        ops.wipe()
        material(c, etu)
        s = [point(e) for e in history(targets, n)]
        results.append(s[n - 1::n])
    assert results[0] == pytest.approx(results[1], rel=1e-9, abs=1e-9 * c[0])


@pytest.mark.parametrize("c", CONCRETES)
def test_abandoned_trials_leave_no_trace(c):
    rng = random.Random(9)
    strains = [_random_strain(rng, c) for _ in range(400)]
    results = []
    for noise in (0, 4):
        ops.wipe()
        material(c, 0.001)
        s = []
        for e in strains:
            for _ in range(noise):
                ops.setTrialStrain(_random_strain(rng, c) * 1.5)
            s.append((point(e), ops.getTangent()))
        results.append(s)
    assert results[0] == results[1]


@pytest.mark.parametrize("amplitude", [0.15, 0.6, 1.0, 2.0, 2.9])
def test_round_off_does_not_change_cycles_of_constant_amplitude(amplitude):
    c = UNCONFINED
    base = history([amplitude * c[1], 0.0] * 5 + [amplitude * c[1], 0.7 * amplitude * c[1]] * 5, 25)
    rng = random.Random(1)
    results = []
    for d in (0.0, 1e-15, 1e-12):
        ops.wipe()
        material(c)
        results.append([point(-(e + rng.choice((-d, d)))) for e in base])
    assert results[1] == pytest.approx(results[0], abs=1e-6)
    assert results[2] == pytest.approx(results[0], abs=1e-4)


@pytest.mark.parametrize("c", CONCRETES)
def test_small_unloading_has_a_small_effect(c):
    """Reloading after an unloading of a tiny part of the strain follows the monotonic curve"""
    fc, ec, ecu, Ec, ft = c
    ref = Paper(c)
    material(c)
    for e in line(0.0, 0.95 * min(ecu, 3 * ec), 400):
        assert -point(-e) == pytest.approx(ref.env(e), abs=1e-3 * fc)
        point(-e * (1 - 1e-5))


class Loops:
    """Follows a path and checks it: stress within the envelope and the tensile strength, positive stiffness in
    reloading, and total work since the virgin state, which must never be negative. The work of a single loop can
    be negative while the material loses strength, see test_work_of_a_loop_with_loss_of_strength"""
    def __init__(self, c, etu=0.0, beta=0.1):
        self.c, self.ref = c, Paper(c)
        self.e = self.f = self.work = self.eun = 0.0
        self.tolerance = 2e-5 * c[0] * c[1]
        material(c, etu, beta)

    def go(self, strain, n=100):
        """Work of the way to a strain, positive in compression"""
        fc, reloading, start = self.c[0], strain <= self.eun * (1 + 1e-12), self.work
        for e in line(self.e, strain, n):
            f = -point(-e)
            assert math.isfinite(f)
            assert -self.c[4] * (1 + 1e-9) <= f <= self.ref.env(max(e, 0.0)) * (1 + 1e-9) + 1e-12
            if reloading and e > self.e and self.f > 0.0 and f > 1e-6 * fc:
                assert ops.getTangent() > 0.0
            self.work += 0.5 * (f + self.f) * (e - self.e)
            assert self.work >= -self.tolerance
            self.e, self.f = e, f
        self.eun = max(self.eun, strain)
        return self.work - start


# part of eun - epl that is unloaded; "crack" goes on into tension
UNLOADING = ["crack", 1.0, 0.75, 0.5, 0.1, 0.01]
SOFTENING = [(0.001, 0.1), (0.0004, 0.5)]   # etu, beta


@pytest.mark.parametrize("nested", [False, True])
@pytest.mark.parametrize("unloading", UNLOADING)
@pytest.mark.parametrize("c", CONCRETES)
def test_repeated_cycles_are_stable(c, unloading, nested):
    """Repeated and nested cycles at strains before and after the peak"""
    for x in (0.1, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0):
        ops.wipe()
        loops = Loops(c)
        eun = min(x * c[1], c[2])
        epl = loops.ref.epl(eun)
        low = -0.1 * c[1] if unloading == "crack" else eun - unloading * (eun - epl)
        loops.go(eun)
        cycles = []
        for _ in range(5):
            work = loops.go(low)
            if nested:
                middle = 0.5 * (low + eun)
                work += loops.go(middle) + loops.go(0.5 * (low + middle))
            cycles.append((work + loops.go(eun), loops.f))
        # the strength is lost once, then the loops are stable and dissipate energy
        assert cycles[4] == pytest.approx(cycles[3], rel=1e-6, abs=loops.tolerance)
        assert cycles[4][0] >= -1e-3 * loops.tolerance
        if unloading in ("crack", 1.0) and not nested:
            assert cycles[4][0] == pytest.approx(loops.f * (eun - epl) / 6.0, rel=1e-2, abs=loops.tolerance)


@pytest.mark.parametrize("etu,beta", [(0.0, 0.1), *SOFTENING])
@pytest.mark.parametrize("c", CONCRETES)
def test_random_loops_are_stable(c, etu, beta):
    """Random loops with a growing amplitude, up to three times the strain at the peak"""
    rng = random.Random(13)
    limit = min(c[2], 3.0 * c[1])
    loops = Loops(c, etu, beta)
    for i in range(300):
        eun = limit * (i + 1) / 300 * rng.uniform(0.5, 1.0)
        loops.go(eun, 40)
        loops.go(eun - rng.random() * (eun + 0.2 * c[1]), 60)
    assert loops.eun > 0.9 * limit


@pytest.mark.parametrize("c", CONCRETES)
def test_work_of_a_loop_with_loss_of_strength(c):
    """Complete unloading from the peak and reloading. The parabola returns fc*(ecc - epl)/3 and the line needs
    fnew*(ecc - epl)/2, so the work of the first loop is negative if the paper's fnew is less than 2/3*fc. That
    happens for STEEP, where Ec is only 2 % larger than fc/ecc: the stress drops from 60 to 13.2 MPa. The state of
    the material changes in this loop. The second loop is closed and its work is positive"""
    fc, ec = c[:2]
    loops = Loops(c)
    epl, fnew = loops.ref.epl(ec), loops.ref.env(ec, 0.9)
    loops.go(ec, 1000)
    first = loops.go(epl, 1000) + loops.go(ec, 1000)
    assert loops.f == pytest.approx(fnew, rel=1e-9)
    assert first == pytest.approx((fnew / 2 - fc / 3) * (ec - epl), abs=1e-5 * fc * ec)
    second = loops.go(epl, 1000) + loops.go(ec, 1000)
    assert loops.f == pytest.approx(fnew, rel=1e-9)
    assert second == pytest.approx(fnew * (ec - epl) / 6, abs=1e-5 * fc * ec) and second > 0.0
    if c is STEEP:
        assert fnew == pytest.approx(13.206, abs=1e-3)
        assert (first, second) == pytest.approx((-0.033262, 0.005464), abs=1e-6)
    else:
        assert fnew > 0.89 * fc and first > 0.0


def softening_work(c, w, etu, beta):
    """Area under the tension curve up to a strain w between ft/Ec and etu, without previous compression"""
    ft, et = c[4], c[4] / c[3]
    rate = math.log(1 / beta) / (etu - et)
    return ft * et / 2 + ft * (1 - math.exp(-rate * (w - et))) / rate


@pytest.mark.parametrize("etu,beta", SOFTENING)
@pytest.mark.parametrize("c", CONCRETES)
def test_work_of_exponential_softening(c, etu, beta):
    """Only the opening of the crack dissipates energy: unloading and reloading follow the same line"""
    loops, et = Loops(c, etu, beta), c[4] / c[3]
    tolerance = 1e-5 * softening_work(c, etu, etu, beta)
    loops.go(-et)
    loops.go(0.0)
    assert loops.work == pytest.approx(0.0, abs=tolerance)      # elastic before cracking
    loops.go(-et)
    for part in (0.3, 0.7, 1 - 1e-9):
        w = et + part * (etu - et)
        loops.go(-w, 1000)
        opened = loops.work
        assert opened == pytest.approx(softening_work(c, w, etu, beta), abs=tolerance)
        for low in (0.5 * w, 0.0):
            assert loops.go(-low) + loops.go(-w) == pytest.approx(0.0, abs=tolerance)
    # nothing is left after etu
    loops.go(-1.001 * etu, 1)
    final = loops.work
    for e in (0.0, -2 * etu, 0.0):
        assert loops.go(e) == 0.0
    assert final >= opened


@pytest.mark.parametrize("etu,beta", SOFTENING)
@pytest.mark.parametrize("x", [0.3, 1.0])
@pytest.mark.parametrize("c", CONCRETES)
def test_work_of_softening_after_compression(c, x, etu, beta):
    """Cycles between compression and an open crack. The crack dissipates energy once, reduced by eq. (25); then the
    work of a cycle is that of the loop in compression alone"""
    loops, et, eun = Loops(c, etu, beta), c[4] / c[3], x * c[1]
    epl = loops.ref.epl(eun)
    w = et + 0.5 * (etu - et)
    loops.go(eun, 1000)
    loops.go(epl, 1000)
    opened = loops.go(epl - et) + loops.go(epl - w, 1000)
    assert opened == pytest.approx((1 - epl / c[1]) * softening_work(c, w, etu, beta), rel=1e-5)
    cycles = []
    for _ in range(3):
        tension = loops.go(epl, 100)
        work = loops.go(eun, 1000) + loops.go(epl, 1000)
        tension += loops.go(epl - w, 100)
        assert tension == pytest.approx(0.0, abs=1e-5 * opened)
        cycles.append(work)
        assert work == pytest.approx(loops.ref.env(eun, 0.9) * (eun - epl) / 6, abs=1e-5 * c[0] * c[1])
    assert cycles[2] == pytest.approx(cycles[0], rel=1e-6) and cycles[2] > 0.0


def test_return_to_a_steep_envelope_does_not_exceed_it():
    fc, ec, ecu, Ec, ft = STEEP
    ref = Paper(STEEP)
    limited = 0
    for low in (0.0, 0.3, 0.6, 0.8):
        ops.wipe()
        material(STEEP)
        ref = Paper(STEEP)
        for e in history([1.1 * ec, low * ec, 1.5 * ec], 100):
            f = -point(-e)
            assert f == pytest.approx(ref.go(e), rel=1e-9, abs=1e-9 * fc)
            assert f <= ref.env(e) * (1 + 1e-9)
            limited += ec * 1.1 < e < ref.end and f == pytest.approx(ref.env(e), rel=1e-9)
    assert limited > 0


def test_modulus_close_to_the_secant_modulus():
    """The exponent of the envelope is then very large"""
    fc, ec = 60.0, 0.005
    material((fc, ec, 0.04, fc / ec * (1 + 3e-6), 5.0))
    for e in history([0.9 * ec, 0.0, 1.2 * ec, 0.5 * ec, 7 * ec, -0.001, 7.5 * ec]):
        f = -point(-e)
        assert math.isfinite(f) and math.isfinite(ops.getTangent())
        assert -5.0 <= f <= fc * (1 + 1e-9)


def test_crushing_is_permanent():
    fc, ec, ecu, Ec, ft = UNCONFINED
    material(UNCONFINED)
    assert point(-ecu) < 0.0
    ops.setTrialStrain(-1.01 * ecu)               # abandoned
    assert ops.getStress() == 0.0
    assert point(-0.95 * ecu) < 0.0
    assert point(-1.01 * ecu) == 0.0
    for e in (-0.9 * ecu, -ec, 0.0, 0.5 * ft / Ec, -ecu, -2 * ecu):
        assert point(e) == 0.0


# ---------------------------------------------------------------------------
# Comparison with SeismoStruct
# ---------------------------------------------------------------------------
# Results of the material con_ma of SeismoStruct 2027, which is based on the same paper, for
# fc = 28 MPa, ec = 0.002, Ec = 24870 MPa, ft = 2.2 MPa and confinement factors of 1.0 and 1.2
# (fcc = 33.6 MPa, ecc = 0.004). Compression is negative. 100 steps between reversals at
# -1, 0, -2, 0, -3, 0.4, -4, -2.4, -5, 0, -7, -5.6, -7, 0 and (not reached) -9 permille.
SEISMOSTRUCT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "concrete04_seismostruct.csv")


@pytest.mark.parametrize("column,fcc,ecc,same,rms,largest", [
    # branches (from 1) in which both programs have the same rules; RMS and largest difference in MPa
    ("unconfined", 28.0, 0.002, (1, 2, 6, 8, 10, 12), 0.335, 1.884),
    ("confined", 33.6, 0.004, (1, 4, 6, 8, 10, 12), 0.408, 2.020),
])
def test_seismostruct(column, fcc, ecc, same, rms, largest):
    """The envelope and the unloading parabola agree to the digits of the file. The other branches differ because
    SeismoStruct has other rules for the loss of strength after partial unloading, the return to the envelope and
    the drop after cracking"""
    with open(SEISMOSTRUCT, newline="") as f:
        rows = [(float(r["strain"]), float(r[column])) for r in csv.DictReader(f)]
    assert len(rows) == 1500
    ops.uniaxialMaterial("Concrete04", 1, -fcc, -ecc, -1.0, 24870.0, 2.2, 0.0, 0.1, *RULE)
    ops.testUniaxialMaterial(1)
    d = [point(e) - s for e, s in rows]
    for branch in same:
        assert max(map(abs, d[100 * branch - 99:100 * branch + 1])) < 1e-4, branch
    assert math.sqrt(sum(x * x for x in d) / len(d)) == pytest.approx(rms, abs=1e-3)
    assert max(map(abs, d)) == pytest.approx(largest, abs=1e-3)


# ---------------------------------------------------------------------------
# Input and the original rules
# ---------------------------------------------------------------------------
class KarsanJirsa:
    """The original Concrete04"""
    def __init__(self, c, ft, etu, beta):
        self.c, self.ft, self.etu, self.beta = c, ft, etu, beta
        self.emin = self.emax = self.eend = self.e = 0.0
        self.k = self.kt = c[3]

    def go(self, e):
        """Stress and tangent"""
        fc, ec, ecu, Ec, _ = self.c
        de, self.e = e - self.e, e
        if e > 0.0:
            if self.ft == 0.0:
                return 0.0, 0.0
            if de <= 0.0 or e < self.emax:
                return self.kt * e, self.kt
            self.emax = e
            et = self.ft / Ec
            if e <= et:
                s, k = Ec * e, Ec
            elif e > self.etu:
                s = k = 0.0
            else:
                s = self.ft * self.beta ** ((e - et) / (self.etu - et))
                k = s * math.log(self.beta) / (self.etu - et)
            self.kt = s / e
            return s, k
        if de <= 0.0 and e <= self.emin:
            self.emin = e
            r, x = Ec / (Ec - fc / ec), -e / ec
            s = k = 0.0
            if e >= -ecu:
                d = r - 1 + x ** r
                s, k = -fc * x * r / d, fc / ec * r * (r - 1) * (1 - x ** r) / d ** 2
            x = min(x, ecu / ec)
            ratio = 0.145 * x * x + 0.13 * x if x < 2 else 0.707 * (x - 2) + 0.834
            length = min(e + ratio * ec, s / Ec)
            self.eend, self.k = e - length, s / length
            return s, k
        return (self.k * (e - self.eend), self.k) if e < self.eend else (0.0, 0.0)


@pytest.mark.parametrize("options", [(), ("-cyclic", "KarsanJirsa")])
@pytest.mark.parametrize("tension", ["none", "zero", "brittle", "softening", "beta"])
def test_original_rules_are_unchanged(tension, options):
    """Stress and tangent, also after crushing"""
    rng = random.Random(21)
    for c in CONCRETES:
        fc, ec, ecu, Ec, ft = c
        args = {"none": (), "zero": (0.0, 0.0), "brittle": (ft, 0.0), "softening": (ft, 0.001),
                "beta": (ft, 0.001, 0.4)}[tension]
        ops.wipe()
        ops.uniaxialMaterial("Concrete04", 1, -fc, -ec, -ecu, Ec, *args, *options)
        ops.testUniaxialMaterial(1)
        ref = KarsanJirsa(c, *(args + (0.0, 0.0, 0.1)[len(args):]))
        for _ in range(500):
            e = -rng.uniform(-0.3, min(3.5, 1.02 * ecu / ec)) * ec
            s, k = ref.go(e)
            assert point(e) == pytest.approx(s, rel=1e-9, abs=1e-9)
            assert ops.getTangent() == pytest.approx(k, rel=1e-9, abs=1e-9 * Ec)


NUMBERS = (-30.0, -0.002, -0.01, 30000.0)


@pytest.mark.parametrize("args", [
    NUMBERS, NUMBERS + (2.0, 0.001), NUMBERS + (2.0, 0.001, 0.2),
    NUMBERS + RULE, NUMBERS + (2.0, 0.0) + RULE, NUMBERS + (2.0, 0.001, 0.2) + RULE,
    (30.0, 0.002, 0.01, 30000.0) + RULE, NUMBERS + ("-cyclic", "MartinezRuedaElnashai"),
    NUMBERS + (2, 0) + RULE])
def test_valid_input(args):
    ops.uniaxialMaterial("Concrete04", 1, *args)
    ops.testUniaxialMaterial(1)
    assert point(-0.002) == pytest.approx(-30.0)


@pytest.mark.parametrize("args", [
    NUMBERS + (2.0,), NUMBERS + (2.0,) + RULE, NUMBERS + ("-cyclic",), NUMBERS + ("-cyclic", "Mander"),
    NUMBERS + ("-cyclic", 1), NUMBERS + ("-cycle", "MartinezRueda"), NUMBERS + (2.0, 0.001, 0.1, 5.0),
    (-30.0, -0.002, -0.01, 15000.0) + RULE, (-30.0, -0.002, -0.01, 10000.0) + RULE,
    (0.0, -0.002, -0.01, 30000.0) + RULE, (-30.0, 0.0, -0.01, 30000.0) + RULE,
    (-30.0, -0.002, 0.0, 30000.0) + RULE, NUMBERS + (-2.0, 0.001) + RULE,
    NUMBERS + (2.0, 0.001, 0.0) + RULE, NUMBERS + (2.0, 0.001, 1.5) + RULE])
def test_invalid_input(args):
    with pytest.raises(Exception):
        ops.uniaxialMaterial("Concrete04", 1, *args)


@pytest.mark.parametrize("value", [math.nan, math.inf, -math.inf])
@pytest.mark.parametrize("i", range(7))
def test_values_must_be_finite(i, value):
    args = [-30.0, -0.002, -0.01, 30000.0, 2.0, 0.001, 0.1]
    args[i] = value
    with pytest.raises(Exception):
        ops.uniaxialMaterial("Concrete04", 1, *args, *RULE)


# the material of the web page (ksi) and concretes of this file: concrete, etu, amplitude, mean strain
PAGE = (4.0, 0.002, 1.0, 3600.0, 0.0)
NOISE = {
    "page": (PAGE, 0.0, 0.006, 0.0),
    "brittle": (PAGE[:4] + (0.4,), 0.0, 0.006, 0.0),
    "softening": (PAGE[:4] + (0.4,), 0.001, 0.006, 0.0),
    "crushing": ((4.0, 0.002, 0.005, 3600.0, 0.4), 0.001, 0.006, 0.0),
    "compressed": (PAGE[:4] + (0.4,), 0.0, 0.00375, 0.00225),
    "confined": (CONFINED, 0.0, 0.020, 0.0025),
    "high strength": (HIGH_STRENGTH, 0.0005, 0.0075, 0.0005),
    "steep": (STEEP, 0.0005, 0.0075, 0.0005),
}


@pytest.mark.parametrize("seed", [298650, 1, 2])
@pytest.mark.parametrize("case", NOISE)
def test_white_noise(case, seed):
    """The reference, the bounds of the stress, and abandoned trials"""
    c, etu, amplitude, mean = NOISE[case]
    strains = white_noise(seed, amplitude, mean)
    assert max(strains) >= amplitude - abs(mean) or min(strains) <= -amplitude + abs(mean)
    rng = random.Random(seed)
    ref = Paper(c, etu)
    material(c, etu)
    for i, e in enumerate(strains):
        ops.setTrialStrain(-e + rng.gauss(0.0, amplitude))
        s = -point(-e)
        assert s == pytest.approx(ref.go(e), rel=1e-9, abs=1e-9 * c[0]), (i, e)
        assert -c[4] - 1e-9 * c[0] <= s <= (ref.env(e) if e > 0.0 else 0.0) + 1e-9 * c[0], (i, e)


# ---------------------------------------------------------------------------
# In a model
# ---------------------------------------------------------------------------
SAVED = {
    "unloading": [-0.004, -0.003],
    "reloading": [-0.004, 0.0, -0.003],
    "returning": [-0.004, 0.0, -0.0042],
    "tension": [-0.001, -0.0002],
    "softening": [0.0005, -0.001, 0.0002],
    "crushed": [-0.011, -0.002],
}
AFTER = [0.0004, -0.0035, 0.0, -0.0047, 0.0, -0.008]


def _fixed_strain_model(strains):
    """Two trusses, new and original rules, whose strain follows a path in the pseudo-time"""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 1.0)
    ops.fix(1, 1)
    material(UNCONFINED, 0.001, 0.2, RULE, 1)
    material(UNCONFINED, 0.001, 0.2, (), 2)
    ops.element("Truss", 1, 1, 2, 1.0, 1)
    ops.element("Truss", 2, 1, 2, 1.0, 2)
    # a free node, because an analysis needs at least one equation
    ops.node(3, 2.0)
    ops.uniaxialMaterial("Elastic", 9, 1000.0)
    ops.element("Truss", 3, 2, 3, 1.0, 9)
    ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, *strains, strains[-1])
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 1.0)


def _run(n, failures=()):
    """Before the steps in failures, a step to a strain further on the path is tried that does not converge"""
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1e-8, 5)
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    out = []
    for i in range(n):
        if i in failures:
            ops.test("NormUnbalance", -1.0, 1)
            ops.algorithm("Newton")
            ops.integrator("LoadControl", 7.0)
            assert ops.analyze(1) != 0
            ops.test("NormUnbalance", 1e-8, 5)
            ops.algorithm("Linear")
            ops.integrator("LoadControl", 1.0)
        assert ops.analyze(1) == 0
        out.append([ops.eleResponse(i, "axialForce")[0] for i in (1, 2)])
    return out


def _restored(db, n):
    """The next n forces after a restore in a new process"""
    p = subprocess.run([sys.executable, os.path.abspath(__file__), db, str(n)],
                       capture_output=True, text=True, timeout=300)
    lines = [x for x in p.stdout.splitlines() if x.startswith("RESULT")]
    assert lines, p.stdout + p.stderr
    return json.loads(lines[0][6:])


def _restore_main(db, n):
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.database("File", db)
    ops.restore(1)
    print("RESULT" + json.dumps(_run(n)))


@pytest.mark.parametrize("state", SAVED)
def test_save_and_restore_in_new_process(tmp_path, state):
    before = history(SAVED[state], 10)
    after = history(AFTER, 10, SAVED[state][-1])
    db = str(tmp_path / "db")
    _fixed_strain_model(before + after)
    _run(len(before))
    ops.database("File", db)
    ops.save(1)
    expected = _run(len(after))

    # the forces are those of the material alone
    material(UNCONFINED, 0.001, 0.2, RULE, 3)
    s = [point(e) for e in before + after][len(before):]
    assert [f[0] for f in expected] == pytest.approx(s, rel=1e-9, abs=1e-9)

    for a, b in zip(expected, _restored(db, len(after))):
        # the database keeps about six digits
        assert b == pytest.approx(a, rel=1e-3, abs=2e-3 * UNCONFINED[0])


# The values that OpenSees saved before the cyclic rules were added (built from commit 5eea1fb29), for
# Concrete04 -30.0 -0.002 -0.01 27386.0 after the strains -0.004 and -0.003; ft is the sixth value
OLD_FORMAT = (1.0, -30.0, -0.002, -0.01, 27386.0, 0.0, -0.004, 0.0, 9739.169790812935, -0.0016680000000000002,
              0.0, 0.0, 0.0, -0.003, -12.972574161362829, 9739.169790812935)


def _old_database(db, values):
    """Save a model with one Concrete04 and replace its data by that of the old version. Only this material is in
    the old format, so that the test does not depend on the format of the other classes"""
    before, after = history([-0.004, -0.003], 10), history(AFTER, 10, -0.003)
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 1.0)
    ops.node(3, 2.0)
    ops.fix(1, 1)
    ops.uniaxialMaterial("Concrete04", 1, *OLD_FORMAT[1:5])
    ops.uniaxialMaterial("Elastic", 9, 1000.0)
    ops.element("Truss", 1, 1, 2, 1.0, 1)
    ops.element("Truss", 2, 2, 3, 1.0, 9)
    ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, *before, *after, after[-1])
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 1.0)
    _run(len(before))
    ops.database("File", db)
    ops.save(1)
    expected = _run(len(after))
    ops.wipe()

    # a file has the vectors of one size: the largest database tag, then the tag and the values of each vector
    with open(db + ".VECs.28.1", "rb") as f:
        new = f.read()
    assert len(new) == 4 + 4 + 28 * 8
    os.remove(db + ".VECs.28.1")
    assert not os.path.exists(db + ".VECs.16.1")
    with open(db + ".VECs.16.1", "wb") as f:
        f.write(new[4:8] + new[4:8] + struct.pack("=16d", *values))
    return expected


def test_restore_of_the_old_format(tmp_path):
    """A material without tension continues with the original rules"""
    db = str(tmp_path / "db")
    expected = _old_database(db, OLD_FORMAT)
    for a, b in zip(expected, _restored(db, len(expected)), strict=True):
        assert b[0] == pytest.approx(a[0], rel=1e-3, abs=2e-3 * UNCONFINED[0])


def test_old_format_with_tension_is_an_error(tmp_path):
    """etu and beta were not saved"""
    db = str(tmp_path / "db")
    _old_database(db, OLD_FORMAT[:5] + (2.2,) + OLD_FORMAT[6:11] + (2.2, 27386.0) + OLD_FORMAT[13:])
    p = subprocess.run([sys.executable, os.path.abspath(__file__), db, "1"],
                       capture_output=True, text=True, timeout=300)
    assert p.returncode != 0 and "RESULT" not in p.stdout
    assert "did not save etu and beta" in p.stdout + p.stderr


def test_white_noise_in_a_model(tmp_path):
    """reset(), steps that fail (revertToLastCommit) and restore() under white noise"""
    n, saved = 1000, 430
    _fixed_strain_model(white_noise(298650, 0.006, steps=5))
    first = _run(n)
    ops.reset()
    ops.setTime(0.0)
    assert _run(n) == first
    ops.reset()
    ops.setTime(0.0)
    assert _run(saved, failures=range(3, saved, 17)) == first[:saved]
    db = str(tmp_path / "db")
    ops.database("File", db)
    ops.save(1)
    for a, b in zip(first[saved:], _restored(db, n - saved)):
        # the database keeps about six digits
        assert b == pytest.approx(a, rel=1e-3, abs=2e-3 * UNCONFINED[0])


def test_reset_and_json(tmp_path):
    _fixed_strain_model(history([-0.004, 0.001, -0.005], 10))
    first = _run(30)
    ops.reset()
    ops.setTime(0.0)
    assert _run(30) == first
    name = str(tmp_path / "model.json")
    ops.printModel("-JSON", "-file", name)
    with open(name) as f:
        text = f.read()
    materials = json.loads(text)["StructuralAnalysisModel"]["properties"]["uniaxialMaterials"]
    assert [m.get("cyclic") for m in materials if m["type"] == "Concrete04"] == ["MartinezRueda", None]


def _column(options):
    """Cantilever RC column 0.4 x 0.4 x 2.0 m, cyclic drift up to 3 %, in kN and m"""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, 2.0)
    ops.fix(1, 1, 1, 1)
    ops.uniaxialMaterial("Concrete04", 1, -39e3, -0.005, -0.04, 27.386e6, 2.2e3, 0.0, 0.1, *options)
    ops.uniaxialMaterial("Concrete04", 2, -30e3, -0.002, -0.01, 27.386e6, 2.2e3, 0.0, 0.1, *options)
    ops.uniaxialMaterial("Steel02", 3, 500e3, 200e6, 0.01, 20.0, 0.925, 0.15)
    ops.section("Fiber", 1)
    ops.patch("rect", 1, 20, 1, -0.16, -0.16, 0.16, 0.16)
    ops.patch("rect", 2, 24, 1, -0.2, 0.16, 0.2, 0.2)
    ops.patch("rect", 2, 24, 1, -0.2, -0.2, 0.2, -0.16)
    ops.patch("rect", 2, 3, 1, -0.2, -0.16, -0.16, 0.16)
    ops.patch("rect", 2, 3, 1, 0.16, -0.16, 0.2, 0.16)
    for y, n in ((-0.15, 3), (0.0, 2), (0.15, 3)):
        ops.layer("straight", 3, n, 3.14e-4, y, -0.15, y, 0.15)
    ops.geomTransf("PDelta", 1)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1, "-iter", 20, 1e-10)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, -900.0, 0.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-8, 30)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    assert ops.analyze(10) == 0
    ops.loadConst("-time", 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(2, 1.0, 0.0, 0.0)
    drifts, u = [0.005, -0.005] * 2 + [0.01, -0.01] * 2 + [0.02, -0.02] * 2 + [0.03, -0.03, 0.0], 0.0
    curve, failed = [(0.0, 0.0)], 0
    for d in drifts:
        n = max(1, round(abs(2.0 * d - u) / 0.0005))
        ops.integrator("DisplacementControl", 2, 1, (2.0 * d - u) / n)
        for _ in range(n):
            if ops.analyze(1) != 0:
                failed += 1
                ops.algorithm("KrylovNewton")
                assert ops.analyze(1) == 0
                ops.algorithm("Newton")
            curve.append((ops.nodeDisp(2, 1), ops.getTime()))
        u = 2.0 * d
    energy = sum(0.5 * (a[1] + b[1]) * (b[0] - a[0]) for a, b in zip(curve, curve[1:]))
    return max(v for _, v in curve), min(v for _, v in curve), energy, failed, len(curve) - 1


def test_cyclic_column():
    new = _column(RULE)
    old = _column(())
    print("\ncolumn, max V, min V, energy, retried steps, steps: new", new, "original", old)
    assert new[0] == pytest.approx(old[0], rel=0.05)
    assert new[1] == pytest.approx(old[1], rel=0.05)
    assert new[2] > 0.0
    assert new[3] <= 0.02 * new[4]


@pytest.mark.skipif("OPENSEES_EXE" not in os.environ, reason="OPENSEES_EXE is not set")
def test_tcl(tmp_path):
    script = tmp_path / "c.tcl"
    script.write_text("""
foreach opt {{-cyclic MartinezRueda} {0.0 0.0 -cyclic MartinezRueda} {0.0 0.0 0.1 -cyclic MartinezRueda}} {
  model basic -ndm 1 -ndf 1
  node 1 0.0
  node 2 1.0
  node 3 2.0
  fix 1 1
  uniaxialMaterial Concrete04 1 -30.0 -0.002 -0.01 30000.0 {*}$opt
  uniaxialMaterial Elastic 2 1000.0
  element truss 1 1 2 1.0 1
  element truss 2 2 3 1.0 2
  timeSeries Path 1 -dt 1.0 -values {0.0 -0.002 -0.00125 -0.0005 -0.002 -0.002}
  pattern Plain 1 1 { sp 2 1 1.0 }
  constraints Transformation
  numberer Plain
  system FullGeneral
  test NormUnbalance 1.0e-8 5
  algorithm Linear
  integrator LoadControl 1.0
  analysis Static
  analyze 4
  puts "RESULT [lindex [eleResponse 1 axialForce] 0]"
  wipe
}
model basic -ndm 1 -ndf 1
foreach opt {{2.0} {-cyclic} {-cyclic Mander} {2.0 -cyclic MartinezRueda}} {
  puts "INVALID [catch {uniaxialMaterial Concrete04 9 -30.0 -0.002 -0.01 30000.0 {*}$opt}]"
}
exit
""")
    p = subprocess.run([os.environ["OPENSEES_EXE"], str(script)], capture_output=True, text=True, timeout=120)
    text = p.stdout + p.stderr
    fnew = 60.0 / 0.9 * 0.9 / (1.0 + 1.0 / 0.81)
    values = [float(x.split()[1]) for x in text.splitlines() if x.startswith("RESULT")]
    assert values == pytest.approx([-fnew] * 3, rel=1e-6), text
    assert text.count("INVALID 1") == 4, text


if __name__ == "__main__":
    _restore_main(sys.argv[1], int(sys.argv[2]))
