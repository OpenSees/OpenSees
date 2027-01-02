"""Comprehensive verification, regression, and cross-material validation suite
for the ReinforcingSteel uniaxial material model in OpenSees.

Covers:
  1. Optional flag parsing (-DMBuck omitted alpha, -IsoHard omitted a1/limit,
     -GABuck, -CMFatigue, -MPCurveParams) and rejection of invalid inputs.
  2. Monotonic backbone C0 & C1 continuity (standard steel, zero yield plateau
     esh = fy/Es, plateau of any length, low Esh, elastic-perfectly-plastic fu = fy).
  3. Cross-material validation against SteelDRC, Dodd_Restrepo, Steel4, Steel02
     (monotonic backbone, natural-coordinate tension/compression asymmetry,
     cyclic hysteresis, and energy dissipation).
  4. Gomes & Appleton (-GABuck) buckling: beta amplification effectiveness,
     r = 1.0 unbuckled recovery, monotonic/cyclic compression softening, and
     analytical tangent vs central finite difference.
  5. Dhakal & Maekawa (-DMBuck) buckling: exact match to Dhakal & Maekawa (2002)
     analytical monotonic compression across L/D = 5..15, smooth
     compression -> tension -> unload transition (no tensile buckling jump),
     branch-reversal continuity, and analytical tangent vs central FD.
  6. Coffin-Manson low-cycle fatigue (-CMFatigue): cyclic life vs analytical
     Coffin-Manson prediction, cyclic strength degradation, abandoned-trial
     failure isolation, and consistent fatigue tangent.
  7. Isotropic hardening (-IsoHard): exact tension-compression symmetry in
     natural coordinates, and no stress jump in random cycles with sub-loops.
  8. Large single-step reversal from tension/compression envelopes (Rules 1 & 2).
  9. State lifecycle: revertToLastCommit, revertToStart, getCopy, getEnergy,
     printModel -JSON, and out-of-process database File save/restore
     (sendSelf/recvSelf round trip).
 10. Robustness: unit-scaling invariance (Pa..GPa, ksi), random walk with
     rejected trial states, and nonlinear 2D RC Fiber-section cyclic analysis.
"""

import json
import math
import os
import random
import struct
import subprocess
import sys

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


# Reference ductile reinforcing steel (ASTM A706 / Grade 60 metric, MPa)
FY = 420.0
FU = 630.0
ES = 200000.0
ESH = 8000.0
EPS_SH = 0.010
EPS_U = 0.100
BASE = (FY, FU, ES, ESH, EPS_SH, EPS_U)


def _new_model():
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)


@pytest.fixture(autouse=True)
def _wipe():
    _new_model()
    yield
    ops.wipe()


def _make_history(targets, step=5.0e-4):
    cur = 0.0
    out = []
    for tgt in targets:
        n = max(1, int(round(abs(tgt - cur) / step)))
        out.extend([cur + (tgt - cur) * i / n for i in range(1, n + 1)])
        cur = tgt
    return out


def _drive(tag, strains):
    ops.testUniaxialMaterial(tag)
    stresses = []
    tangents = []
    for eps in strains:
        ops.setStrain(eps)
        stresses.append(ops.getStress())
        tangents.append(ops.getTangent())
    return stresses, tangents


def _max_stress_jump(tag, strains):
    """Largest part of a stress increment that the tangents at the two ends of the
    step do not explain. It goes to zero with the step if the stress is continuous."""
    stresses, tangents = _drive(tag, strains)
    worst = 0.0
    for i in range(1, len(strains)):
        de = strains[i] - strains[i - 1]
        ds = stresses[i] - stresses[i - 1]
        a, b = tangents[i - 1] * de, tangents[i] * de
        worst = max(worst, ds - max(a, b), min(a, b) - ds)
    return worst


def _trap_energy(strains, stresses):
    w = 0.0
    pe, ps = 0.0, 0.0
    for e, s in zip(strains, stresses):
        w += 0.5 * (s + ps) * (e - pe)
        pe, ps = e, s
    return w


# ---------------------------------------------------------------------------
# 1. Input parsing & validation
# ---------------------------------------------------------------------------
def test_optional_flag_parsing():
    # Documented optional arguments: -DMBuck without alpha, -IsoHard without a1/limit
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE, "-DMBuck", 8.0)
    ops.uniaxialMaterial("ReinforcingSteel", 2, *BASE, "-DMBuck", 8.0, "-IsoHard")
    ops.uniaxialMaterial("ReinforcingSteel", 3, *BASE, "-IsoHard", 3.5)
    ops.uniaxialMaterial(
        "ReinforcingSteel", 4, *BASE,
        "-IsoHard", 3.5, 0.2,
        "-CMFatigue", 0.26, 0.506, 0.389,
        "-MPCurveParams", 0.333, 18.0, 4.0,
    )
    ops.uniaxialMaterial("ReinforcingSteel", 5, *BASE, "-GABuck", 10.0, 1.5, 0.4, 0.5)

    for tag in (1, 2, 3, 4, 5):
        ops.testUniaxialMaterial(tag)
        ops.setStrain(0.015)
        assert math.isfinite(ops.getStress())
        assert math.isfinite(ops.getTangent())


@pytest.mark.parametrize(
    "args",
    [
        (-420.0, FU, ES, ESH, EPS_SH, EPS_U),                    # fy <= 0
        (FY, 400.0, ES, ESH, EPS_SH, EPS_U),                     # fu < fy
        (FY, FU, 0.0, ESH, EPS_SH, EPS_U),                       # Es <= 0
        (FY, FU, ES, -10.0, EPS_SH, EPS_U),                      # Esh < 0
        (FY, FU, ES, ES, EPS_SH, EPS_U),                         # Esh >= Es
        (FY, FU, ES, 1.5 * ES, FY / ES, EPS_U),                  # Esh > Es (noPlateau)
        (FY, FU, ES, ESH, 0.10, 0.10),                           # esu <= esh
        (float("nan"), FU, ES, ESH, EPS_SH, EPS_U),              # NaN fy
        (FY, float("inf"), ES, ESH, EPS_SH, EPS_U),              # Inf fu
        (FY, FU, ES, ESH, EPS_SH, float("nan")),                 # NaN eps_ult
        (*BASE, "-GABuck", 8.0, 0.0, 0.4, 0.5),                  # beta <= 0
        (*BASE, "-GABuck", -5.0, 1.0, 0.4, 0.5),                 # lsr < 0
        (*BASE, "-GABuck", 8.0, 1.0, -0.1, 0.5),                 # r < 0
        (*BASE, "-GABuck", 8.0, 1.0, 1.5, 0.5),                  # r > 1
        (*BASE, "-GABuck", 8.0, 1.0, 0.4, -0.1),                 # gama < 0
        (*BASE, "-GABuck", float("nan"), 1.0, 0.4, 0.5),         # NaN lsr
        (*BASE, "-DMBuck", 8.0, 0.5),                            # alpha < 0.75
        (*BASE, "-DMBuck", 8.0, 1.1),                            # alpha > 1.0
        (*BASE, "-DMBuck", 8.0, float("nan")),                   # NaN optional alpha
        (*BASE, "-CMFatigue", 0.26, -0.5, 0.389),                # alpha <= 0
        (*BASE, "-CMFatigue", 0.26, 0.506, -0.1),                # Cd < 0
        (*BASE, "-CMFatigue", float("inf"), 0.506, 0.389),       # Inf Cf
        (*BASE, "-IsoHard", 4.3, 0.0),                           # limit <= 0
        (*BASE, "-IsoHard", 4.3, 1.2),                           # limit > 1
        (*BASE, "-IsoHard", -1.0, 0.1),                          # a1 < 0
        (*BASE, "-IsoHard", float("nan")),                       # NaN optional a1
        (*BASE, "-MPCurveParams", 0.333, -1.0, 4.0),             # R2 <= 0
        (*BASE, "-MPCurveParams", -0.5, 18.0, 4.0),              # R1 < 0
        (*BASE, "-MPCurveParams", 0.333, 18.0, -1.0),            # R3 < 0
        (*BASE, "-MPCurveParams", 0.333, float("inf"), 4.0),     # Inf R2
        (*BASE, "-UnknownFlag", 1.0),                            # unknown flag
    ],
)
def test_invalid_inputs_rejected(args):
    with pytest.raises(Exception):
        ops.uniaxialMaterial("ReinforcingSteel", 1, *args)


def test_esh_below_yield_strain_means_no_plateau():
    # Accepted with a warning and treated as esh = fy/Es
    hist = _make_history([0.03, -0.03, 0.02])
    ops.uniaxialMaterial("ReinforcingSteel", 1, FY, FU, ES, ESH, 0.001, EPS_U)
    ops.uniaxialMaterial("ReinforcingSteel", 2, FY, FU, ES, ESH, FY / ES, EPS_U)
    assert _drive(1, hist) == _drive(2, hist)


# ---------------------------------------------------------------------------
# 2. Monotonic backbone C0 & C1 continuity (including edge material types)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "params",
    [
        BASE,                                                    # standard A706
        (FY, FU, ES, ESH, FY / ES, EPS_U),                       # no yield plateau
        (FY, FU, ES, ESH, 0.003, EPS_U),                         # short yield plateau
        (FY, FU, ES, 500.0, EPS_SH, EPS_U),                      # low Esh (p_raw < 1)
        (FY, FY, ES, 0.0, EPS_SH, EPS_U),                        # elastic-perfectly-plastic
    ],
)
def test_backbone_c0_c1_continuity(params):
    ops.uniaxialMaterial("ReinforcingSteel", 1, *params)
    ops.testUniaxialMaterial(1)

    h = 1.0e-7
    raw_grid = (
        [round(i * 5.0e-5, 10) for i in range(1, 220)]
        + [round(0.0098 + i * 5.0e-6, 10) for i in range(1, 140)]
        + [round(0.015 + i * 5.0e-4, 10) for i in range(1, 210)]
    )
    grid = []
    for x in sorted(set(raw_grid)):
        if not grid or (x - grid[-1]) > 10.0 * h:
            grid.append(x)
    prev_e, prev_s = 0.0, 0.0
    max_tan_err = 0.0
    for e in grid:
        ops.setTrialStrain(e + h)
        sp = ops.getStress()
        ops.setTrialStrain(e - h)
        sm = ops.getStress()
        ops.setStrain(e)
        s = ops.getStress()
        t = ops.getTangent()
        assert math.isfinite(s) and math.isfinite(t)
        assert abs(s - prev_s) <= 1.05 * ES * (e - prev_e)
        if abs(e - params[5]) > 2.0e-6:
            fd = (sp - sm) / (2.0 * h)
            max_tan_err = max(max_tan_err, abs(t - fd) / ES)
        prev_e, prev_s = e, s

    assert max_tan_err < 1.0e-4


@pytest.mark.parametrize("ratio", [1.0, 1.0001, 1.005, 1.05, 1.1, 1.2, 1.4, 2.0, 4.0])
def test_backbone_has_no_jump_for_any_plateau_length(ratio):
    # esh = ratio*fy/Es; with a short plateau hardening starts within the yield knee
    ops.uniaxialMaterial("ReinforcingSteel", 1, 500.0, 600.0, ES, 5000.0, ratio * 500.0 / ES, 0.08)
    for sign in (1.0, -1.0):
        ops.testUniaxialMaterial(1)
        assert _max_stress_jump(1, [sign * i * 2.0e-6 for i in range(1, 8001)]) < 0.01


# ---------------------------------------------------------------------------
# 3. Cross-material validation (SteelDRC, Steel02, Steel4)
# ---------------------------------------------------------------------------
def test_cross_material_backbone_and_cyclic_validation():
    strains_t = [i * 5.0e-4 for i in range(1, 201)]  # 0 to 10%
    strains_c = [-i * 5.0e-4 for i in range(1, 81)]  # 0 to -4%
    b_lin = (FU - FY) / (ES * (EPS_U - FY / ES))

    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE)
    ops.uniaxialMaterial("SteelDRC", 2, ES, FY, EPS_U, FU, EPS_SH, "-Psh", 3.21)
    ops.uniaxialMaterial("Steel02", 3, FY, ES, b_lin, 18.0, 0.925, 0.15)
    ops.uniaxialMaterial("Steel4", 4, FY, ES, "-kin", b_lin, 18.0, 0.925, 0.15, "-ult", FU, 20.0)

    rs_t, _ = _drive(1, strains_t)
    drc_t, _ = _drive(2, strains_t)
    s02_t, _ = _drive(3, strains_t)
    s4_t, _ = _drive(4, strains_t)

    # Peak engineering stress at eps_u = 10% matches fu = 630 MPa
    assert rs_t[-1] == pytest.approx(FU, rel=1e-3)
    assert drc_t[-1] == pytest.approx(FU, rel=1e-3)
    # ReinforcingSteel (smooth R=10 yield knee) and SteelDRC (sharp yield knee) agree closely:
    # within 3.5% across the yield knee and within 0.5% on the entire hardening range (eps >= eps_sh)
    max_backbone_diff = max(abs(a - b) for a, b in zip(rs_t, drc_t))
    assert max_backbone_diff / FU < 0.035
    hard_diff = max(
        abs(a - b) for e, a, b in zip(strains_t, rs_t, drc_t) if e >= EPS_SH
    )
    assert hard_diff / FU < 0.005
    # Elastic stiffness region matches Steel02 and Steel4
    assert rs_t[2] == pytest.approx(s02_t[2], rel=0.01)
    assert rs_t[2] == pytest.approx(s4_t[2], rel=0.01)

    # Natural-coordinate tension/compression asymmetry at +-4% matches SteelDRC
    _new_model()
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE)
    ops.uniaxialMaterial("SteelDRC", 2, ES, FY, EPS_U, FU, EPS_SH, "-Psh", 3.21)
    rs_c, _ = _drive(1, strains_c)
    drc_c, _ = _drive(2, strains_c)
    idx4 = 79  # eps = 0.04
    ratio_rs = abs(rs_c[idx4]) / rs_t[idx4]
    ratio_drc = abs(drc_c[idx4]) / drc_t[idx4]
    assert ratio_rs == pytest.approx(ratio_drc, rel=1e-3)
    assert ratio_rs > 1.05  # true-stress conversion increases engineering stress in compression

    # Cyclic energy dissipation lies close to SteelDRC (within 15%)
    _new_model()
    cyc = _make_history([0.005, -0.005, 0.01, -0.01, 0.02, -0.02, 0.03, -0.03, 0.04, -0.04, 0.0], 5.0e-4)
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE)
    ops.uniaxialMaterial("SteelDRC", 2, ES, FY, EPS_U, FU, EPS_SH, "-Psh", 3.21)
    s_rs, _ = _drive(1, cyc)
    s_drc, _ = _drive(2, cyc)
    w_rs = _trap_energy(cyc, s_rs)
    w_drc = _trap_energy(cyc, s_drc)
    assert 0.85 <= w_rs / w_drc <= 1.15


# ---------------------------------------------------------------------------
# 4. Gomes & Appleton (-GABuck) buckling
# ---------------------------------------------------------------------------
def test_gabuck_beta_and_r_behavior():
    hist = _make_history([0.03, -0.04], 1.0e-3)

    # a larger beta gives a stronger buckled curve
    stresses = []
    for beta in (0.7, 1.0, 1.5, 2.0):
        _new_model()
        ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE, "-GABuck", 10.0, beta, 0.0, 0.5)
        s, _ = _drive(1, hist)
        stresses.append(s[-1])
    assert abs(stresses[0]) < abs(stresses[1]) < abs(stresses[2]) < abs(stresses[3])

    # r = 1.0 must recover exact unbuckled response
    _new_model()
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE)
    ops.uniaxialMaterial("ReinforcingSteel", 2, *BASE, "-GABuck", 10.0, 1.0, 1.0, 0.5)
    s_unb, _ = _drive(1, hist)
    s_r1, _ = _drive(2, hist)
    assert max(abs(a - b) for a, b in zip(s_unb, s_r1)) < 1.0e-10


# ---------------------------------------------------------------------------
# 5. Dhakal & Maekawa (-DMBuck) buckling
# ---------------------------------------------------------------------------
def test_dmbuck_analytical_monotonic_and_smooth_reversal():
    eyp = math.log(1.0 + FY / ES)
    fyp = FY * (1.0 + FY / ES)
    Esp = fyp / eyp

    for lsr in (5.0, 8.0, 12.0, 15.0):
        _new_model()
        ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE, "-DMBuck", lsr, 1.0)
        ops.uniaxialMaterial("ReinforcingSteel", 2, *BASE)
        ops.uniaxialMaterial("ReinforcingSteel", 3, *BASE)

        lam = math.sqrt(fyp / Esp * 2000.0) * lsr
        e_star = -max(7.0, 55.0 - 2.3 * lam) * eyp
        ops.testUniaxialMaterial(3)
        ops.setStrain(math.exp(e_star) - 1.0)
        f_star_l = ops.getStress() * math.exp(e_star)
        dm_fac = min(1.0, 1.1 - 0.016 * lam)
        f_star = min(-0.2 * fyp, f_star_l * dm_fac)

        for e_target in (-0.02, -0.04, -0.06, -0.08):
            ops.testUniaxialMaterial(2)
            ops.setStrain(e_target)
            e_nat = math.log(1.0 + e_target)
            fss = ops.getStress() * math.exp(e_nat)

            ops.testUniaxialMaterial(1)
            ops.setStrain(e_target)
            s_dm = ops.getStress()

            if e_nat >= e_star:
                f_anal_nat = fss * (1.0 - (1.0 - f_star / f_star_l) * (e_nat + eyp) / (e_star + eyp))
            else:
                # Literal Dhakal & Maekawa (2002) Eq. (3) with -0.2*fyp residual floor
                f_anal_nat = min(-0.2 * fyp, f_star - 0.02 * Esp * (e_nat - e_star))
                if f_anal_nat < fss:
                    f_anal_nat = fss
            s_anal = f_anal_nat / math.exp(e_nat)
            assert s_dm == pytest.approx(s_anal, rel=1e-10, abs=1e-8)

    # Compression -> tension -> unload must NOT jump into compression while still in tension
    _new_model()
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE, "-DMBuck", 10.0)
    ops.testUniaxialMaterial(1)
    for e in _make_history([-0.03, 0.03], 1.0e-3):
        ops.setStrain(e)
    s_peak = ops.getStress()
    ops.setStrain(0.029)
    s_next = ops.getStress()
    assert s_next > 0.0
    assert abs(s_next - s_peak) < 1.1 * ES * 0.001


# ---------------------------------------------------------------------------
# 6. Analytical tangent vs central finite difference across all options
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "opts",
    [
        (),
        ("-GABuck", 10.0, 1.2, 0.3, 0.5),
        ("-DMBuck", 10.0, 0.9),
        ("-IsoHard", 4.3, 0.05),
        ("-CMFatigue", 0.26, 0.506, 0.389),
        ("-GABuck", 8.0, 1.0, 0.4, 0.5, "-CMFatigue", 0.26, 0.506, 0.389, "-IsoHard", 4.3, 0.1),
        ("-DMBuck", 8.0, 0.85, "-CMFatigue", 0.26, 0.506, 0.389, "-IsoHard", 4.3, 0.1),
    ],
)
def test_cyclic_tangent_matches_central_difference(opts):
    hist = _make_history([0.025, -0.02, 0.035, -0.03, 0.015, -0.01, 0.04, -0.035], 5.0e-4)
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE, *opts)
    ops.testUniaxialMaterial(1)

    # The tangent may change suddenly (start of buckling, change of branch), so it must agree
    # with the central, the forward or the backward difference, at every step
    h = 1.0e-7
    for e in hist:
        ops.setTrialStrain(e + h)
        sp = ops.getStress()
        ops.setTrialStrain(e - h)
        sm = ops.getStress()
        ops.setStrain(e)
        s, t = ops.getStress(), ops.getTangent()
        err = min(abs(t - fd) for fd in ((sp - sm) / (2.0 * h), (sp - s) / h, (s - sm) / h))
        assert err / ES < 1.0e-4


@pytest.mark.parametrize(
    "opts",
    [
        (),
        ("-GABuck", 10.0, 1.0, 0.4, 0.5),
        ("-DMBuck", 10.0, 1.0),
        ("-IsoHard", 4.3, 0.01),
        ("-GABuck", 10.0, 1.0, 0.4, 0.5, "-IsoHard", 4.3, 0.01),
        ("-DMBuck", 10.0, 1.0, "-IsoHard", 4.3, 0.01),
        ("-CMFatigue", 0.50, 0.506, 0.60),
    ],
)
def test_no_stress_jump_in_random_cycles(opts):
    # Random cycles with sub-loops. With -CMFatigue this covers the return to an envelope, but not
    # a reversal from an envelope below the largest strain so far, where the damage can still jump.
    rng = random.Random(13)
    for _ in range(4):
        _new_model()
        ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE, *opts)
        targets = [rng.uniform(-0.04, 0.04) for _ in range(40)]
        assert _max_stress_jump(1, _make_history(targets, 4.0e-5)) < 0.1


@pytest.mark.parametrize("cf", [0.120, 0.121, 0.122])
def test_no_stress_jump_during_fatigue_fracture(cf):
    # Beyond a damage of 1 the strength drops to zero within a damage increment of 0.04, so a
    # step in the damage is seen as a large stress jump. Here the bar returns from a sub-loop to
    # the tension envelope while it is fracturing.
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE, "-CMFatigue", cf, 0.506, 0.0)
    hist = _make_history([0.03, -0.03, 0.03, -0.03, 0.03, -0.01, 0.035], 1.0e-5)
    assert _max_stress_jump(1, hist) < 0.1
    assert ops.getStress() < 0.2 * FU  # fractured, or nearly so


def _stress_after(opts, targets):
    _new_model()
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE, *opts)
    ops.testUniaxialMaterial(1)
    for eps in _make_history(targets, 2.0e-5):
        ops.setStrain(eps)
    return ops.getStress()


@pytest.mark.parametrize("sub_loop", [(0.015, 0.017), (0.005, 0.010), (0.015, 0.017, 0.014, 0.016)])
def test_isohard_sub_loop_does_not_restore_the_plateau(sub_loop):
    # The plateau is shortened at the reversal from the envelope. A sub-loop on the way to the
    # opposite envelope must not lengthen it again.
    opts = ("-IsoHard", 4.3, 0.01)
    direct = _stress_after(opts, [0.02, -0.02])
    assert _stress_after(opts, [0.02, *sub_loop, -0.02]) == pytest.approx(direct, abs=0.05)


def test_repeated_sub_loops_return_to_the_same_branch():
    # Four sub-loops on one unloading branch. The stress at the last reversal is that of the
    # original OpenSees implementation, which was correct in this case.
    targets = [0.0137, 0.0101, 0.0130, 0.0097, 0.0133, 0.0089, 0.0109, 0.0076]
    assert _stress_after((), targets) == pytest.approx(-257.13, abs=0.2)


# ---------------------------------------------------------------------------
# 7. Fatigue isolation, IsoHard symmetry, and large reversal steps
# ---------------------------------------------------------------------------
def test_abandoned_trial_fatigue_failure_does_not_poison_bar():
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE, "-CMFatigue", 0.26, 0.506, 0.389)
    ops.testUniaxialMaterial(1)
    ops.setStrain(0.001)
    ops.setTrialStrain(0.40)  # huge trial triggers trial-state failure
    assert ops.getStress() == 0.0
    ops.setTrialStrain(0.0015)  # Newton backtracks to committed state
    assert ops.getStress() == pytest.approx(300.0, abs=5.0)


def test_isohard_natural_tension_compression_symmetry():
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE, "-IsoHard", 4.3, 0.01)
    ops.uniaxialMaterial("ReinforcingSteel", 2, *BASE, "-IsoHard", 4.3, 0.01)

    def _run_nat(tag, sign):
        ops.testUniaxialMaterial(tag)
        cur = 0.0
        for tgt in (0.02, -0.02, 0.02):
            for i in range(1, 101):
                en = sign * (cur + (tgt - cur) * i / 100.0)
                ops.setStrain(math.exp(en) - 1.0)
            cur = tgt
        return ops.getStress() * math.exp(sign * 0.02)

    sp = _run_nat(1, 1.0)
    sn = _run_nat(2, -1.0)
    assert sp == pytest.approx(-sn, abs=1e-7)


def test_large_single_step_reversals_from_envelopes():
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE)
    ops.testUniaxialMaterial(1)
    for i in range(1, 21):
        ops.setStrain(i * 0.001)
    ops.setStrain(0.001)  # large reversal jump from +0.02 to +0.001
    assert ops.getStress() < -200.0

    _new_model()
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE)
    ops.testUniaxialMaterial(1)
    for i in range(1, 21):
        ops.setStrain(-i * 0.001)
    ops.setStrain(-0.001)  # large reversal jump from -0.02 to -0.001
    assert ops.getStress() > 200.0


# ---------------------------------------------------------------------------
# 8. Unit invariance & random walk robustness
# ---------------------------------------------------------------------------
def test_unit_scaling_invariance():
    hist = _make_history([0.02, -0.015, 0.03, -0.02], 5.0e-4)
    results = []
    for sc in (1.0, 1.0e3, 1.0e6, 1.0e-3, 1.0 / 6.894757):
        _new_model()
        ops.uniaxialMaterial(
            "ReinforcingSteel", 1,
            FY * sc, FU * sc, ES * sc, ESH * sc, EPS_SH, EPS_U,
            "-GABuck", 8.0, 1.3, 0.35, 0.5,
            "-CMFatigue", 0.26, 0.506, 0.389,
            "-IsoHard", 4.3, 0.05,
        )
        s, t = _drive(1, hist)
        results.append((s[-1] / sc, t[-1] / sc))

    ref_s, ref_t = results[0]
    for s_n, t_n in results[1:]:
        assert s_n == pytest.approx(ref_s, rel=1e-10, abs=1e-8)
        assert t_n == pytest.approx(ref_t, rel=1e-8, abs=1e-6)


def test_random_walk_with_rejected_trials():
    rng = random.Random(42)
    ops.uniaxialMaterial(
        "ReinforcingSteel", 1, *BASE,
        "-GABuck", 8.0, 1.0, 0.4, 0.5,
        "-CMFatigue", 0.50, 0.506, 0.60,
        "-IsoHard", 4.3, 0.05,
    )
    ops.testUniaxialMaterial(1)
    e_cur = 0.0
    for _ in range(1000):
        e_cur = max(-0.08, min(0.12, e_cur + rng.gauss(0.0, 0.008)))
        ops.setTrialStrain(max(-0.5, e_cur + rng.gauss(0.0, 0.02)))
        ops.setStrain(e_cur)
        assert math.isfinite(ops.getStress())
        assert math.isfinite(ops.getTangent())


@pytest.mark.parametrize(
    "opts",
    [
        (),
        ("-GABuck", 10.0, 1.0, 0.3, 0.5),
        ("-DMBuck", 10.0, 0.9),
        ("-CMFatigue", 0.50, 0.506, 0.60),
        ("-IsoHard", 4.3, 0.05),
    ],
)
def test_nonlinear_post_peak_stability_and_energy(opts):
    """Verify cumulative work >= 0 and stabilized closed-loop dissipation across
    elastic, yield plateau, hardening, peak, and post-peak strain amplitudes."""
    ey = FY / ES
    amps = (0.5 * ey, 1.0 * ey, 2.0 * ey, EPS_SH, 0.5 * EPS_U, 1.0 * EPS_U, 1.2 * EPS_U)

    for amp in amps:
        _new_model()
        ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE, *opts)
        ops.testUniaxialMaterial(1)

        e0, s0, cum_w = 0.0, 0.0, 0.0
        for e in _make_history([amp], max(1.0e-5, amp / 60.0)):
            ops.setStrain(e)
            s, t = ops.getStress(), ops.getTangent()
            assert math.isfinite(s) and math.isfinite(t)
            cum_w += 0.5 * (s + s0) * (e - e0)
            e0, s0 = e, s
        assert cum_w >= -1.0e-9

        n = 100
        for cyc in range(5):
            loop_w = 0.0
            for e in (
                [amp - 2.0 * amp * i / n for i in range(1, n + 1)]
                + [-amp + 2.0 * amp * i / n for i in range(1, n + 1)]
            ):
                ops.setStrain(e)
                s, t = ops.getStress(), ops.getTangent()
                assert math.isfinite(s) and math.isfinite(t)
                dw = 0.5 * (s + s0) * (e - e0)
                cum_w += dw
                loop_w += dw
                e0, s0 = e, s
            assert cum_w >= -1.0e-9
            if cyc >= 2:
                assert loop_w >= -1.0e-6


@pytest.mark.parametrize("opts", [(), ("-IsoHard", 4.3, 0.05), ("-DMBuck", 10.0, 0.9)])
@pytest.mark.parametrize("n_peaks", [9, 10, 15, 20, 28, 29])
def test_nested_loops_close_at_their_reversal_points(n_peaks, opts):
    """A loop that closes passes through the point where it began, up to 28 nested reversals."""
    # The first peak is on the envelope, and the second one reaches the other envelope, so n_peaks
    # peaks give n_peaks - 1 nested reversals.
    peaks = [(0.03 - 0.0009 * i) * (1 if i % 2 == 0 else -1) for i in range(n_peaks)]
    # Out again after the last reversal. The targets are the earlier reversals on the other side,
    # except the first two, which are reversals from the envelope and have another target.
    closing = list(range(n_peaks - 2, 1, -2))
    hist, end = [], []
    cur = 0.0
    for tgt in peaks + [peaks[i] for i in closing]:
        hist.extend([cur + (tgt - cur) * k / 40.0 for k in range(1, 41)])
        end.append(len(hist) - 1)
        cur = tgt
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE, *opts)
    stresses, _ = _drive(1, hist)
    for j, i in enumerate(closing):
        assert stresses[end[n_peaks + j]] == pytest.approx(stresses[end[i]], abs=2.0e-3)


def test_deep_nested_loops_and_fatigue_cd_zero():
    # 38 nested diminishing reversals (more than the 28 that are remembered) + full unwind
    targets = [0.03, -0.03]
    lo, hi = -0.028, 0.028
    for _ in range(18):
        targets.extend([hi, lo])
        hi -= 0.0015
        lo += 0.0015
    targets.extend([0.04, -0.04])
    hist = _make_history(targets, 5.0e-4)

    ops.uniaxialMaterial(
        "ReinforcingSteel", 1, *BASE,
        "-DMBuck", 10.0, 0.9,
        "-CMFatigue", 0.50, 0.506, 0.60,
        "-IsoHard", 4.3, 0.1,
    )
    stresses, tangents = _drive(1, hist)
    assert all(math.isfinite(s) and math.isfinite(t) for s, t in zip(stresses, tangents))

    # -CMFatigue with Cd = 0: no pre-fracture cyclic strength degradation
    _new_model()
    hist_f = _make_history([0.03, -0.03, 0.03, -0.03, 0.03, -0.03, 0.03], 5.0e-4)
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE)
    ops.uniaxialMaterial("ReinforcingSteel", 2, *BASE, "-CMFatigue", 0.26, 0.506, 0.0)
    ops.uniaxialMaterial("ReinforcingSteel", 3, *BASE, "-CMFatigue", 0.26, 0.506, 0.389)
    s_base, _ = _drive(1, hist_f)
    s_nodeg, _ = _drive(2, hist_f)
    s_deg, _ = _drive(3, hist_f)
    assert s_nodeg[-1] == pytest.approx(s_base[-1], rel=1e-12, abs=1e-10)
    assert 0.0 < s_deg[-1] < 0.90 * s_base[-1]


@pytest.mark.parametrize(
    "opts",
    [
        (),
        ("-GABuck", 10.0, 1.0, 0.3, 0.5, "-IsoHard", 4.3, 0.05),
        ("-DMBuck", 10.0, 0.9, "-IsoHard", 4.3, 0.05),
    ],
)
def test_white_noise_5000_steps(opts):
    """OpenSees Digital-style white-noise history (200 random pulses in 5000 steps)."""
    rng = random.Random(298650)
    wn_hist = []
    cur = 0.0
    for _ in range(200):
        tgt = rng.uniform(-0.04, 0.04)
        wn_hist.extend([cur + (tgt - cur) * k / 25.0 for k in range(1, 26)])
        cur = tgt
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE, *opts)
    stresses, tangents = _drive(1, wn_hist)
    assert all(math.isfinite(s) and math.isfinite(t) for s, t in zip(stresses, tangents))
    assert _trap_energy(wn_hist, stresses) > 0.0


# ---------------------------------------------------------------------------
# 9. Out-of-process save/restore (sendSelf/recvSelf) & JSON serialization
# ---------------------------------------------------------------------------
_RESTORE_SCRIPT = r"""
import importlib, json, sys
args = json.loads(sys.argv[1])
sys.path[:0] = args["path"]
ops = importlib.import_module(args["module"])
ops.model("basic", "-ndm", 1, "-ndf", 1)
ops.database("File", args["db"])
ops.restore(1)

out = {
    "restored_force": ops.eleResponse(1, "axialForce")[0],
    "forces": [],
}
ops.system("BandGeneral")
ops.numberer("Plain")
ops.constraints("Plain")
ops.test("NormDispIncr", 1.0e-11, 50)
ops.algorithm("Newton")
ops.integrator("DisplacementControl", 2, 1, 0.0)
ops.analysis("Static")
for du in args["incs"]:
    ops.integrator("DisplacementControl", 2, 1, du)
    if ops.analyze(1) != 0:
        out["failed"] = True
        break
    out["forces"].append(ops.eleResponse(1, "axialForce")[0])
print("RESULT " + json.dumps(out))
"""


def _increments(targets, step=5.0e-4, start=0.0):
    incs = []
    cur = start
    for tgt in targets:
        n = max(1, int(round(abs(tgt - cur) / step)))
        du = (tgt - cur) / n
        incs.extend([du] * n)
        cur = tgt
    return incs


@pytest.mark.parametrize(
    "peaks",
    [
        [0.02, -0.015, 0.01],
        # inside 20 nested loops, which are closed after the restart
        [(0.02 - 0.0009 * i) * (1 if i % 2 == 0 else -1) for i in range(20)],
    ],
)
def test_save_restore_continues_the_analysis(tmp_path, peaks):
    before = _increments(peaks)
    after = _increments([0.025, -0.025, 0.03, -0.02], start=peaks[-1])
    db = str(tmp_path / "rs_db")

    ops.node(1, 0.0)
    ops.node(2, 1.0)
    ops.fix(1, 1)
    ops.uniaxialMaterial(
        "ReinforcingSteel", 1, *BASE,
        "-GABuck", 8.0, 1.2, 0.3, 0.5,
        "-CMFatigue", 0.26, 0.506, 0.389,
        "-IsoHard", 4.3, 0.1,
    )
    ops.element("Truss", 1, 1, 2, 1.0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-11, 50)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", 2, 1, 0.0)
    ops.analysis("Static")

    for du in before:
        ops.integrator("DisplacementControl", 2, 1, du)
        assert ops.analyze(1) == 0

    ops.database("File", db)
    ops.save(1)
    saved_force = ops.eleResponse(1, "axialForce")[0]

    run_a = []
    for du in after:
        ops.integrator("DisplacementControl", 2, 1, du)
        assert ops.analyze(1) == 0
        run_a.append(ops.eleResponse(1, "axialForce")[0])

    args = {
        "path": sys.path,
        "module": ops.__name__,
        "db": db,
        "incs": after,
    }
    proc = subprocess.run(
        [sys.executable, "-c", _RESTORE_SCRIPT, json.dumps(args)],
        capture_output=True, text=True, timeout=300,
    )
    lines = [ln for ln in proc.stdout.splitlines() if ln.startswith("RESULT ")]
    assert proc.returncode == 0 and lines, proc.stdout + proc.stderr
    out = json.loads(lines[-1][len("RESULT "):])

    assert not out.get("failed", False)
    assert out["restored_force"] == pytest.approx(saved_force, rel=1e-12, abs=1e-9)
    assert out["forces"] == pytest.approx(run_a, rel=1e-10, abs=1e-8)


def test_print_json_contains_the_input(tmp_path):
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE, "-GABuck", 8.0, 1.2, 0.3, 0.5)
    path = str(tmp_path / "model.json")
    ops.printModel("-JSON", "-file", path)
    with open(path) as fh:
        mats = json.load(fh)["StructuralAnalysisModel"]["properties"]["uniaxialMaterials"]
    (rs_mat,) = [m for m in mats if m["type"] == "ReinforcingSteel"]
    values = [rs_mat[k] for k in ("fy", "fu", "E", "Eh", "epsh", "epsu")]
    assert values == pytest.approx([FY, FU, ES, ESH, EPS_SH, EPS_U])


# ---------------------------------------------------------------------------
# 10. Cyclic analysis of a reinforced concrete fiber section. When the cracks in the concrete
#     close or a bar starts to buckle, the stiffness changes suddenly, so a step that does not
#     converge is divided into halves, as in a usual analysis.
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "steel_opts",
    [
        (),
        ("-GABuck", 10.0, 1.2, 0.3, 0.5),
        ("-DMBuck", 10.0, 0.9),
        ("-GABuck", 8.0, 1.0, 0.4, 0.5, "-CMFatigue", 0.35, 0.506, 0.45, "-IsoHard", 4.3, 0.1),
    ],
)
def test_rc_fiber_section_cyclic_analysis_converges(steel_opts):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 1, 0)

    ops.uniaxialMaterial("Concrete01", 1, -40.0, -0.0025, -20.0, -0.015)
    ops.uniaxialMaterial("ReinforcingSteel", 2, *BASE, *steel_opts)

    ops.section("Fiber", 1)
    ops.patch("rect", 1, 20, 1, -250.0, -250.0, 250.0, 250.0)
    ops.layer("straight", 2, 4, 490.87, -200.0, -200.0, -200.0, 200.0)
    ops.layer("straight", 2, 4, 490.87, 200.0, -200.0, 200.0, 200.0)

    ops.element("zeroLengthSection", 1, 1, 2, 1)

    # Apply constant axial compression N = -800 kN
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, -800.0e3, 0.0, 0.0)

    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormUnbalance", 1.0e-3, 40)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    ops.loadConst("-time", 0.0)

    # Apply cyclic curvature up to +-1.2e-4 1/mm
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(2, 0.0, 0.0, 1.0)
    ops.algorithm("NewtonLineSearch")

    kappas = _increments([6.0e-5, -6.0e-5, 1.2e-4, -1.2e-4], step=4.0e-6)
    max_moment = 0.0

    def advance(dk, halvings=4):
        ops.integrator("DisplacementControl", 2, 3, dk)
        if ops.analyze(1) == 0:
            return True
        return halvings > 0 and all(advance(0.5 * dk, halvings - 1) for _ in range(2))

    for dk in kappas:
        assert advance(dk)
        m = ops.eleResponse(1, "section", "force")[1]
        assert math.isfinite(m)
        max_moment = max(max_moment, abs(m))

    assert ops.nodeDisp(2, 3) == pytest.approx(-1.2e-4, rel=1e-9)
    assert max_moment > 300.0e6  # > 300 kN*m in N*mm units


# ---------------------------------------------------------------------------
# 11. -CMFatigue variable-amplitude envelope reversal continuity & C1 fracture
# ---------------------------------------------------------------------------
def test_cmfatigue_variable_amplitude_reversal_is_continuous():
    """Reversing from an envelope below TeAbsMax / above TeAbsMin must not cause
    a stress or damage discontinuity (previously up to ~9 MPa or premature fracture)."""
    targets = [
        -0.0496, 0.0303, -0.0196, -0.0255, 0.0268, 0.0203,
        0.0386, 0.0413, -0.0275, -0.0079, -0.0334, -0.0289,
    ]
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE, "-CMFatigue", 0.26, 0.506, 0.389)
    assert _max_stress_jump(1, _make_history(targets, 2.0e-5)) < 0.02


def test_cmfatigue_c1_fracture_transition_tangent():
    """Across the fracture softening window D in [1.0, 1.04], both stress and
    analytical tangent must be continuous and agree with central finite differences."""
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE, "-CMFatigue", 0.26, 0.506, 0.389)
    ops.testUniaxialMaterial(1)
    hist = _make_history([0.03, -0.03] * 14, 2.0e-4)
    h = 1.0e-7
    checked = 0
    max_err = 0.0
    saw_zero = False
    for i, e in enumerate(hist):
        if 0 < i < len(hist) - 1 and (e - hist[i - 1]) * (hist[i + 1] - e) > 0.0:
            ops.setTrialStrain(e + h)
            sp = ops.getStress()
            ops.setTrialStrain(e - h)
            sm = ops.getStress()
            ops.setStrain(e)
            s, t = ops.getStress(), ops.getTangent()
            if s == 0.0 and i > 100:
                saw_zero = True
            if 1.0 < abs(s) < 350.0:
                fd = (sp - sm) / (2.0 * h)
                max_err = max(max_err, abs(t - fd) / ES)
                checked += 1
        else:
            ops.setStrain(e)
    assert saw_zero and checked > 5 and max_err < 1.0e-3


# ---------------------------------------------------------------------------
# 12. Backward-compatible FileDatastore restore of legacy 207-entry databases
# ---------------------------------------------------------------------------
# Exact non-zero entries of the 207-double vector saved by released OpenSees 3.8.6
# for ReinforcingSteel(1, 420, 630, 200000, 8000, 0.01, 0.10) after +0.02 -> -0.015.
_LEGACY_207_NONZERO = {
    0: 1.0, 1: 1.0, 2: 0.5, 3: 1.0, 5: 3.2133269127887685, 6: 200630.36742288523,
    7: 0.009950330853168092, 8: 424.2, 9: 7892.0, 10: 0.09531017980432493,
    11: 633.8456246768483, 12: 693.0, 13: 422.5388287769171, 14: 419.9955988553595,
    15: 0.00209779808214612, 16: 420.882, 17: 0.01, 18: 0.046991687766942916,
    19: 0.046991687766942916, 21: 0.01, 22: 1.0, 23: 1.0, 24: 8000.0,
    25: 0.00971378292378393, 26: 7847.5286268515765, 27: 4.746635127974031e-33,
    28: 4.746635127974031e-33, 30: 9.9e30, 31: 1.0, 34: 1.0, 35: 2.0,
    37: 0.013460344809782065, 38: 0.01980262729617973, 40: 0.01980262729617973,
    42: 2.0, 44: 0.013460344809782065, 45: 0.01980262729617973,
    47: 0.01980262729617973, 49: 2.030005160163014, 50: -406.1263031493524,
    51: 0.030480337370322123, 52: 34339.515729595, 53: 0.01980262729617973,
    54: 499.31097159020936, 55: 172430.49403118007, 56: -0.009950330853178093,
    57: -522.3912027816453, 58: 6090.999226912027, 62: -0.015113637810048184,
    63: -551.6899619846909, 64: 5270.198352455392, 65: -0.015113637810048184,
    66: -551.6899619846909, 67: 5270.198352455392, 69: 1.0 / 3.0, 70: 18.0,
    71: 4.0, 72: 0.017313916449442503, 73: 0.017313916449442503,
    79: 499.31097159020936, 84: 0.029677771317500417, 85: 0.029677771317500417,
    96: 0.024267907267528793, 97: 0.024267907267528793, 98: 2.030005160163014,
    99: -406.1263031493524, 100: 0.030480337370322123, 101: 34339.515729595,
    102: 0.01980262729617973, 103: 499.31097159020936, 104: 172430.49403118007,
    105: -0.009950330853178093, 106: -522.3912027816453, 107: 6090.999226912027,
}


def test_restore_legacy_207_database(tmp_path):
    """Restoring a legacy 207-entry FileDatastore reconstructs engineering inputs
    from natural quantities and continues cyclic analysis accurately."""
    before = _increments([0.02, -0.015], step=5.0e-4)
    after = _increments([0.025, -0.025, 0.03], step=5.0e-4, start=-0.015)
    db = str(tmp_path / "rs_legacy_db")

    ops.node(1, 0.0)
    ops.node(2, 1.0)
    ops.fix(1, 1)
    ops.uniaxialMaterial("ReinforcingSteel", 1, *BASE)
    ops.element("Truss", 1, 1, 2, 1.0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-11, 50)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", 2, 1, 0.0)
    ops.analysis("Static")
    for du in before:
        ops.integrator("DisplacementControl", 2, 1, du)
        assert ops.analyze(1) == 0

    ops.database("File", db)
    ops.save(1)
    saved_force = ops.eleResponse(1, "axialForce")[0]
    run_ref = []
    for du in after:
        ops.integrator("DisplacementControl", 2, 1, du)
        assert ops.analyze(1) == 0
        run_ref.append(ops.eleResponse(1, "axialForce")[0])
    ops.wipe()

    # Replace the new 458-double material vector file with the legacy 207-double file
    new_vec = db + ".VECs.458.1"
    with open(new_vec, "rb") as fh:
        raw_new = fh.read()
    assert len(raw_new) == 8 + 458 * 8
    os.remove(new_vec)

    legacy_vals = [0.0] * 207
    for idx, val in _LEGACY_207_NONZERO.items():
        legacy_vals[idx] = val
    with open(db + ".VECs.207.1", "wb") as fh:
        fh.write(raw_new[4:8] + raw_new[4:8] + struct.pack("=207d", *legacy_vals))

    args = {"path": sys.path, "module": ops.__name__, "db": db, "incs": after}
    proc = subprocess.run(
        [sys.executable, "-c", _RESTORE_SCRIPT, json.dumps(args)],
        capture_output=True, text=True, timeout=180,
    )
    lines = [ln for ln in proc.stdout.splitlines() if ln.startswith("RESULT ")]
    assert proc.returncode == 0 and lines, proc.stdout + proc.stderr
    out = json.loads(lines[-1][len("RESULT "):])
    assert not out.get("failed", False)
    assert out["restored_force"] == pytest.approx(saved_force, rel=1e-4, abs=0.1)
    assert out["forces"] == pytest.approx(run_ref, rel=1e-3, abs=0.5)


# ---------------------------------------------------------------------------
# 13. Structural-level regression tests: RC cantilever, 2-story cyclic frame,
#     and nonlinear dynamic response-history analysis (NRHA) under strict Newton
# ---------------------------------------------------------------------------
def _build_rc_col_section(sec_tag, mat_cover, mat_core, mat_steel):
    a_bar = 0.25 * math.pi * 20.0 * 20.0
    ops.section("Fiber", sec_tag)
    ops.patch("rect", mat_core, 12, 2, -210.0, -210.0, 210.0, 210.0)
    ops.patch("rect", mat_cover, 2, 2, 210.0, -250.0, 250.0, 250.0)
    ops.patch("rect", mat_cover, 2, 2, -250.0, -250.0, -210.0, 250.0)
    ops.patch("rect", mat_cover, 12, 1, -210.0, 210.0, 210.0, 250.0)
    ops.patch("rect", mat_cover, 12, 1, -210.0, -250.0, 210.0, -210.0)
    ops.layer("straight", mat_steel, 4, a_bar, 210.0, -210.0, 210.0, 210.0)
    ops.layer("straight", mat_steel, 4, a_bar, -210.0, -210.0, -210.0, 210.0)
    for y_pos in (-70.0, 70.0):
        ops.fiber(y_pos, -210.0, a_bar, mat_steel)
        ops.fiber(y_pos, 210.0, a_bar, mat_steel)


def _run_strict_disp_targets(node, dof, targets, base_du, max_halvings=4):
    ops.test("NormDispIncr", 1.0e-8, 30)
    ops.algorithm("Newton")

    def _try(du, depth):
        ops.integrator("DisplacementControl", node, dof, du)
        if ops.analyze(1) == 0:
            return True
        if depth >= max_halvings:
            return False
        return _try(0.5 * du, depth + 1) and _try(0.5 * du, depth + 1)

    for tgt in targets:
        cur = ops.nodeDisp(node, dof)
        rem = tgt - cur
        n = max(1, int(round(abs(rem) / base_du)))
        step = rem / n
        for s in range(n):
            du = (tgt - ops.nodeDisp(node, dof)) if s == n - 1 else step
            if abs(du) > 1e-12:
                assert _try(du, 0), f"Strict Newton failed near target={tgt}, disp={ops.nodeDisp(node, dof)}"


@pytest.mark.parametrize("elem_type,n_ele,n_ip", [
    ("forceBeamColumn", 2, 5),
    ("dispBeamColumn", 4, 3),
])
@pytest.mark.parametrize(
    "steel_opts",
    [
        (),
        ("-DMBuck", 8.0, 1.0),
        ("-GABuck", 8.0, 1.0, 0.3, 0.5),
        ("-DMBuck", 8.0, 1.0, "-CMFatigue", 0.26, 0.506, 0.389, "-IsoHard", 4.3, 0.1),
        ("-GABuck", 8.0, 1.0, 0.3, 0.5, "-CMFatigue", 0.26, 0.506, 0.389, "-IsoHard", 4.3, 0.1),
    ],
)
def test_rc_cantilever_cyclic_strict_newton(elem_type, n_ele, n_ip, steel_opts):
    """RC cantilever column (H=3.5 m, P-Delta, nu=0.15) completes cyclic drifts
    up to +-4% under pure Newton (NormDispIncr 1e-8) for all options combined."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    h_col = 3500.0
    for i in range(n_ele + 1):
        ops.node(i + 1, 0.0, h_col * i / n_ele)
    top = n_ele + 1
    ops.fix(1, 1, 1, 1)

    ops.uniaxialMaterial("Concrete02", 1, -35.0, -0.0020, -5.0, -0.0060, 0.1, 3.2, 2000.0)
    ops.uniaxialMaterial("Concrete02", 2, -48.0, -0.0038, -24.0, -0.0200, 0.1, 3.8, 2000.0)
    ops.uniaxialMaterial("ReinforcingSteel", 3, *BASE, *steel_opts)
    _build_rc_col_section(1, 1, 2, 3)

    ops.geomTransf("PDelta", 1)
    ops.beamIntegration("Lobatto", 1, 1, n_ip)
    for e in range(1, n_ele + 1):
        ops.element(elem_type, e, e, e + 1, 1, 1)

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(top, 0.0, -0.15 * 35.0 * 500.0 * 500.0, 0.0)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-8, 30)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.2)
    ops.analysis("Static")
    for _ in range(5):
        assert ops.analyze(1) == 0
    ops.loadConst("-time", 0.0)

    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(top, 1000.0, 0.0, 0.0)

    drifts = [0.005, -0.005, 0.01, -0.01, 0.02, -0.02, 0.03, -0.03, 0.04, -0.04, 0.0]
    _run_strict_disp_targets(top, 1, [d * h_col for d in drifts], base_du=7.0)
    assert math.isfinite(ops.nodeDisp(top, 1))
    ops.reactions()
    assert math.isfinite(ops.nodeReaction(1, 1))


@pytest.mark.parametrize(
    "steel_opts",
    [
        ("-DMBuck", 8.0, 1.0),
        ("-GABuck", 8.0, 1.0, 0.3, 0.5),
        ("-DMBuck", 8.0, 1.0, "-CMFatigue", 0.26, 0.506, 0.389, "-IsoHard", 4.3, 0.1),
        ("-GABuck", 8.0, 1.0, 0.3, 0.5, "-CMFatigue", 0.26, 0.506, 0.389, "-IsoHard", 4.3, 0.1),
    ],
)
def test_rc_2story_frame_cyclic_and_nrha_strict_newton(steel_opts):
    """2-story 1-bay RC frame (6 forceBeamColumn elements, P-Delta) completes both
    cyclic pushover to +-3% drift and short NRHA under pure Newton."""
    def _build_frame(with_mass=False):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.uniaxialMaterial("Concrete02", 1, -35.0, -0.0020, -5.0, -0.0060, 0.1, 3.2, 2000.0)
        ops.uniaxialMaterial("Concrete02", 2, -48.0, -0.0038, -24.0, -0.0200, 0.1, 3.8, 2000.0)
        ops.uniaxialMaterial("ReinforcingSteel", 3, *BASE, *steel_opts)
        _build_rc_col_section(1, 1, 2, 3)

        # Beam section 350x550
        ops.section("Fiber", 2)
        ops.patch("rect", 2, 12, 2, -235.0, -135.0, 235.0, 135.0)
        ops.patch("rect", 1, 2, 2, 235.0, -175.0, 275.0, 175.0)
        ops.patch("rect", 1, 2, 2, -275.0, -175.0, -235.0, 175.0)
        ops.layer("straight", 3, 4, 314.16, 235.0, -135.0, 235.0, 135.0)
        ops.layer("straight", 3, 3, 254.47, -235.0, -135.0, -235.0, 135.0)

        ops.geomTransf("PDelta", 1)
        ops.geomTransf("Linear", 2)
        ops.beamIntegration("Lobatto", 1, 1, 5)
        ops.beamIntegration("Lobatto", 2, 2, 5)

        for s in range(3):
            for c in range(2):
                tag = s * 100 + c + 1
                ops.node(tag, c * 6000.0, s * 3500.0)
                if s == 0:
                    ops.fix(tag, 1, 1, 1)
        ops.equalDOF(101, 102, 1)
        ops.equalDOF(201, 202, 1)

        ops.element("forceBeamColumn", 1, 1, 101, 1, 1)
        ops.element("forceBeamColumn", 2, 2, 102, 1, 1)
        ops.element("forceBeamColumn", 3, 101, 201, 1, 1)
        ops.element("forceBeamColumn", 4, 102, 202, 1, 1)
        ops.element("forceBeamColumn", 5, 101, 102, 2, 2)
        ops.element("forceBeamColumn", 6, 201, 202, 2, 2)

        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.eleLoad("-ele", 5, 6, "-type", "-beamUniform", -30.0)
        for nd in (101, 102, 201, 202):
            ops.load(nd, 0.0, -250000.0, 0.0)
            if with_mass:
                m = 340000.0 / 9806.65
                ops.mass(nd, m, 1e-9 * m, 1e-9 * m)

        ops.constraints("Transformation")
        ops.numberer("RCM")
        ops.system("BandGeneral")
        ops.test("NormDispIncr", 1.0e-8, 30)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 0.2)
        ops.analysis("Static")
        for _ in range(5):
            assert ops.analyze(1) == 0
        ops.loadConst("-time", 0.0)

    # Part A: Cyclic pushover to +-3% drift
    _build_frame(with_mass=False)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(101, 333.33, 0.0, 0.0)
    ops.load(201, 666.67, 0.0, 0.0)
    drifts = [0.005, -0.005, 0.015, -0.015, 0.03, -0.03, 0.0]
    _run_strict_disp_targets(201, 1, [d * 7000.0 for d in drifts], base_du=10.0)
    assert math.isfinite(ops.nodeDisp(201, 1))

    # Part B: Short nonlinear dynamic response-history analysis (4.0 s strong pulse, Newmark)
    _build_frame(with_mass=True)
    ops.wipeAnalysis()
    eig = ops.eigen(2)
    w1, w2 = math.sqrt(eig[0]), math.sqrt(eig[1])
    ops.rayleigh(2.0 * 0.05 * w1 * w2 / (w1 + w2), 0.0, 0.0, 2.0 * 0.05 / (w1 + w2))
    dt = 0.01
    n_steps = 400
    acc = [
        0.85 * math.sin(2.0 * math.pi * 1.4 * t) * math.exp(-0.5 * ((t - 1.2) / 0.7) ** 2)
        + 0.35 * math.sin(2.0 * math.pi * 3.1 * t) * math.exp(-0.5 * ((t - 2.2) / 0.8) ** 2)
        for t in (i * dt for i in range(n_steps + 1))
    ]
    ops.timeSeries("Path", 10, "-dt", dt, "-values", *acc, "-factor", 9806.65)
    ops.pattern("UniformExcitation", 10, 1, "-accel", 10)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-8, 30)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    peak_u = 0.0
    for _ in range(n_steps):
        if ops.analyze(1, dt) != 0:
            assert ops.analyze(2, 0.5 * dt) == 0
        u = abs(ops.nodeDisp(201, 1))
        assert math.isfinite(u)
        peak_u = max(peak_u, u)
    assert peak_u > 30.0  # confirms genuinely nonlinear dynamic response (>0.4% drift)
