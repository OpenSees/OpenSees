/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */

// $Revision: 1.6 $
// $Date: 2006-08-28 17:40:32 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/uniaxial/ReinforcingSteel.cpp,v $

/* ****************************************************************** **
** THIS FILE WAS DEVELOPED AT UC DAVIS                                **
**                                                                    **
** Programmed by: Jon Mohle (jfmohle@ucdavis.edu)                     **
** Supervisor: Sashi Kunnath (skkunnath@ucdavis.edu)                  **
**                                                                    **
********************************************************************* */
// Written: Jon Mohle
// Created: October 2003
// Updated: January 2006
//
// Updated: January 2027
// Updated by: Marin Grubišić (University of Osijek, GRIT Engineering, Osijek, Croatia;
//             marin.grubisic@gfos.hr)
//   - buckling (-GABuck, -DMBuck): no stress jumps on unloading and reversal; beta is used in
//     -GABuck; -DMBuck follows equations (2) and (3) of Dhakal and Maekawa (2002)
//   - tangent: derivative of the stress for all options
//   - fatigue (-CMFatigue): fracture is decided on the trial state and stored on commit; damage is
//     continuous on sub-loop return and variable-amplitude envelope reversals (Te_env[2]); fracture
//     degradation over D in [1.0, 1.04] uses a C^1-smooth cubic Hermite ramp for Newton convergence
//   - isotropic hardening (-IsoHard): the plateau is shortened only when an envelope is left
//   - backbone: continuous for any length of the yield plateau, also without a plateau
//   - Menegotto-Pinto curves: unit-invariant safeguarded Newton solver with exact linear fallback
//   - sub-loops: 28 nested reversals are remembered instead of 8
//   - state: complete in getCopy, revertToLastCommit, revertToStart, versioned sendSelf/recvSelf
//     (with backward-compatible FileDatastore restoration of legacy 207-entry databases)
//   - input: optional values have defaults, and invalid values are rejected
//
// Description: This file contains the class implementation for
// ReinforcingSteel (Chang & Mander / Kunnath et al. 2009 natural-coordinate
// reinforcing bar model with Gomes-Appleton / Dhakal-Maekawa buckling,
// Coffin-Manson low-cycle fatigue, and diminishing yield plateau).

#include "ReinforcingSteel.h"
#include <Vector.h>
#include <Channel.h>
#include <elementAPI.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>

#ifdef RS_DIAGNOSTICS
#include <cstdlib>
namespace {
struct SetMPStats {
    long long calls          = 0;
    long long newtonSolved   = 0;
    long long totalIters     = 0;
    int       maxIters       = 0;
    long long fbZeroSpan     = 0;  // |Teb - Tea| <= 1e-12 or non-finite TEsec
    long long fbCollinear    = 0;  // TEsec not strictly between TEb and TEa
    long long fbExtremeA     = 0;  // a <= 1e-14 or a >= 1 - 1e-14
    long long fbTinyB        = 0;  // oneMinusAR <= 0 or b <= ZeroTol
    long long sub1e7Span     = 0;  // 1e-12 < |Teb - Tea| < 1e-7 (previously forced linear)
    long long rClamped       = 0;  // TR <= Rmin raised to Rmin*1.001 + 0.01
    double    maxRelResG     = 0.0;
    double    maxEndStressRe = 0.0;
    double    maxEndSlopeRe  = 0.0;
    bool      registered     = false;
};
static SetMPStats g_setMPStats;
static void dumpSetMPStats() {
    if (g_setMPStats.calls == 0)
        return;
    const double meanIter = (g_setMPStats.newtonSolved > 0)
        ? static_cast<double>(g_setMPStats.totalIters) / g_setMPStats.newtonSolved
        : 0.0;
    std::fprintf(stderr,
        "[RS_DIAGNOSTICS SetMP] calls=%lld solved=%lld mean_iters=%.3f max_iters=%d "
        "fb_zero_span=%lld fb_collinear=%lld fb_extreme_a=%lld fb_tiny_b=%lld "
        "sub_1e7_span=%lld r_clamped=%lld max_res_g=%.3e max_end_stress_rel=%.3e max_end_slope_rel=%.3e\n",
        g_setMPStats.calls, g_setMPStats.newtonSolved, meanIter, g_setMPStats.maxIters,
        g_setMPStats.fbZeroSpan, g_setMPStats.fbCollinear, g_setMPStats.fbExtremeA,
        g_setMPStats.fbTinyB, g_setMPStats.sub1e7Span, g_setMPStats.rClamped,
        g_setMPStats.maxRelResG, g_setMPStats.maxEndStressRe, g_setMPStats.maxEndSlopeRe);
}
}  // namespace
#endif

namespace {
constexpr double kThreePi = 9.4247779607693797153879301498385;  // 3 * pi

// Versioned serialization format: 86 scalars (including formatVersion at the end)
// plus 12 arrays of reversal memory.
constexpr int kFormatVersion  = 1;
constexpr int kNumSent        = 86 + 12 * (LastRule_RS / 2 + 1);
constexpr int kLegacyLastRule = 20;
constexpr int kLegacySize     = 75 + 12 * (kLegacyLastRule / 2 + 1);  // 207 (OpenSees 2006-2026)

// Helper to optionally read one double argument without consuming a flag token.
bool tryReadOptionalDouble(double &outVal) {
    if (OPS_GetNumRemainingInputArgs() <= 0)
        return false;
    int oldRem = OPS_GetNumRemainingInputArgs();
    int numData = 1;
    double val = 0.0;
    if (OPS_GetDoubleInput(&numData, &val) < 0) {
        if (OPS_GetNumRemainingInputArgs() < oldRem)
            OPS_ResetCurrentInputArg(-1);
        return false;
    }
    outVal = val;
    return true;
}
}  // namespace

void *OPS_ReinforcingSteel()
{
    int numdata = OPS_GetNumRemainingInputArgs();
    if (numdata < 7) {
        opserr << "WARNING insufficient arguments\n";
        opserr << "uniaxialMaterial ReinforcingSteel ";
        opserr << "tag? fy? fu? Es? Esh? esh? eult? ";
        opserr << "<-GABuck lsr? beta? r? gama?> <-DMBuck lsr? <alpha?>> ";
        opserr << "<-CMFatigue Cf? alpha? Cd?> <-MPCurveParams R1? R2? R3?> ";
        opserr << "<-IsoHard <a1? <limit?>>>\n";
        return 0;
    }

    int tag = 0;
    numdata = 1;
    if (OPS_GetIntInput(&numdata, &tag) < 0) {
        opserr << "WARNING invalid tag for ReinforcingSteel\n";
        return 0;
    }

    double data[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    numdata = 6;
    if (OPS_GetDoubleInput(&numdata, data) < 0) {
        opserr << "WARNING invalid double data for ReinforcingSteel\n";
        return 0;
    }

    const double fy_in   = data[0];
    const double fu_in   = data[1];
    const double Es_in   = data[2];
    const double Esh_in  = data[3];
    double       esh_in  = data[4];
    const double eult_in = data[5];

    for (int i = 0; i < 6; ++i) {
        if (!std::isfinite(data[i])) {
            opserr << "WARNING non-finite input parameter in ReinforcingSteel\n";
            return 0;
        }
    }
    if (fy_in <= 0.0 || Es_in <= 0.0) {
        opserr << "WARNING ReinforcingSteel requires fy > 0 and Es > 0\n";
        return 0;
    }
    if (fu_in < fy_in) {
        opserr << "WARNING ReinforcingSteel requires fu >= fy\n";
        return 0;
    }
    if (Esh_in < 0.0 || Esh_in >= Es_in) {
        opserr << "WARNING ReinforcingSteel requires 0 <= Esh < Es\n";
        return 0;
    }
    const double ey_in = fy_in / Es_in;
    if (esh_in < ey_in) {
        if (esh_in < ey_in - 1.0e-12)
            opserr << "WARNING ReinforcingSteel " << tag << ": esh < fy/Es; using esh = fy/Es = "
                   << ey_in << " (no yield plateau)\n";
        esh_in = ey_in;
    }
    if (eult_in <= esh_in) {
        opserr << "WARNING ReinforcingSteel requires eult > esh\n";
        return 0;
    }

    int buckModel = 0;
    double gabuckdata[4]  = {0.0, 1.0, 1.0, 0.5};
    double dmbuckdata[2]  = {0.0, 1.0};
    double fatiguedata[3] = {0.0, 0.0, 0.0};
    double mpdata[3]      = {1.0 / 3.0, 18.0, 4.0};
    double isodata[2]     = {0.0, 0.01};

    while (OPS_GetNumRemainingInputArgs() > 0) {
        const char *type = OPS_GetString();

        if (strcmp(type, "-GABuck") == 0) {
            numdata = OPS_GetNumRemainingInputArgs();
            if (numdata < 4) {
                opserr << "WARNING insufficient optional arguments for -GABuck\n";
                opserr << "Want: <-GABuck lsr? beta? r? gama?>\n";
                return 0;
            }
            if (buckModel == 2) {
                opserr << "WARNING ReinforcingSteel: both -DMBuck and -GABuck specified; using -GABuck\n";
            }
            buckModel = 1;
            numdata = 4;
            if (OPS_GetDoubleInput(&numdata, gabuckdata) < 0) {
                opserr << "WARNING invalid double data for -GABuck\n";
                return 0;
            }
            if (!std::isfinite(gabuckdata[0]) || !std::isfinite(gabuckdata[1]) ||
                !std::isfinite(gabuckdata[2]) || !std::isfinite(gabuckdata[3]) ||
                gabuckdata[0] < 0.0 || gabuckdata[1] <= 0.0 ||
                gabuckdata[2] < 0.0 || gabuckdata[2] > 1.0 || gabuckdata[3] < 0.0) {
                opserr << "WARNING invalid -GABuck parameters (require lsr >= 0, beta > 0, 0 <= r <= 1, gama >= 0)\n";
                return 0;
            }

        } else if (strcmp(type, "-DMBuck") == 0) {
            numdata = OPS_GetNumRemainingInputArgs();
            if (numdata < 1) {
                opserr << "WARNING insufficient optional arguments for -DMBuck\n";
                opserr << "Want: <-DMBuck lsr? <alpha?>>\n";
                return 0;
            }
            if (buckModel == 1) {
                opserr << "WARNING ReinforcingSteel: both -GABuck and -DMBuck specified; using -DMBuck\n";
            }
            buckModel = 2;
            numdata = 1;
            if (OPS_GetDoubleInput(&numdata, &dmbuckdata[0]) < 0) {
                opserr << "WARNING invalid slenderness ratio lsr for -DMBuck\n";
                return 0;
            }
            dmbuckdata[1] = 1.0;  // documented default when alpha is omitted
            double optAlpha = 1.0;
            if (tryReadOptionalDouble(optAlpha)) {
                dmbuckdata[1] = optAlpha;
            }
            if (!std::isfinite(dmbuckdata[0]) || !std::isfinite(dmbuckdata[1]) || dmbuckdata[0] < 0.0) {
                opserr << "WARNING invalid -DMBuck parameters (require lsr >= 0)\n";
                return 0;
            }
            if (dmbuckdata[1] < 0.75 || dmbuckdata[1] > 1.0) {
                opserr << "WARNING alpha usually is between 0.75 and 1.0\n";
                return 0;
            }

        } else if (strcmp(type, "-CMFatigue") == 0) {
            numdata = OPS_GetNumRemainingInputArgs();
            if (numdata < 3) {
                opserr << "WARNING insufficient optional arguments for -CMFatigue\n";
                opserr << "Want: <-CMFatigue Cf? alpha? Cd?>\n";
                return 0;
            }
            numdata = 3;
            if (OPS_GetDoubleInput(&numdata, fatiguedata) < 0) {
                opserr << "WARNING invalid double data for -CMFatigue\n";
                return 0;
            }
            if (!std::isfinite(fatiguedata[0]) || !std::isfinite(fatiguedata[1]) ||
                !std::isfinite(fatiguedata[2]) || fatiguedata[0] < 0.0 || fatiguedata[2] < 0.0) {
                opserr << "WARNING invalid -CMFatigue parameters (require Cf >= 0, Cd >= 0)\n";
                return 0;
            }
            if (fatiguedata[0] > 0.0 && fatiguedata[1] <= 0.0) {
                opserr << "WARNING invalid -CMFatigue parameter alpha (require alpha > 0 when Cf > 0)\n";
                return 0;
            }

        } else if (strcmp(type, "-MPCurveParams") == 0) {
            numdata = OPS_GetNumRemainingInputArgs();
            if (numdata < 3) {
                opserr << "WARNING insufficient optional arguments for -MPCurveParams\n";
                opserr << "Want: <-MPCurveParams R1? R2? R3?>\n";
                return 0;
            }
            numdata = 3;
            if (OPS_GetDoubleInput(&numdata, mpdata) < 0) {
                opserr << "WARNING invalid double data for -MPCurveParams\n";
                return 0;
            }
            if (!std::isfinite(mpdata[0]) || !std::isfinite(mpdata[1]) ||
                !std::isfinite(mpdata[2]) || mpdata[0] < 0.0 || mpdata[1] <= 0.0 || mpdata[2] < 0.0) {
                opserr << "WARNING invalid -MPCurveParams parameters (require R1 >= 0, R2 > 0, R3 >= 0)\n";
                return 0;
            }

        } else if (strcmp(type, "-IsoHard") == 0) {
            // Documented defaults when -IsoHard is given: a1 = 4.3, limit = 0.01
            isodata[0] = 4.3;
            isodata[1] = 0.01;
            double optA1 = 4.3;
            if (tryReadOptionalDouble(optA1)) {
                isodata[0] = optA1;
                double optLim = 0.01;
                if (tryReadOptionalDouble(optLim)) {
                    isodata[1] = optLim;
                }
            }
            if (!std::isfinite(isodata[0]) || !std::isfinite(isodata[1]) ||
                isodata[0] < 0.0 || isodata[1] <= 0.0 || isodata[1] > 1.0) {
                opserr << "WARNING invalid -IsoHard parameters (require a1 >= 0 and 0 < limit <= 1)\n";
                return 0;
            }

        } else {
            opserr << "WARNING did not recognize optional flag: " << type << "\n";
            opserr << "Possible Optional Flags: ";
            opserr << "<-GABuck> <-DMBuck> <-CMFatigue> <-MPCurveParams> <-IsoHard>\n";
            return 0;
        }
    }

    double slen = 0.0, betaVal = 1.0;
    if (buckModel == 1) {
        slen    = gabuckdata[0];
        betaVal = gabuckdata[1];
    } else if (buckModel == 2) {
        slen    = dmbuckdata[0];
        betaVal = dmbuckdata[1];
    }

    UniaxialMaterial *theMaterial = new ReinforcingSteel(
        tag, fy_in, fu_in, Es_in, Esh_in, esh_in, eult_in,
        buckModel, slen, betaVal, gabuckdata[2], gabuckdata[3],
        fatiguedata[0], fatiguedata[1], fatiguedata[2],
        mpdata[0], mpdata[1], mpdata[2],
        isodata[0], isodata[1]);

    if (theMaterial == 0) {
        opserr << "WARNING could not create uniaxialMaterial of type ReinforcingSteel\n";
        return 0;
    }

    return theMaterial;
}

ReinforcingSteel::ReinforcingSteel(int tag, double fy_, double fsu_, double Es_, double Esh_,
                                   double esh_, double esu_, int buckModel, double slenderness,
                                   double alpha, double r, double gama, double Fatigue1,
                                   double Fatigue2, double Degrade, double rc1, double rc2,
                                   double rc3, double A1, double HardLim)
  : UniaxialMaterial(tag, MAT_TAG_ReinforcingSteel),
    Energy(0.0), CEngStrain(0.0), CEngStress(0.0),
    ZeroTol(1.0E-14),
    reduction(0.0),
    fsu_fraction(gama),
    beta(alpha),
    TBarFailed(0), CBarFailed(0),
    Esp(0.0), eyp(0.0), fyp(0.0), esup(0.0), Esup(0.0), TH(), H0(),
    fy(fy_), fsu(fsu_), Es(Es_), Esh(Esh_), esh(esh_), esu(esu_),
    a1(A1), hardLim(HardLim), THardFact(1.0), CHardFact(1.0), TRevFact(1.0), CRevFact(1.0),
    TFatDamage(0.0), CFatDamage(0.0),
    LDratio(slenderness), Fat1(Fatigue1), Fat2(1.0), Deg1(0.0),
    useFatigue(false), BuckleModel(buckModel),
    TDamageRate(0.0), CDamageRate(0.0),
    RC1(rc1), RC2(rc2), RC3(rc3),
    TR(0.0), Tfch(0.0), TQ(0.0), TEsec(0.0),
    Tea(0.0), Tfa(0.0), TEa(0.0), Teb(0.0), Tfb(0.0), TEb(0.0),
    Tre(0.0), Cre(0.0),
    TBranchNum(0), TBranchMem(0),
    Teo_p(0.0), Teo_n(0.0), Temax(0.0), Temin(0.0),
    TeAbsMax(0.0), TeAbsMin(0.0), TeCumPlastic(0.0), TeCross(0.0),
    CBranchNum(0),
    Ceo_p(0.0), Ceo_n(0.0), Cemax(0.0), Cemin(0.0),
    CeAbsMax(0.0), CeAbsMin(0.0), CeCumPlastic(0.0), CeCross(0.0),
    TStrain(0.0), TStress(0.0), TTangent(0.0),
    CStrain(0.0), CStress(0.0), CTangent(0.0)
{
    if (r >= 0.0 && r <= 1.0)
        reduction = r;
    else if (r < 0.0)
        reduction = 0.0;
    else
        reduction = 1.0;

    if (hardLim <= 0.0) hardLim = 0.01;
    if (hardLim > 1.0)  hardLim = 1.0;

    // Safeguard esh >= fy/Es for direct C++ construction
    const double ey_eng = fy / Es;
    if (esh < ey_eng)
        esh = ey_eng;

    if (Fatigue1 <= 0.0 || Fatigue2 <= 0.0) {
        useFatigue = false;
        Fat1 = 9.9e30;
        Fat2 = 1.0;
        Deg1 = 0.0;
    } else {
        useFatigue = true;
        Fat1 = Fatigue1;
        Fat2 = 1.0 / Fatigue2;
        if (Degrade > 0.0)
            Deg1 = std::pow(Fat1 / Degrade, Fat2);
        else
            Deg1 = 0.0;
    }

    // Initial yield point in natural (true) stress-strain coordinates
    eyp = std::log(1.0 + fy / Es);
    fyp = fy * (1.0 + fy / Es);
    Esp = fyp / eyp;

    // Ultimate strain and post-peak slope in natural stress-strain coordinates
    esup = std::log(1.0 + esu);
    Esup = fsu * (1.0 + esu);

    this->revertToStart();
}

ReinforcingSteel::ReinforcingSteel(int tag)
  : UniaxialMaterial(tag, MAT_TAG_ReinforcingSteel),
    Energy(0.0), CEngStrain(0.0), CEngStress(0.0),
    ZeroTol(1.0E-14),
    reduction(1.0), fsu_fraction(0.5), beta(1.0),
    TBarFailed(0), CBarFailed(0),
    Esp(0.0), eyp(0.0), fyp(0.0), esup(0.0), Esup(0.0), TH(), H0(),
    fy(0.0), fsu(0.0), Es(0.0), Esh(0.0), esh(0.0), esu(0.0),
    a1(0.0), hardLim(0.01), THardFact(1.0), CHardFact(1.0), TRevFact(1.0), CRevFact(1.0),
    TFatDamage(0.0), CFatDamage(0.0),
    LDratio(0.0), Fat1(9.9e30), Fat2(1.0), Deg1(0.0),
    useFatigue(false), BuckleModel(0),
    TDamageRate(0.0), CDamageRate(0.0),
    RC1(1.0 / 3.0), RC2(18.0), RC3(4.0),
    TR(0.0), Tfch(0.0), TQ(0.0), TEsec(0.0),
    Tea(0.0), Tfa(0.0), TEa(0.0), Teb(0.0), Tfb(0.0), TEb(0.0),
    Tre(0.0), Cre(0.0),
    TBranchNum(0), TBranchMem(0),
    Teo_p(0.0), Teo_n(0.0), Temax(0.0), Temin(0.0),
    TeAbsMax(0.0), TeAbsMin(0.0), TeCumPlastic(0.0), TeCross(0.0),
    CBranchNum(0),
    Ceo_p(0.0), Ceo_n(0.0), Cemax(0.0), Cemin(0.0),
    CeAbsMax(0.0), CeAbsMin(0.0), CeCumPlastic(0.0), CeCross(0.0),
    TStrain(0.0), TStress(0.0), TTangent(0.0),
    CStrain(0.0), CStress(0.0), CTangent(0.0)
{
    for (int i = 0; i <= LastRule_RS / 2; ++i) {
        T_ePlastic[i] = 0.0;
        C_ePlastic[i] = 0.0;
        CR[i]         = 0.0;
        Cfch[i]       = 0.0;
        CQ[i]         = 0.0;
        CEsec[i]      = 0.0;
        Cea[i]        = 0.0;
        Cfa[i]        = 0.0;
        CEa[i]        = 0.0;
        Ceb[i]        = 0.0;
        Cfb[i]        = 0.0;
        CEb[i]        = 0.0;
    }
    Te_env[0]  = Te_env[1]  = 0.0;
    Ce_env[0]  = Ce_env[1]  = 0.0;
    Tfa_env[0] = Tfa_env[1] = 0.0;
    Cfa_env[0] = Cfa_env[1] = 0.0;
}

ReinforcingSteel::~ReinforcingSteel()
{
}

// Shorten the yield plateau (-IsoHard). PlasticStrain is the plastic strain summed over all half
// cycles, including the one that leads to the target of the new branch. The plastic strain that
// was already used on the backbone itself, in tension or compression, does not count.
void
ReinforcingSteel::updateHardeningLocation(double PlasticStrain)
{
    if (a1 <= 0.0)
        return;

    // Tension and compression envelope plastic strains (both positive magnitude)
    const double pBranchStrain_t = Temax - Backbone_f(Temax) / Esp;
    const double pBranchStrain_c = Temin - Backbone_f(Temin) / Esp;  // Temin <= 0, f <= 0
    double ep = 0.0;
    if (pBranchStrain_t > -pBranchStrain_c)
        ep = PlasticStrain - pBranchStrain_t;
    else
        ep = PlasticStrain + pBranchStrain_c;

    THardFact = 1.0 - a1 * ep;
    if (THardFact < hardLim) THardFact = hardLim;
    if (THardFact > 1.0)     THardFact = 1.0;
    TH = hardeningAt(THardFact);
}

// Plateau and hardening part of the backbone if only the given fraction of the plateau remains
ReinforcingSteel::Hardening
ReinforcingSteel::hardeningAt(double factor) const
{
    Hardening H;
    const double ey_loc = std::exp(eyp) - 1.0;
    const double fy_loc = fyp / (1.0 + ey_loc);
    const double eshLoc = factor * (esh - ey_loc) + ey_loc;

    // Strain-hardening onset in natural coordinates
    H.eshp = std::log(1.0 + eshLoc);
    H.fshp = fy_loc * (1.0 + eshLoc);

    // Natural ultimate stress parameter: at esup, f_nat = fsup + (esup - eshp)*Esup = Esup
    H.fsup = Esup - (esup - H.eshp) * Esup;

    // Natural initial strain-hardening slope minus Esup
    H.Eshp = Esh * (1.0 + eshLoc) * (1.0 + eshLoc) + H.fshp - Esup;

    // Power-law exponent p = Eshp*(esup - eshp)/(fsup - fshp).
    // Concave-down hardening peaking at (esup, Esup) requires fsup > fshp and p >= 1.
    // For low Esh / bilinear / elastic-perfectly-plastic inputs (p < 1 or fsup <= fshp),
    // degrade smoothly to linear hardening in natural space to prevent infinite tangent at esup.
    const double dEpsHard = esup - H.eshp;
    const double dSigHard = H.fsup - H.fshp;
    if (dSigHard > ZeroTol * fyp && H.Eshp > 0.0 && dEpsHard > ZeroTol) {
        H.p = H.Eshp * dEpsHard / dSigHard;
        if (H.p < 1.0) {
            H.p    = 1.0;
            H.Eshp = dSigHard / dEpsHard;
        }
    } else {
        H.p    = 1.0;
        H.Eshp = (dEpsHard > ZeroTol) ? ((Esup - H.fshp) / dEpsHard - Esup) : 0.0;
        H.fsup = H.fshp;
    }

    const double E_hard0 = (H.fsup > H.fshp) ? (H.Eshp + Esup) : ((Esup - H.fshp) / dEpsHard);

    // Line approached by the elastic part of the curve: the yield plateau, or the initial
    // hardening tangent if there is no plateau
    const bool noPlateau = (H.eshp - eyp <= 1.0e-8);
    H.Eypp = noPlateau ? E_hard0 : (H.fshp - fyp) / (H.eshp - eyp);
    H.fint = fyp - H.Eypp * eyp;

    // Quadratic transition [eshpa, eshpb] from the plateau line to the hardening curve, with
    // continuous stress and tangent
    if (noPlateau || E_hard0 <= H.Eypp + 1.0e-12 * Esp) {
        H.eshpa = H.eshp;
        H.eshpb = H.eshp;
        H.Eshpb = E_hard0;
        return H;
    }

    // The transition ends at eshp + delta. If it would start too close to the yield strain, delta is
    // halved and the start is calculated again.
    double delta = std::min(0.0002, 0.25 * dEpsHard);
    const double minEshpa = eyp + 0.25 * (H.eshp - eyp);

    for (int iter = 0; iter < 25; ++iter) {
        const double e1 = H.eshp + delta;
        const double r  = (esup - e1) / dEpsHard;
        double f1 = 0.0;
        double E1 = 0.0;
        if (H.fsup > H.fshp) {
            f1 = H.fshp + delta * Esup + (H.fsup - H.fshp) * (1.0 - std::pow(r, H.p));
            E1 = (H.p == 1.0) ? (H.Eshp + Esup) : (H.Eshp * std::pow(r, H.p - 1.0) + Esup);
        } else {
            const double slope = (Esup - H.fshp) / dEpsHard;
            f1 = H.fshp + delta * slope;
            E1 = slope;
        }

        const double denom = E1 - H.Eypp;
        if (denom <= 1.0e-12 * Esp) {
            H.eshpa = H.eshp;
            H.eshpb = H.eshp;
            H.Eshpb = E1;
            return H;
        }

        // Exact C0 + C1 match at e1:
        //   f_quad(e) = (E1 - Eypp)*(e - eshpa)^2 / (2*(e1 - eshpa)) + e*Eypp + fint
        //   f_quad(e1) = f1  =>  e1 - eshpa = 2*(f1 - (e1*Eypp + fint)) / (E1 - Eypp)
        const double excess = f1 - (e1 * H.Eypp + H.fint);
        const double candEshpa = e1 - 2.0 * excess / denom;

        if (excess > 0.0 && candEshpa > minEshpa && candEshpa < e1) {
            H.eshpa = candEshpa;
            H.eshpb = e1;
            H.Eshpb = E1;
            return H;
        }
        delta *= 0.5;
    }

    // Fallback if plateau is too narrow for quadratic blending
    H.eshpa = H.eshp;
    H.eshpb = H.eshp;
    H.Eshpb = E_hard0;
    return H;
}

/***************** material state determination methods ***********/
// The trial state is always calculated from the last committed state, so the result does not depend
// on earlier trial strains of the same step. Order: natural strain, branch rules (stress without
// buckling and fatigue), fracture.
int
ReinforcingSteel::setTrialStrain(double strain, double /*strainRate*/)
{
    // Start from the last committed state
    this->revertToLastCommit();

    if (!std::isfinite(strain)) {
        opserr << "WARNING ReinforcingSteel::setTrialStrain - non-finite trial strain\n";
        return -1;
    }

    if (strain < -0.95) {
        opserr << "WARNING ReinforcingSteel::setTrialStrain - large trial compressive strain (< -0.95)\n";
        return -1;
    }

    TStrain = std::log(1.0 + strain);

    if (TBarFailed) {
        TBranchNum = -1;
        TStress    = 0.0;
        TTangent   = 0.0;
        return 0;
    }

    if (TStrain == CStrain)
        return 0;

    // First strain: start on the tension or the compression envelope
    if (TBranchNum == 0) {
        if (TStrain > 0.0) TBranchNum = 1;
        if (TStrain < 0.0) TBranchNum = 2;
    }

    TDamageRate = 0.0;
    int res = 0;
    res = BranchDriver(res);

    // Evaluate fatigue failure in trial state only (never permanently mutating committed state)
    if (res == 0 && useFatigue) {
        const double sf = scalefactor();
        if (sf <= 0.0) {
            TBarFailed        = 1;
            TBranchNum        = -1;
            TStress           = 0.0;
            TTangent          = 0.0;
            TDamageRate       = 0.0;
        }
    }

    if (!std::isfinite(TStress) || !std::isfinite(TTangent)) {
        opserr << "WARNING ReinforcingSteel::setTrialStrain - non-finite stress or tangent\n";
        return -1;
    }

    return (res == 0) ? 0 : -1;
}

double
ReinforcingSteel::getStrain(void)
{
    return std::exp(TStrain) - 1.0;
}

// Engineering stress: stress of the rules, reduced by buckling and then by fatigue, and divided by
// 1 + strain
double
ReinforcingSteel::getStress(void)
{
    if (TBarFailed)
        return 0.0;

    double tempstr = TStress;
    switch (BuckleModel) {
    case 1:
        tempstr = Buckled_stress_Gomes(TStrain, TStress);
        break;
    case 2:
        tempstr = Buckled_stress_Dhakal(TStrain, TStress);
        break;
    default:
        break;
    }

    const double scfact = scalefactor();
    if (scfact <= 0.0)
        return 0.0;

    const double tempOut = tempstr * scfact / std::exp(TStrain);
    if (!std::isfinite(tempOut))
        opserr << "WARNING bad stress in ReinforcingSteel::getStress\n";

    return tempOut;
}

// Derivative of getStress() with respect to the engineering strain, on the present branch
double
ReinforcingSteel::getTangent(void)
{
    if (TBarFailed)
        return 0.0;

    double tempstr = TStress;
    double taTan   = TTangent;
    switch (BuckleModel) {
    case 1:
        tempstr = Buckled_stress_Gomes(TStrain, TStress);
        taTan   = Buckled_mod_Gomes(TStrain, TStress, TTangent);
        break;
    case 2:
        tempstr = Buckled_stress_Dhakal(TStrain, TStress);
        taTan   = Buckled_mod_Dhakal(TStrain, TStress, TTangent);
        break;
    default:
        break;
    }

    const double scfact = scalefactor();
    if (scfact <= 0.0)
        return 0.0;

    // Engineering stress: sigma = tempstr * scfact * exp(-TStrain)
    // d(sigma)/d(eps) = [(taTan - tempstr)*scfact + tempstr*d(scfact)/d(TStrain)] * exp(-2*TStrain)
    const double dScfact = scalefactorDeriv();
    const double expEps  = std::exp(TStrain);
    const double tempOut = ((taTan - tempstr) * scfact + tempstr * dScfact) / (expEps * expEps);

    if (!std::isfinite(tempOut))
        opserr << "WARNING bad tangent in ReinforcingSteel::getTangent\n";

    return tempOut;
}

double
ReinforcingSteel::getInitialTangent(void)
{
    return Esp;
}

/***************** path dependent behavior methods ***********/
int
ReinforcingSteel::commitState(void)
{
    // Compute engineering strain energy increment using true engineering stress/strain
    const double engStrain = this->getStrain();
    const double engStress = this->getStress();
    Energy += 0.5 * (engStress + CEngStress) * (engStrain - CEngStrain);
    CEngStrain = engStrain;
    CEngStress = engStress;

    // Index of the present curve in the arrays of committed curves
    if (TBranchNum <= 1)
        TBranchMem = 0;
    else
        TBranchMem = (TBranchNum + 1) / 2;

    for (int i = 0; i <= LastRule_RS / 2; ++i)
        C_ePlastic[i] = T_ePlastic[i];

    CFatDamage = TFatDamage;
    // Report the fracture once, and only for a committed state
    if (TBarFailed && !CBarFailed)
        opserr << "WARNING ReinforcingSteel " << this->getTag()
               << ": bar fractured by low-cycle fatigue at strain " << engStrain << endln;
    CBarFailed  = TBarFailed;
    CDamageRate = TDamageRate;

    CBranchNum   = TBranchNum;
    Ceo_p        = Teo_p;
    Ceo_n        = Teo_n;
    Cemax        = Temax;
    Cemin        = Temin;
    CeAbsMax     = TeAbsMax;
    CeAbsMin     = TeAbsMin;
    CeCumPlastic = TeCumPlastic;
    CeCross      = TeCross;
    CHardFact    = THardFact;
    CRevFact     = TRevFact;
    Cre          = Tre;
    Ce_env[0]    = Te_env[0];
    Ce_env[1]    = Te_env[1];
    Cfa_env[0]   = Tfa_env[0];
    Cfa_env[1]   = Tfa_env[1];

    // Store the curve of the present branch; the curves of the outer branches stay in the arrays
    if (TBranchNum > 2) {
        CR[TBranchMem]    = TR;
        Cfch[TBranchMem]  = Tfch;
        CQ[TBranchMem]    = TQ;
        CEsec[TBranchMem] = TEsec;
        Cea[TBranchMem]   = Tea;
        Cfa[TBranchMem]   = Tfa;
        CEa[TBranchMem]   = TEa;
        Ceb[TBranchMem]   = Teb;
        Cfb[TBranchMem]   = Tfb;
        CEb[TBranchMem]   = TEb;
    }

    CStrain  = TStrain;
    CStress  = TStress;
    CTangent = TTangent;

    return 0;
}

int
ReinforcingSteel::revertToLastCommit(void)
{
    for (int i = 0; i <= LastRule_RS / 2; ++i)
        T_ePlastic[i] = C_ePlastic[i];

    TFatDamage = CFatDamage;
    TBarFailed = CBarFailed;

    TBranchNum   = CBranchNum;
    TBranchMem   = (TBranchNum <= 1) ? 0 : (TBranchNum + 1) / 2;
    Teo_p        = Ceo_p;
    Teo_n        = Ceo_n;
    Temax        = Cemax;
    Temin        = Cemin;
    TeAbsMax     = CeAbsMax;
    TeAbsMin     = CeAbsMin;
    TeCumPlastic = CeCumPlastic;
    TeCross      = CeCross;
    TRevFact = CRevFact;
    if (THardFact != CHardFact) {
        THardFact = CHardFact;
        TH        = hardeningAt(THardFact);
    }
    Tre          = Cre;
    Te_env[0]    = Ce_env[0];
    Te_env[1]    = Ce_env[1];
    Tfa_env[0]   = Cfa_env[0];
    Tfa_env[1]   = Cfa_env[1];

    TDamageRate  = CDamageRate;

    // Restore the curve of the committed branch
    if (TBranchNum > 2)
        SetPastCurve(TBranchNum);

    TStrain  = CStrain;
    TStress  = CStress;
    TTangent = CTangent;

    return 0;
}

int
ReinforcingSteel::revertToStart(void)
{
    Energy     = 0.0;
    CEngStrain = 0.0;
    CEngStress = 0.0;
    TBarFailed = 0;
    CBarFailed = 0;

    THardFact = 1.0;
    CHardFact = 1.0;
    TRevFact  = 1.0;
    CRevFact  = 1.0;
    H0 = hardeningAt(1.0);
    TH = H0;

    for (int i = 0; i <= LastRule_RS / 2; ++i) {
        C_ePlastic[i] = 0.0;
        T_ePlastic[i] = 0.0;
        CR[i]         = 0.0;
        Cfch[i]       = 0.0;
        CQ[i]         = 0.0;
        CEsec[i]      = 0.0;
        Cea[i]        = 0.0;
        Cfa[i]        = 0.0;
        CEa[i]        = 0.0;
        Ceb[i]        = 0.0;
        Cfb[i]        = 0.0;
        CEb[i]        = 0.0;
    }

    Te_env[0]  = Te_env[1]  = 0.0;
    Ce_env[0]  = Ce_env[1]  = 0.0;
    Tfa_env[0] = Tfa_env[1] = 0.0;
    Cfa_env[0] = Cfa_env[1] = 0.0;

    TR    = 0.0;
    Tfch  = 0.0;
    TQ    = 0.0;
    TEsec = 0.0;
    Tea   = 0.0;
    Tfa   = 0.0;
    TEa   = 0.0;
    Teb   = 0.0;
    Tfb   = 0.0;
    TEb   = 0.0;
    Tre   = 0.0;
    Cre   = 0.0;

    CBranchNum   = 0;
    TBranchNum   = 0;
    TBranchMem   = 0;
    Ceo_p        = 0.0;
    Teo_p        = 0.0;
    Ceo_n        = 0.0;
    Teo_n        = 0.0;
    Cemax        = 0.0;
    Temax        = 0.0;
    Cemin        = 0.0;
    Temin        = 0.0;
    CeAbsMax     = 0.0;
    TeAbsMax     = 0.0;
    CeAbsMin     = 0.0;
    TeAbsMin     = 0.0;
    TeCumPlastic = 0.0;
    CeCumPlastic = 0.0;
    TeCross      = 0.0;
    CeCross      = 0.0;

    TDamageRate = 0.0;
    CDamageRate = 0.0;

    CStrain  = 0.0;
    TStrain  = 0.0;
    CStress  = 0.0;
    TStress  = 0.0;
    CTangent = Esp;
    TTangent = Esp;

    CFatDamage = 0.0;
    TFatDamage = 0.0;

    return 0;
}

UniaxialMaterial *
ReinforcingSteel::getCopy(void)
{
    ReinforcingSteel *theCopy = new ReinforcingSteel(this->getTag());

    theCopy->Energy       = Energy;
    theCopy->CEngStrain   = CEngStrain;
    theCopy->CEngStress   = CEngStress;
    theCopy->ZeroTol      = ZeroTol;
    theCopy->reduction    = reduction;
    theCopy->fsu_fraction = fsu_fraction;
    theCopy->beta         = beta;
    theCopy->TBarFailed   = TBarFailed;
    theCopy->CBarFailed   = CBarFailed;

    theCopy->Esp  = Esp;
    theCopy->eyp  = eyp;
    theCopy->fyp  = fyp;
    theCopy->esup = esup;
    theCopy->Esup = Esup;
    theCopy->TH   = TH;
    theCopy->H0   = H0;

    theCopy->fy  = fy;
    theCopy->fsu = fsu;
    theCopy->Es  = Es;
    theCopy->Esh = Esh;
    theCopy->esh = esh;
    theCopy->esu = esu;

    theCopy->a1        = a1;
    theCopy->hardLim   = hardLim;
    theCopy->THardFact = THardFact;
    theCopy->CHardFact = CHardFact;
    theCopy->TRevFact  = TRevFact;
    theCopy->CRevFact  = CRevFact;

    theCopy->TFatDamage        = TFatDamage;
    theCopy->CFatDamage        = CFatDamage;
    theCopy->LDratio           = LDratio;
    theCopy->Fat1              = Fat1;
    theCopy->Fat2              = Fat2;
    theCopy->Deg1              = Deg1;
    theCopy->useFatigue        = useFatigue;
    theCopy->BuckleModel       = BuckleModel;
    theCopy->TDamageRate       = TDamageRate;
    theCopy->CDamageRate       = CDamageRate;

    theCopy->TBranchMem   = TBranchMem;
    theCopy->TBranchNum   = TBranchNum;
    theCopy->Teo_p        = Teo_p;
    theCopy->Teo_n        = Teo_n;
    theCopy->Temax        = Temax;
    theCopy->Temin        = Temin;
    theCopy->TeAbsMax     = TeAbsMax;
    theCopy->TeAbsMin     = TeAbsMin;
    theCopy->TeCumPlastic = TeCumPlastic;
    theCopy->TeCross      = TeCross;

    theCopy->CBranchNum   = CBranchNum;
    theCopy->Ceo_p        = Ceo_p;
    theCopy->Ceo_n        = Ceo_n;
    theCopy->Cemax        = Cemax;
    theCopy->Cemin        = Cemin;
    theCopy->CeAbsMax     = CeAbsMax;
    theCopy->CeAbsMin     = CeAbsMin;
    theCopy->CeCumPlastic = CeCumPlastic;
    theCopy->CeCross      = CeCross;

    for (int i = 0; i <= LastRule_RS / 2; ++i) {
        theCopy->C_ePlastic[i] = C_ePlastic[i];
        theCopy->T_ePlastic[i] = T_ePlastic[i];
        theCopy->CR[i]         = CR[i];
        theCopy->Cfch[i]       = Cfch[i];
        theCopy->CQ[i]         = CQ[i];
        theCopy->CEsec[i]      = CEsec[i];
        theCopy->Cea[i]        = Cea[i];
        theCopy->Cfa[i]        = Cfa[i];
        theCopy->CEa[i]        = CEa[i];
        theCopy->Ceb[i]        = Ceb[i];
        theCopy->Cfb[i]        = Cfb[i];
        theCopy->CEb[i]        = CEb[i];
    }

    theCopy->Te_env[0]  = Te_env[0];
    theCopy->Te_env[1]  = Te_env[1];
    theCopy->Ce_env[0]  = Ce_env[0];
    theCopy->Ce_env[1]  = Ce_env[1];
    theCopy->Tfa_env[0] = Tfa_env[0];
    theCopy->Tfa_env[1] = Tfa_env[1];
    theCopy->Cfa_env[0] = Cfa_env[0];
    theCopy->Cfa_env[1] = Cfa_env[1];

    theCopy->TR    = TR;
    theCopy->Tfch  = Tfch;
    theCopy->TQ    = TQ;
    theCopy->TEsec = TEsec;
    theCopy->Tea   = Tea;
    theCopy->Tfa   = Tfa;
    theCopy->TEa   = TEa;
    theCopy->Teb   = Teb;
    theCopy->Tfb   = Tfb;
    theCopy->TEb   = TEb;

    theCopy->Tre = Tre;
    theCopy->Cre = Cre;

    theCopy->CStrain  = CStrain;
    theCopy->CStress  = CStress;
    theCopy->CTangent = CTangent;
    theCopy->TStrain  = TStrain;
    theCopy->TStress  = TStress;
    theCopy->TTangent = TTangent;

    theCopy->RC1 = RC1;
    theCopy->RC2 = RC2;
    theCopy->RC3 = RC3;

    return theCopy;
}

// The values must be written here and read in recvSelf() in the same order. If a value is added,
// change kNumSent as well; both functions check the count.
int
ReinforcingSteel::sendSelf(int cTag, Channel &theChannel)
{
    Vector data(kNumSent);
    int index = 0;

    data(index++) = this->getTag();
    data(index++) = Energy;
    data(index++) = CEngStrain;
    data(index++) = CEngStress;
    data(index++) = ZeroTol;
    data(index++) = reduction;
    data(index++) = fsu_fraction;
    data(index++) = beta;
    data(index++) = TBarFailed;
    data(index++) = CBarFailed;

    data(index++) = Esp;
    data(index++) = eyp;
    data(index++) = fyp;
    data(index++) = esup;
    data(index++) = Esup;

    data(index++) = fy;
    data(index++) = fsu;
    data(index++) = Es;
    data(index++) = Esh;
    data(index++) = esh;
    data(index++) = esu;

    data(index++) = a1;
    data(index++) = hardLim;
    data(index++) = THardFact;
    data(index++) = CHardFact;
    data(index++) = TRevFact;
    data(index++) = CRevFact;

    data(index++) = TFatDamage;
    data(index++) = CFatDamage;
    data(index++) = LDratio;
    data(index++) = Fat1;
    data(index++) = Fat2;
    data(index++) = Deg1;
    data(index++) = useFatigue ? 1.0 : 0.0;
    data(index++) = BuckleModel;
    data(index++) = TDamageRate;
    data(index++) = CDamageRate;

    data(index++) = TBranchMem;
    data(index++) = TBranchNum;
    data(index++) = Teo_p;
    data(index++) = Teo_n;
    data(index++) = Temax;
    data(index++) = Temin;
    data(index++) = TeAbsMax;
    data(index++) = TeAbsMin;
    data(index++) = TeCumPlastic;
    data(index++) = TeCross;

    data(index++) = CBranchNum;
    data(index++) = Ceo_p;
    data(index++) = Ceo_n;
    data(index++) = Cemax;
    data(index++) = Cemin;
    data(index++) = CeAbsMax;
    data(index++) = CeAbsMin;
    data(index++) = CeCumPlastic;
    data(index++) = CeCross;

    data(index++) = TR;
    data(index++) = Tfch;
    data(index++) = TQ;
    data(index++) = TEsec;
    data(index++) = Tea;
    data(index++) = Tfa;
    data(index++) = TEa;
    data(index++) = Teb;
    data(index++) = Tfb;
    data(index++) = TEb;

    data(index++) = Tre;
    data(index++) = Cre;

    data(index++) = Te_env[0];
    data(index++) = Te_env[1];
    data(index++) = Ce_env[0];
    data(index++) = Ce_env[1];
    data(index++) = Tfa_env[0];
    data(index++) = Tfa_env[1];
    data(index++) = Cfa_env[0];
    data(index++) = Cfa_env[1];

    data(index++) = CStrain;
    data(index++) = CStress;
    data(index++) = CTangent;
    data(index++) = TStrain;
    data(index++) = TStress;
    data(index++) = TTangent;

    data(index++) = RC1;
    data(index++) = RC2;
    data(index++) = RC3;

    for (int i = 0; i <= LastRule_RS / 2; ++i) {
        data(index++) = C_ePlastic[i];
        data(index++) = T_ePlastic[i];
        data(index++) = CR[i];
        data(index++) = Cfch[i];
        data(index++) = CQ[i];
        data(index++) = CEsec[i];
        data(index++) = Cea[i];
        data(index++) = Cfa[i];
        data(index++) = CEa[i];
        data(index++) = Ceb[i];
        data(index++) = Cfb[i];
        data(index++) = CEb[i];
    }

    data(index++) = kFormatVersion;

    if (index != data.Size()) {
        opserr << "ReinforcingSteel::sendSelf() wrong vector size\n";
        return -1;
    }

    int res = theChannel.sendVector(this->getDbTag(), cTag, data);
    if (res < 0)
        opserr << "ReinforcingSteel::sendSelf() - failed to send data\n";

    return res;
}

int
ReinforcingSteel::recvLegacySelf(const Vector &legacy)
{
    if (legacy.Size() != kLegacySize)
        return -1;

    // Exact field layout of OpenSees 2006-2026 ReinforcingSteel::sendSelf() (LastRule_RS = 20,
    // 72 scalars at indices 0..71, 11*12 = 132 array entries at indices 72..203, 3 unused zeros).
    int index = 0;
    const int tagVal = static_cast<int>(legacy(index++));  // [0]
    reduction        = legacy(index++);                    // [1]
    fsu_fraction     = legacy(index++);                    // [2]
    beta             = legacy(index++);                    // [3]
    const int failed = static_cast<int>(legacy(index++));  // [4] theBarFailed
    index++;                                               // [5] p (recomputed)
    Esp              = legacy(index++);                    // [6]
    index++;                                               // [7] eshp (recomputed)
    index++;                                               // [8] fshp (recomputed)
    index++;                                               // [9] Eshp (recomputed)
    esup             = legacy(index++);                    // [10]
    index++;                                               // [11] fsup (recomputed)
    Esup             = legacy(index++);                    // [12]
    index++;                                               // [13] Eypp (recomputed)
    index++;                                               // [14] fint (recomputed)
    eyp              = legacy(index++);                    // [15]
    fyp              = legacy(index++);                    // [16]
    esh              = legacy(index++);                    // [17]
    CeCumPlastic     = legacy(index++);                    // [18]
    TeCumPlastic     = legacy(index++);                    // [19]
    a1               = legacy(index++);                    // [20]
    hardLim          = legacy(index++);                    // [21]
    THardFact        = legacy(index++);                    // [22]
    CHardFact        = legacy(index++);                    // [23]
    Esh              = legacy(index++);                    // [24]
    index++;                                               // [25] eshpa (recomputed)
    index++;                                               // [26] Eshpb (recomputed)
    TFatDamage       = legacy(index++);                    // [27]
    CFatDamage       = legacy(index++);                    // [28]
    LDratio          = legacy(index++);                    // [29]
    Fat1             = legacy(index++);                    // [30]
    Fat2             = legacy(index++);                    // [31]
    Deg1             = legacy(index++);                    // [32]
    BuckleModel      = static_cast<int>(legacy(index++));  // [33]
    TBranchMem       = static_cast<int>(legacy(index++));  // [34]
    TBranchNum       = static_cast<int>(legacy(index++));  // [35]
    Teo_p            = legacy(index++);                    // [36]
    Teo_n            = legacy(index++);                    // [37]
    Temax            = legacy(index++);                    // [38]
    Temin            = legacy(index++);                    // [39]
    TeAbsMax         = legacy(index++);                    // [40]
    TeAbsMin         = legacy(index++);                    // [41]
    CBranchNum       = static_cast<int>(legacy(index++));  // [42]
    Ceo_p            = legacy(index++);                    // [43]
    Ceo_n            = legacy(index++);                    // [44]
    Cemax            = legacy(index++);                    // [45]
    Cemin            = legacy(index++);                    // [46]
    CeAbsMax         = legacy(index++);                    // [47]
    CeAbsMin         = legacy(index++);                    // [48]
    TR               = legacy(index++);                    // [49]
    Tfch             = legacy(index++);                    // [50]
    TQ               = legacy(index++);                    // [51]
    TEsec            = legacy(index++);                    // [52]
    Tea              = legacy(index++);                    // [53]
    Tfa              = legacy(index++);                    // [54]
    TEa              = legacy(index++);                    // [55]
    Teb              = legacy(index++);                    // [56]
    Tfb              = legacy(index++);                    // [57]
    TEb              = legacy(index++);                    // [58]
    const double re0 = legacy(index++);                    // [59] re
    index++;                                               // [60] rE1 (unused)
    index++;                                               // [61] rE2 (unused)
    CStrain          = legacy(index++);                    // [62]
    CStress          = legacy(index++);                    // [63]
    CTangent         = legacy(index++);                    // [64]
    TStrain          = legacy(index++);                    // [65]
    TStress          = legacy(index++);                    // [66]
    TTangent         = legacy(index++);                    // [67]
    index++;                                               // [68] BackStress (unused)
    RC1              = legacy(index++);                    // [69]
    RC2              = legacy(index++);                    // [70]
    RC3              = legacy(index++);                    // [71]

    if (!std::isfinite(eyp) || !std::isfinite(fyp) || !std::isfinite(esup) ||
        !std::isfinite(Esup) || eyp <= 0.0 || fyp <= 0.0 || esup <= 0.0 || Esup <= 0.0) {
        opserr << "ReinforcingSteel::recvSelf() - invalid natural backbone parameters in legacy database\n";
        this->setTag(0);
        return -1;
    }

    this->setTag(tagVal);
    ZeroTol    = 1.0E-14;
    TBarFailed = failed;
    CBarFailed = failed;

    // Reconstruct engineering parameters unambiguously from natural coordinates:
    //   eyp = ln(1 + fy/Es), fyp = fy*(1 + fy/Es), esup = ln(1 + esu), Esup = fsu*(1 + esu)
    const double ey_rec = std::expm1(eyp);
    fy  = fyp * std::exp(-eyp);
    Es  = (ey_rec > 0.0) ? (fy / ey_rec) : Esp;
    esu = std::expm1(esup);
    fsu = Esup * std::exp(-esup);
    if (esh < fy / Es)
        esh = fy / Es;
    if (hardLim <= 0.0) hardLim = 0.01;
    if (hardLim > 1.0)  hardLim = 1.0;

    // Original constructor disabled fatigue via Fat1 = 9.9e30, Fat2 = 1.0, Deg1 = 0.0
    useFatigue  = (std::isfinite(Fat1) && Fat1 > 0.0 && Fat1 < 1.0e20 &&
                   std::isfinite(Fat2) && Fat2 > 0.0);
    TDamageRate = 0.0;
    CDamageRate = 0.0;
    TRevFact    = CHardFact;
    CRevFact    = CHardFact;
    Tre         = re0;
    Cre         = re0;

    for (int i = 0; i <= LastRule_RS / 2; ++i) {
        if (i <= kLegacyLastRule / 2) {
            C_ePlastic[i] = legacy(index++);
            T_ePlastic[i] = legacy(index++);
            CR[i]         = legacy(index++);
            Cfch[i]       = legacy(index++);
            CQ[i]         = legacy(index++);
            CEsec[i]      = legacy(index++);
            Cea[i]        = legacy(index++);
            Cfa[i]        = legacy(index++);
            CEa[i]        = legacy(index++);
            Ceb[i]        = legacy(index++);
            Cfb[i]        = legacy(index++);
            CEb[i]        = legacy(index++);
        } else {
            C_ePlastic[i] = 0.0;
            T_ePlastic[i] = 0.0;
            CR[i]         = 0.0;
            Cfch[i]       = 0.0;
            CQ[i]         = 0.0;
            CEsec[i]      = 0.0;
            Cea[i]        = 0.0;
            Cfa[i]        = 0.0;
            CEa[i]        = 0.0;
            Ceb[i]        = 0.0;
            Cfb[i]        = 0.0;
            CEb[i]        = 0.0;
        }
    }

    H0 = hardeningAt(1.0);
    TH = hardeningAt(THardFact);

    // Reconstruct fields absent from the 207-entry legacy vector from committed envelope extremes
    Te_env[0]  = Ce_env[0]  = CeAbsMax;
    Te_env[1]  = Ce_env[1]  = CeAbsMin;
    Tfa_env[0] = Cfa_env[0] = (CeAbsMax > 0.0) ? Backbone_f(CeAbsMax - Ceo_p, TH) : 0.0;
    Tfa_env[1] = Cfa_env[1] = (CeAbsMin < 0.0) ? Backbone_f(CeAbsMin - Ceo_n, TH) : 0.0;

    CeCross = 0.0;
    if (BuckleModel != 0 && CeAbsMax > eyp) {
        const double fPeak = Backbone_f(CeAbsMax - Ceo_p, H0);
        CeCross = std::max(0.0, CeAbsMax - fPeak / Esp);
    }
    TeCross = CeCross;

    Energy     = 0.0;
    CEngStrain = std::exp(CStrain) - 1.0;
    CEngStress = this->getStress();

    static bool warnedLegacy = false;
    if (!warnedLegacy) {
        opserr << "ReinforcingSteel::recvSelf() - restored legacy 207-entry database; "
               << "engineering parameters (fy, fu, Es, esu) reconstructed from natural state, "
               << "Energy reset to 0 (earlier FileDatastore size-mismatch messages can be ignored)\n";
        warnedLegacy = true;
    }
    if (CBranchNum != 0 && (BuckleModel != 0 || useFatigue)) {
        static bool warnedHistory = false;
        if (!warnedHistory) {
            opserr << "WARNING ReinforcingSteel::recvSelf() - legacy database did not store "
                   << "buckling zero-stress crossing (TeCross) or envelope reversal origins (Te_env); "
                   << "approximated from committed envelope extremes for active buckled/fatigued bars\n";
            warnedHistory = true;
        }
    }

    return 0;
}

int
ReinforcingSteel::recvSelf(int cTag, Channel &theChannel,
                           FEM_ObjectBroker & /*theBroker*/)
{
    Vector data(kNumSent);
    int res = theChannel.recvVector(this->getDbTag(), cTag, data);

    if (res < 0 && theChannel.isDatastore() == 1) {
        Vector legacy(kLegacySize);
        res = theChannel.recvVector(this->getDbTag(), cTag, legacy);
        if (res == 0)
            return this->recvLegacySelf(legacy);
    }

    if (res < 0) {
        opserr << "ReinforcingSteel::recvSelf() - failed to receive data\n";
        this->setTag(0);
        return res;
    }

    const int ver = static_cast<int>(data(kNumSent - 1));
    if (ver != kFormatVersion) {
        opserr << "ReinforcingSteel::recvSelf() - unknown format version: " << ver << "\n";
        this->setTag(0);
        return -1;
    }

    int index = 0;
    this->setTag(static_cast<int>(data(index++)));
    Energy       = data(index++);
    CEngStrain   = data(index++);
    CEngStress   = data(index++);
    ZeroTol      = data(index++);
    reduction    = data(index++);
    fsu_fraction = data(index++);
    beta         = data(index++);
    TBarFailed   = static_cast<int>(data(index++));
    CBarFailed   = static_cast<int>(data(index++));

    Esp  = data(index++);
    eyp  = data(index++);
    fyp  = data(index++);
    esup = data(index++);
    Esup = data(index++);

    fy  = data(index++);
    fsu = data(index++);
    Es  = data(index++);
    Esh = data(index++);
    esh = data(index++);
    esu = data(index++);

    a1        = data(index++);
    hardLim   = data(index++);
    THardFact = data(index++);
    CHardFact = data(index++);
    TRevFact  = data(index++);
    CRevFact  = data(index++);

    TFatDamage        = data(index++);
    CFatDamage        = data(index++);
    LDratio           = data(index++);
    Fat1              = data(index++);
    Fat2              = data(index++);
    Deg1              = data(index++);
    useFatigue        = (data(index++) != 0.0);
    BuckleModel       = static_cast<int>(data(index++));
    TDamageRate       = data(index++);
    CDamageRate       = data(index++);

    TBranchMem   = static_cast<int>(data(index++));
    TBranchNum   = static_cast<int>(data(index++));
    Teo_p        = data(index++);
    Teo_n        = data(index++);
    Temax        = data(index++);
    Temin        = data(index++);
    TeAbsMax     = data(index++);
    TeAbsMin     = data(index++);
    TeCumPlastic = data(index++);
    TeCross      = data(index++);

    CBranchNum   = static_cast<int>(data(index++));
    Ceo_p        = data(index++);
    Ceo_n        = data(index++);
    Cemax        = data(index++);
    Cemin        = data(index++);
    CeAbsMax     = data(index++);
    CeAbsMin     = data(index++);
    CeCumPlastic = data(index++);
    CeCross      = data(index++);

    TR    = data(index++);
    Tfch  = data(index++);
    TQ    = data(index++);
    TEsec = data(index++);
    Tea   = data(index++);
    Tfa   = data(index++);
    TEa   = data(index++);
    Teb   = data(index++);
    Tfb   = data(index++);
    TEb   = data(index++);

    Tre = data(index++);
    Cre = data(index++);

    Te_env[0]  = data(index++);
    Te_env[1]  = data(index++);
    Ce_env[0]  = data(index++);
    Ce_env[1]  = data(index++);
    Tfa_env[0] = data(index++);
    Tfa_env[1] = data(index++);
    Cfa_env[0] = data(index++);
    Cfa_env[1] = data(index++);

    CStrain  = data(index++);
    CStress  = data(index++);
    CTangent = data(index++);
    TStrain  = data(index++);
    TStress  = data(index++);
    TTangent = data(index++);

    RC1 = data(index++);
    RC2 = data(index++);
    RC3 = data(index++);

    for (int i = 0; i <= LastRule_RS / 2; ++i) {
        C_ePlastic[i] = data(index++);
        T_ePlastic[i] = data(index++);
        CR[i]         = data(index++);
        Cfch[i]       = data(index++);
        CQ[i]         = data(index++);
        CEsec[i]      = data(index++);
        Cea[i]        = data(index++);
        Cfa[i]        = data(index++);
        CEa[i]        = data(index++);
        Ceb[i]        = data(index++);
        Cfb[i]        = data(index++);
        CEb[i]        = data(index++);
    }

    index++;  // kFormatVersion already validated above

    if (index != data.Size()) {
        opserr << "ReinforcingSteel::recvSelf() wrong vector size\n";
        return -1;
    }

    H0 = hardeningAt(1.0);
    TH = hardeningAt(THardFact);

    return res;
}

void
ReinforcingSteel::Print(OPS_Stream &s, int flag)
{
    if (flag == OPS_PRINT_PRINTMODEL_MATERIAL) {
        s << "ReinforcingSteel, tag: " << this->getTag() << endln;
        s << "  N2p: " << CFatDamage << endln;
    }

    if (flag == 3) {
        s << CStrain << "  " << CStress << "  " << CTangent << endln;
    }

    if (flag == OPS_PRINT_PRINTMODEL_JSON) {
        s << "\t\t\t{";
        s << "\"name\": \"" << this->getTag() << "\", ";
        s << "\"type\": \"ReinforcingSteel\", ";
        s << "\"E\": " << Es << ", ";
        s << "\"Eh\": " << Esh << ", ";
        s << "\"fy\": " << fy << ", ";
        s << "\"fu\": " << fsu << ", ";
        s << "\"epsh\": " << esh << ", ";
        s << "\"epsu\": " << esu << "}";
    }
}

/*****************************************************************************************/
/*************************     Base Menegotto-Pinto Equation       ***********************/
/*****************************************************************************************/
// Curve of branches 3 and higher, from point a (Tea, Tfa, TEa) to point b (Teb, Tfb, TEb):
//
//   f = fa + Ea*(e - ea)*(Q + (1 - Q)/(1 + x^R)^(1/R)),   x = |Ea*(e - ea)/(fch - fa)|
//
// A rule sets the two points, then R (SetTRp or SetTRn) and the chord slope TEsec, calls
// clampMPSlopes(), and SetMP() finds Q and fch.

// The curve needs TEb < TEsec < TEa. If the chord is outside this range, adjust the end slope.
void
ReinforcingSteel::clampMPSlopes(void)
{
    if (TEsec < TEb)
        TEb = TEsec * 0.999;
    if (TEsec > TEa)
        TEa = TEsec * 1.001;
}

// Find Q and fch so that the curve passes through point b with the slope TEb. With
// a = 1/(1 + x^R)^(1/R) at point b, the two conditions are
//   stress:  Esec/Ea = Q + (1 - Q)*a
//   slope:   Eb/Ea   = Q + (1 - Q)*a^(R+1)
// Without Q they give one equation for a, which is solved below; Q and fch follow from a.
// If there is no such curve, a straight line with the chord slope is used (Q = 1).
int
ReinforcingSteel::SetMP()
{
#ifdef RS_DIAGNOSTICS
    if (!g_setMPStats.registered) {
        std::atexit(dumpSetMPStats);
        g_setMPStats.registered = true;
    }
    ++g_setMPStats.calls;
#endif

    // Degenerate zero-width span or invalid/collinear slopes -> exact linear segment
    const double span = std::fabs(Teb - Tea);
    if (span <= 1.0E-12 || !std::isfinite(TEsec)) {
#ifdef RS_DIAGNOSTICS
        ++g_setMPStats.fbZeroSpan;
#endif
        TEa  = std::isfinite(TEsec) ? TEsec : Esp;
        TQ   = 1.0;
        Tfch = Tfb;
        return 0;
    }
#ifdef RS_DIAGNOSTICS
    if (span < 1.0E-7)
        ++g_setMPStats.sub1e7Span;
#endif

    const double denomA = TEa - TEsec;
    const double numerB = TEsec - TEb;

    // If TEsec is not strictly between TEb and TEa (or nearly linear), use exact straight line
    if (denomA <= 1.0e-12 * std::fabs(TEa) || numerB <= 1.0e-12 * std::fabs(TEa)) {
#ifdef RS_DIAGNOSTICS
        ++g_setMPStats.fbCollinear;
#endif
        TEa  = TEsec;
        TQ   = 1.0;
        Tfch = Tfb;
        return 0;
    }

    // Dimensionless equation: g(a) = a * (1 - a^R) / (1 - a) = Rmin,  a in (0, 1)
    // g(a) is strictly increasing on (0, 1) from g(0) = 0 to g(1^-) = R, so a unique root
    // exists whenever R > Rmin > 0. The equation does not depend on the stress units.
    const double Rmin = numerB / denomA;
    // If Rmin >= 1e6, TEsec is within 1e-6*(TEsec - TEb) of TEa (essentially collinear);
    // no well-conditioned MP curve with R <= 1e6 exists, so use the exact linear segment.
    if (!std::isfinite(Rmin) || Rmin >= 1.0e6) {
#ifdef RS_DIAGNOSTICS
        ++g_setMPStats.fbCollinear;
#endif
        TEa  = TEsec;
        TQ   = 1.0;
        Tfch = Tfb;
        return 0;
    }
    if (!std::isfinite(TR) || TR > 1.0e6)
        TR = 1.0e6;
    if (TR <= Rmin) {
#ifdef RS_DIAGNOSTICS
        ++g_setMPStats.rClamped;
#endif
        TR = Rmin * 1.001 + 0.01;
        if (TR > 1.0e6)
            TR = std::min(1.0e6, Rmin * 1.0001 + 1.0e-3);
    }
    if (TR < 0.01)
        TR = 0.01;
    if (!std::isfinite(TR) || TR <= Rmin) {
#ifdef RS_DIAGNOSTICS
        ++g_setMPStats.fbCollinear;
#endif
        TEa  = TEsec;
        TQ   = 1.0;
        Tfch = Tfb;
        return 0;
    }

    double aLo = 0.0;
    double aHi = 1.0;
    double a   = Rmin / TR;
    if (a <= 1.0e-12) a = 1.0e-12;
    if (a >= 1.0 - 1.0e-12) a = 1.0 - 1.0e-12;

    const double tol = 1.0e-12 * (1.0 + Rmin);
    int usedIters = 0;
    double lastRes = 0.0;
    for (int iter = 0; iter < 60; ++iter) {
        usedIters = iter + 1;
        const double u = 1.0 - a;
        double g  = 0.0;
        double dg = 0.0;

        if (u < 1.0e-4) {
            // Stable evaluation near a -> 1 (u -> 0)
            const double logA       = std::log1p(-u);
            const double z          = TR * logA;
            const double oneMinusAR = -std::expm1(z);
            g = a * oneMinusAR / u;
            // Analytical Taylor for g'(1-u) when |z| = R*|ln(1-u)| is small (avoids 0/0 cancellation):
            // g'(1-u) = R*(R+1)/2 - R*(R+1)*(R-1)/3 * u + R*(R+1)*(R-1)*(R-2)/8 * u^2 + O((R*u)^3)
            if (std::fabs(z) < 1.0e-4) {
                const double r0 = TR * (TR + 1.0);
                dg = 0.5 * r0
                   - (r0 * (TR - 1.0) / 3.0) * u
                   + (r0 * (TR - 1.0) * (TR - 2.0) / 8.0) * u * u;
            } else {
                const double aR = std::exp(z);
                dg = (oneMinusAR - TR * aR * u) / (u * u);
            }
        } else {
            const double aR = std::pow(a, TR);
            g  = a * (1.0 - aR) / u;
            dg = ((1.0 - aR) - TR * aR * u) / (u * u);
        }

        const double f = g - Rmin;
        lastRes = std::fabs(f) / (1.0 + Rmin);
        if (std::fabs(f) <= tol || (aHi - aLo) <= 1.0e-13 * (1.0 + a))
            break;

        if (f < 0.0)
            aLo = a;
        else
            aHi = a;

        // Safeguarded Newton step with bisection fallback
        double aNext = 0.5 * (aLo + aHi);
        if (dg > 0.0) {
            const double cand = a - f / dg;
            if (cand > aLo && cand < aHi)
                aNext = cand;
        }
        a = aNext;
    }

    if (a <= 1.0e-14 || a >= 1.0 - 1.0e-14) {
#ifdef RS_DIAGNOSTICS
        ++g_setMPStats.fbExtremeA;
#endif
        TEa  = TEsec;
        TQ   = 1.0;
        Tfch = Tfb;
        return 0;
    }

    // Stress condition at point b
    TQ = (TEsec / TEa - a) / (1.0 - a);

    // b is x at point b: b = (1 - a^R)^(1/R) / a, calculated without cancellation near a -> 1
    const double u = 1.0 - a;
    const double oneMinusAR = (u < 1.0e-3) ? -std::expm1(TR * std::log1p(-u))
                                           : (1.0 - std::pow(a, TR));
    if (oneMinusAR <= 0.0) {
#ifdef RS_DIAGNOSTICS
        ++g_setMPStats.fbTinyB;
#endif
        TEa  = TEsec;
        TQ   = 1.0;
        Tfch = Tfb;
        return 0;
    }

    const double b = std::pow(oneMinusAR, 1.0 / TR) / a;
    if (!std::isfinite(b) || b <= ZeroTol) {
#ifdef RS_DIAGNOSTICS
        ++g_setMPStats.fbTinyB;
#endif
        TEa  = TEsec;
        TQ   = 1.0;
        Tfch = Tfb;
        return 0;
    }

    Tfch = Tfa + (TEa / b) * (Teb - Tea);

#ifdef RS_DIAGNOSTICS
    ++g_setMPStats.newtonSolved;
    g_setMPStats.totalIters += usedIters;
    if (usedIters > g_setMPStats.maxIters)
        g_setMPStats.maxIters = usedIters;
    if (lastRes > g_setMPStats.maxRelResG)
        g_setMPStats.maxRelResG = lastRes;
    const double fScale = std::max(fyp, std::fabs(Tfb - Tfa));
    const double endSRe = std::fabs(MP_f(Teb) - Tfb) / (fScale > 0.0 ? fScale : 1.0);
    const double endERe = std::fabs(MP_E(Teb) - TEb) / (std::fabs(TEa) > 0.0 ? std::fabs(TEa) : 1.0);
    if (endSRe > g_setMPStats.maxEndStressRe)
        g_setMPStats.maxEndStressRe = endSRe;
    if (endERe > g_setMPStats.maxEndSlopeRe)
        g_setMPStats.maxEndSlopeRe = endERe;
#else
    (void)usedIters;
    (void)lastRes;
#endif

    return 0;
}

// Stress of the present curve at strain e
double
ReinforcingSteel::MP_f(double e) const
{
    const double de = e - Tea;
    if (std::fabs(de) <= ZeroTol)
        return Tfa;
    if (TQ == 1.0 || std::fabs(Tfch - Tfa) <= ZeroTol * fyp)
        return Tfa + TEa * de;

    const double x = std::fabs(TEa * de / (Tfch - Tfa));
    // Overflow-safe evaluation of (x^R + 1)^(1/R) for any R > 0 and x >= 0
    double denom = 1.0;
    if (x <= 1.0) {
        denom = std::pow(std::pow(x, TR) + 1.0, 1.0 / TR);
    } else {
        denom = x * std::pow(1.0 + std::pow(x, -TR), 1.0 / TR);
    }
    return Tfa + TEa * de * (TQ + (1.0 - TQ) / denom);
}

// Slope of the present curve at strain e
double
ReinforcingSteel::MP_E(double e) const
{
    const double de = e - Tea;
    if (std::fabs(de) <= ZeroTol)
        return TEa;
    if (TQ == 1.0 || std::fabs(Tfch - Tfa) <= ZeroTol * fyp)
        return TEa;

    const double x = std::fabs(TEa * de / (Tfch - Tfa));
    // Exact derivative: TEa * (TQ + (1 - TQ) / (x^R + 1)^(1 + 1/R))
    // Overflow-safe for all R > 0 and x >= 0 (works cleanly even for R > 100)
    double invPow = 0.0;
    if (x <= 1.0) {
        const double xR = std::pow(x, TR);
        invPow = 1.0 / ((xR + 1.0) * std::pow(xR + 1.0, 1.0 / TR));
    } else {
        const double logInv = -(TR + 1.0) * std::log(x) - (1.0 + 1.0 / TR) * std::log1p(std::pow(x, -TR));
        invPow = (logInv < -700.0) ? 0.0 : std::exp(logInv);
    }
    return TEa * (TQ + (1.0 - TQ) * invPow);
}

// Exponent R of a curve for increasing (SetTRp) or decreasing strain (SetTRn). It decreases with the
// length of the branch, so long branches are more rounded. RC1, RC2, RC3 are -MPCurveParams.
void
ReinforcingSteel::SetTRp(void)
{
    TR = std::pow(fyp / Esp, RC1) * RC2 * (1.0 - RC3 * (Teb - Tea));
    if (!std::isfinite(TR) || TR > 1.0e6) TR = 1.0e6;
    if (TR < 0.01) TR = 0.01;
}

void
ReinforcingSteel::SetTRn(void)
{
    TR = std::pow(fyp / Esp, RC1) * RC2 * (1.0 - RC3 * (Tea - Teb));
    if (!std::isfinite(TR) || TR > 1.0e6) TR = 1.0e6;
    if (TR < 0.01) TR = 0.01;
}

// Make the committed curve of an open branch the present curve
void
ReinforcingSteel::SetPastCurve(int branch)
{
    if (branch <= 1)
        TBranchMem = 0;
    else
        TBranchMem = (branch + 1) / 2;

    Tea   = Cea[TBranchMem];
    Teb   = Ceb[TBranchMem];
    Tfa   = Cfa[TBranchMem];
    Tfb   = Cfb[TBranchMem];
    TEa   = CEa[TBranchMem];
    TEb   = CEb[TBranchMem];
    TR    = CR[TBranchMem];
    Tfch  = Cfch[TBranchMem];
    TQ    = CQ[TBranchMem];
    TEsec = CEsec[TBranchMem];
}

/*****************************************************************************************/
/***********************        Base Stress-Strain Relations         *********************/
/*****************************************************************************************/
// The stress is the sum of the curve from the elastic line to the plateau line (Richard-Abbott,
// exponent 10) and, beyond eshpa, of the height of the hardening curve above the plateau line.
// The sum is continuous in stress and tangent for any plateau length.
double
ReinforcingSteel::Backbone_f(double e, const Hardening &H) const
{
    const double essp = std::fabs(e);
    const double ess  = std::min(essp, esup);
    const double dE   = Esp - H.Eypp;

    double f = 0.0;
    if (dE <= 0.0 || H.fint <= 0.0) {
        f = (ess <= eyp) ? ess * Esp : ess * H.Eypp + H.fint;
    } else {
        // Overflow-safe for any x
        const double x     = dE * ess / H.fint;
        const double denom = (x <= 1.0) ? std::pow(1.0 + std::pow(x, 10.0), 0.1)
                                        : x * std::pow(1.0 + std::pow(x, -10.0), 0.1);
        f = ess * (dE / denom + H.Eypp);
    }

    if (ess > H.eshpa) {
        if (ess < H.eshpb) {
            f += (H.Eshpb - H.Eypp) * (ess - H.eshpa) * (ess - H.eshpa) / (2.0 * (H.eshpb - H.eshpa));
        } else {
            const double line = ess * H.Eypp + H.fint;
            if (H.fsup > H.fshp) {
                const double r = (esup - ess) / (esup - H.eshp);
                f += H.fshp + (ess - H.eshp) * Esup + (H.fsup - H.fshp) * (1.0 - std::pow(r, H.p)) - line;
            } else {
                f += H.fshp + (ess - H.eshp) * (Esup - H.fshp) / (esup - H.eshp) - line;
            }
        }
    }

    // Constant engineering stress beyond the peak
    if (essp > esup)
        f += (essp - esup) * Esup;

    return (e < 0.0) ? -f : f;
}

// Derivative of Backbone_f, term by term
double
ReinforcingSteel::Backbone_E(double e, const Hardening &H) const
{
    const double essp = std::fabs(e);
    if (essp > esup)
        return Esup;

    const double dE = Esp - H.Eypp;
    double E = 0.0;
    if (dE <= 0.0 || H.fint <= 0.0) {
        E = (essp <= eyp) ? Esp : H.Eypp;
    } else {
        const double x = dE * essp / H.fint;
        double invDen  = 0.0;
        if (x <= 1.0) {
            const double x10 = std::pow(x, 10.0);
            invDen = 1.0 / ((1.0 + x10) * std::pow(1.0 + x10, 0.1));
        } else {
            const double logInv = -11.0 * std::log(x) - 1.1 * std::log1p(std::pow(x, -10.0));
            invDen = (logInv < -700.0) ? 0.0 : std::exp(logInv);
        }
        E = dE * invDen + H.Eypp;
    }

    if (essp > H.eshpa) {
        if (essp < H.eshpb) {
            E += (H.Eshpb - H.Eypp) * (essp - H.eshpa) / (H.eshpb - H.eshpa);
        } else if (H.fsup > H.fshp) {
            const double r = (esup - essp) / (esup - H.eshp);
            E += ((H.p == 1.0) ? H.Eshp : H.Eshp * std::pow(r, H.p - 1.0)) + Esup - H.Eypp;
        } else {
            E += (Esup - H.fshp) / (esup - H.eshp) - H.Eypp;
        }
    }
    return E;
}

/*****************************************************************************************/
/***********************       Buckled Stress-Strain Relations       *********************/
/*****************************************************************************************/

// Ratio phi of the buckled to the unbuckled compressive stress after Dhakal and Maekawa (2002),
// and its derivative. e is measured from the zero-stress strain on unloading from tension.
//   e >= eStar: Eq. (2), linear from 1 at -eyp to fStar/fStarL at eStar
//   e <  eStar: Eq. (3), fDM = min(-0.2*fyp, fStar - 0.02*Esp*(e - eStar)), divided by the
//               unbuckled backbone, so that monotonic compression follows Eq. (3) exactly
// The backbone with the full plateau (H0) is used in both, so that phi depends on the strain only
// and is not changed at a reversal by -IsoHard.
void
ReinforcingSteel::Dhakal_ratio(double ess, double &phi, double &dPhi) const
{
    phi  = 1.0;
    dPhi = 0.0;

    const double e = ess - TeCross;
    if (e >= -eyp)
        return;

    const double lambdaP = std::sqrt(fyp / Esp * 2000.0) * LDratio;
    const double eStar   = -std::max(7.0, 55.0 - 2.3 * lambdaP) * eyp;
    const double fStarL  = Backbone_f(eStar, H0);  // negative

    // Buckling cannot increase the compressive strength above the unbuckled backbone
    const double fStar = std::min(-0.2 * fyp, fStarL * std::min(1.0, beta * (1.1 - 0.016 * lambdaP)));

    if (e >= eStar) {
        dPhi = -(1.0 - fStar / fStarL) / (eStar + eyp);
        phi  = 1.0 + dPhi * (e + eyp);
        return;
    }

    double fDM  = fStar - 0.02 * Esp * (e - eStar);
    double dFdm = -0.02 * Esp;
    if (fDM >= -0.2 * fyp) {
        fDM  = -0.2 * fyp;
        dFdm = 0.0;
    }
    const double fEnv = Backbone_f(e, H0);  // negative
    if (fDM > fEnv) {
        phi  = fDM / fEnv;
        dPhi = (dFdm * fEnv - fDM * Backbone_E(e, H0)) / (fEnv * fEnv);
    }
}

// Only compressive stress is reduced. The stress is continuous where it changes sign, but the slope is
// not, because phi can be smaller than 1 there.
double
ReinforcingSteel::Buckled_stress_Dhakal(double ess, double fss) const
{
    if (LDratio <= 0.0 || fss >= 0.0)
        return fss;

    double phi, dPhi;
    Dhakal_ratio(ess, phi, dPhi);
    return fss * phi;
}

double
ReinforcingSteel::Buckled_mod_Dhakal(double ess, double fss, double Ess) const
{
    if (LDratio <= 0.0 || fss >= 0.0)
        return Ess;

    double phi, dPhi;
    Dhakal_ratio(ess, phi, dPhi);
    return Ess * phi + fss * dPhi;
}

// Buckled stress after Gomes and Appleton (1997), for strains below the zero-stress strain e_cross.
//   fs_buck = beta*sqrt(32/(e_cross - e))/(3*pi*L/D)   ratio of the strength of the buckled bar, from
//                                                      the plastic mechanism, to that of a straight bar
//   factor  = min(fs_buck, 1), rounded near fs_buck = 1, and moved towards 1 by r
//   f_b     = fRef - (factor + gama)/(1 + gama)*(fRef - f),   fRef = gama * ultimate stress
// The distance from fRef is scaled instead of the stress, so tension stress below e_cross is
// reduced too.
double
ReinforcingSteel::Buckled_stress_Gomes(double ess, double fss) const
{
    if (LDratio <= 0.0)
        return fss;

    const double e_cross = TeCross;
    if (ess >= e_cross)
        return fss;

    // Size (gamaSmooth) and half width (Dft) of the rounding around fs_buck = 1
    const double gamaSmooth = 0.1;
    const double Dft        = 0.25;

    const double fs_buck = beta * std::sqrt(32.0 / (e_cross - ess)) / (kThreePi * LDratio);
    const double stress_diff = std::fabs(fs_buck - 1.0);
    double smooth = 1.0;
    if (stress_diff <= Dft)
        smooth = 1.0 - gamaSmooth * (Dft - stress_diff) / Dft;

    const double m      = (fs_buck < 1.0) ? fs_buck : 1.0;
    const double factor = m * smooth * (1.0 - reduction) + reduction;

    const double fRef = H0.fsup * fsu_fraction;  // not changed by -IsoHard
    return fRef - (factor + fsu_fraction) * (fRef - fss) / (1.0 + fsu_fraction);
}

// Derivative of Buckled_stress_Gomes, where Ess is the slope without buckling
double
ReinforcingSteel::Buckled_mod_Gomes(double ess, double fss, double Ess) const
{
    if (LDratio <= 0.0)
        return Ess;

    const double e_cross = TeCross;
    if (ess >= e_cross)
        return Ess;

    const double gamaSmooth = 0.1;
    const double Dft        = 0.25;

    const double de        = e_cross - ess;
    const double fs_buck   = beta * std::sqrt(32.0 / de) / (kThreePi * LDratio);
    const double dFsbDess  = 0.5 * fs_buck / de;

    const double diff = fs_buck - 1.0;
    const double absDiff = std::fabs(diff);
    double smooth      = 1.0;
    double dSmoothDFsb = 0.0;
    if (absDiff <= Dft) {
        smooth      = 1.0 - gamaSmooth * (Dft - absDiff) / Dft;
        dSmoothDFsb = ((diff >= 0.0) ? 1.0 : -1.0) * (gamaSmooth / Dft);
    }

    const double m     = (fs_buck < 1.0) ? fs_buck : 1.0;
    const double dMDFsb = (fs_buck < 1.0) ? 1.0 : 0.0;

    const double factor      = m * smooth * (1.0 - reduction) + reduction;
    const double dFactorDess = (dMDFsb * smooth + m * dSmoothDFsb) * (1.0 - reduction) * dFsbDess;

    const double fRef = H0.fsup * fsu_fraction;  // not changed by -IsoHard
    const double invDen = 1.0 / (1.0 + fsu_fraction);

    // Exact total derivative of fRef - (factor + fsu_fraction)*(fRef - fss)/(1 + fsu_fraction)
    return (-dFactorDess * (fRef - fss) + (factor + fsu_fraction) * Ess) * invDen;
}

/*****************************************************************************************/
/*************************        Branch Rule Definitions          ***********************/
/*****************************************************************************************/

// Each rule has two parts:
//   - the strain has changed direction since the last commit: point a is the committed point,
//     the target b is chosen, and the new branch is followed
//   - otherwise: follow the curve, or go to the next branch if the target has been passed
// A rule calls the next rule directly, so one step can pass through several branches.
// Rules 2, 4, 6, 8, 10 and 12 are the mirror images of Rules 1, 3, 5, 7, 9 and 11.
//
// T_ePlastic[i] = 0 starts a new half cycle; the damage of the previous one stays in the sums.

int
ReinforcingSteel::BranchDriver(int res)
{
    switch (TBranchNum) {
    case 1:
        res = Rule1(res);
        break;
    case 2:
        res = Rule2(res);
        break;
    case 3:
        res = Rule3(res);
        break;
    case 4:
        res = Rule4(res);
        break;
    case 5:
        res = Rule5(res);
        break;
    case 6:
        res = Rule6(res);
        break;
    case 7:
        res = Rule7(res);
        break;
    case 8:
        res = Rule8(res);
        break;
    case -1:
        TStress  = 0.0;
        TTangent = 0.0;
        break;
    case 0:
        TStress  = 0.0;
        TTangent = Esp;
        break;
    default:
        // Branches 9 and higher repeat Rules 9 to 12
        switch (TBranchNum % 4) {
        case 0:
            res = Rule12(res);
            break;
        case 1:
            res = Rule9(res);
            break;
        case 2:
            res = Rule10(res);
            break;
        case 3:
            res = Rule11(res);
            break;
        }
        break;
    }
    return res;
}

// Rule 1: Tension Envelope Branch
int
ReinforcingSteel::Rule1(int res)
{
    const double strain  = TStrain - Teo_p;
    const double cStrain = CStrain - Teo_p;

    // Check for load reversal based on the committed point cStrain (not TStrain!)
    if (TStrain - CStrain < 0.0) {
        if (cStrain - TH.eshp > -ZeroTol) {
            // Reversal from strain-hardening range
            Tea   = CStrain;
            Temax = Tea - Teo_p;
            if (CStrain > TeAbsMax) TeAbsMax = CStrain;

            // Target on the compression envelope: the smallest strain reached there, or at least the
            // start of hardening
            double emin = (Temin > -TH.eshp) ? (-TH.eshp - 1.0E-14) : Temin;

            // Move the origin of the compression envelope. It lies between the zero-stress strains
            // after unloading from the start of hardening (ea) and from the present point (eb), and
            // approaches eb as Temax grows. It is only moved to a larger strain. The change of emin keeps the total
            // strain of the target the same.
            const double ea   = Teo_p + TH.eshp - TH.fshp / Esp;
            const double eb   = Teo_p + Temax - CStress / Esp;
            const double krev = std::exp(-Temax / (5000.0 * eyp * eyp));
            const double eon  = ea * krev + eb * (1.0 - krev);
            if (eon > Teo_n) {
                emin -= (eon - Teo_n);
                Teo_n = eon;
            }
            Teb = Teo_n + emin;

            Tfa        = CStress;
            Te_env[0]  = CStrain;
            Tfa_env[0] = CStress;
            TEa        = ReturnSlope(Tea - Teo_n - Temin);

            // Update buckling zero-stress crossing strain from peak tension unloading
            if (Tfa > 0.0) {
                const double candCross = Tea - Tfa / Esp;
                if (candCross > TeCross) TeCross = candCross;
            }

            updateHardeningLocation(TeCumPlastic + Tea - emin - (Tfa - Backbone_f(emin)) / Esp);
            TRevFact = THardFact;
            Tfb   = Backbone_f(emin);
            TEb   = Backbone_E(emin);
            TEsec = (Tfb - Tfa) / (Teb - Tea);

            // A chord flatter than the envelope at the target gives no valid curve: move the origin so that
            // the chord has the slope of the envelope
            if (TEsec < TEb) {
                if (std::fabs(TEb) > ZeroTol * Esp) {
                    Teo_n = (Tfb - Tfa) / TEb + Tea - emin;
                    Teb   = Teo_n + emin;
                    TEsec = (Tfb - Tfa) / (Teb - Tea);
                }
                clampMPSlopes();
            } else if (TEsec > TEa) {
                TEa = TEsec * 1.001;
            }

            SetTRn();
            res += SetMP();

            T_ePlastic[2] = 0.0;
            TBranchNum    = 3;
            res           = Rule3(res);
        } else if (cStrain - eyp > -ZeroTol) {
            // Reversal from yield plateau
            Tea   = CStrain;
            Temax = Tea - Teo_p;
            if (CStrain > TeAbsMax) TeAbsMax = CStrain;

            Tfa        = CStress;
            Te_env[0]  = CStrain;
            Tfa_env[0] = CStress;
            TEa        = ReturnSlope(Tea - Teo_n - Temin);

            if (Tfa > 0.0) {
                const double candCross = Tea - Tfa / Esp;
                if (candCross > TeCross) TeCross = candCross;
            }

            // pr is the used part of the plateau. The same part is taken as used in compression, and the
            // slope at the target is interpolated between the elastic and the hardening slope.
            double pr = (TH.eshp > eyp + ZeroTol) ? ((Temax - eyp) / (TH.eshp - eyp)) : 1.0;
            if (pr < 0.0) pr = 0.0;
            if (pr > 1.0) pr = 1.0;
            const double emin = pr * (eyp - TH.eshp) - eyp;
            Teo_n = Tea - Tfa / Esp;
            Teb   = Teo_n + emin;

            updateHardeningLocation(TeCumPlastic + Tea - emin - (Tfa - Backbone_f(emin)) / Esp);
            TRevFact = THardFact;
            Tfb = Backbone_f(emin);
            const double E_sh_nat = (TH.Eshp > 0.0) ? TH.Eshp : (Esup + TH.Eshp);
            if (E_sh_nat > ZeroTol * Esp)
                TEb = 1.0 / (1.0 / Esp + pr * (1.0 / E_sh_nat - 1.0 / Esp));
            else
                TEb = Backbone_E(emin);

            SetTRn();
            TEsec = (Tfb - Tfa) / (Teb - Tea);
            clampMPSlopes();
            res += SetMP();

            T_ePlastic[2] = 0.0;
            TBranchNum    = 3;
            res           = Rule3(res);
        } else if (strain > -ZeroTol) {
            // Unloading within elastic tension range
            TStress           = Backbone_f(strain);
            TTangent          = Backbone_E(strain);
        } else {
            TBranchNum = 2;
            res        = Rule2(res);
        }
    } else {
        TStress  = Backbone_f(strain);
        TTangent = Backbone_E(strain);
        growPlasticStrain(0, getPlasticStrain(TStrain - Te_env[1], TStress - Tfa_env[1]), 1);
    }
    return res;
}

// Rule 2: Compression Envelope Branch (mirror image of Rule 1)
int
ReinforcingSteel::Rule2(int res)
{
    const double strain  = TStrain - Teo_n;
    const double cStrain = CStrain - Teo_n;

    // Check for load reversal based on the committed point cStrain (not TStrain!)
    if (TStrain - CStrain > 0.0) {
        if (cStrain + TH.eshp < ZeroTol) {
            // Reversal from strain-hardening range in compression
            Tea   = CStrain;
            Temin = Tea - Teo_n;
            if (CStrain < TeAbsMin) TeAbsMin = CStrain;

            double emax = (Temax < TH.eshp) ? (TH.eshp + 1.0E-14) : Temax;

            const double ea   = Teo_n - TH.eshp + TH.fshp / Esp;
            const double eb   = Teo_n + Temin - CStress / Esp;
            const double krev = std::exp(Temin / (5000.0 * eyp * eyp));
            const double eop  = ea * krev + eb * (1.0 - krev);
            if (eop < Teo_p) {
                emax += (Teo_p - eop);
                Teo_p = eop;
            }
            Teb = Teo_p + emax;

            Tfa        = CStress;
            Te_env[1]  = CStrain;
            Tfa_env[1] = CStress;
            TEa        = ReturnSlope(Temax + Teo_p - Tea);

            updateHardeningLocation(TeCumPlastic + emax - Tea - (Backbone_f(emax) - Tfa) / Esp);
            TRevFact = THardFact;
            Tfb   = Backbone_f(emax);
            TEb   = Backbone_E(emax);
            TEsec = (Tfb - Tfa) / (Teb - Tea);

            if (TEsec < TEb) {
                if (std::fabs(TEb) > ZeroTol * Esp) {
                    Teo_p = (Tfb - Tfa) / TEb + Tea - emax;
                    Teb   = Teo_p + emax;
                    TEsec = (Tfb - Tfa) / (Teb - Tea);
                }
                clampMPSlopes();
            } else if (TEsec > TEa) {
                TEa = TEsec * 1.001;
            }

            SetTRp();
            res += SetMP();

            T_ePlastic[2] = 0.0;
            TBranchNum    = 4;
            res           = Rule4(res);
        } else if (cStrain + eyp < ZeroTol) {
            // Reversal from yield plateau in compression
            Tea   = CStrain;
            Temin = Tea - Teo_n;
            if (CStrain < TeAbsMin) TeAbsMin = CStrain;

            Tfa        = CStress;
            Te_env[1]  = CStrain;
            Tfa_env[1] = CStress;
            TEa        = ReturnSlope(Temax + Teo_p - Tea);

            double pr = (TH.eshp > eyp + ZeroTol) ? ((Temin + eyp) / (eyp - TH.eshp)) : 1.0;
            if (pr < 0.0) pr = 0.0;
            if (pr > 1.0) pr = 1.0;
            const double emax = eyp + pr * (TH.eshp - eyp);
            Teo_p = Tea - Tfa / Esp;
            Teb   = Teo_p + emax;

            updateHardeningLocation(TeCumPlastic + emax - Tea - (Backbone_f(emax) - Tfa) / Esp);
            TRevFact = THardFact;
            Tfb = Backbone_f(emax);
            const double E_sh_nat = (TH.Eshp > 0.0) ? TH.Eshp : (Esup + TH.Eshp);
            if (E_sh_nat > ZeroTol * Esp)
                TEb = 1.0 / (1.0 / Esp + pr * (1.0 / E_sh_nat - 1.0 / Esp));
            else
                TEb = Backbone_E(emax);

            SetTRp();
            TEsec = (Tfb - Tfa) / (Teb - Tea);
            clampMPSlopes();
            res += SetMP();

            T_ePlastic[2] = 0.0;
            TBranchNum    = 4;
            res           = Rule4(res);
        } else if (strain < ZeroTol) {
            // Unloading within elastic compression range
            TStress           = Backbone_f(strain);
            TTangent          = Backbone_E(strain);
        } else {
            TBranchNum = 1;
            res        = Rule1(res);
        }
    } else {
        TStress  = Backbone_f(strain);
        TTangent = Backbone_E(strain);
        growPlasticStrain(1, getPlasticStrain(Te_env[0] - TStrain, Tfa_env[0] - TStress), -1);
    }
    return res;
}

// Rule 3: Unloading Reversal Branch
int
ReinforcingSteel::Rule3(int res)
{
    if (TStrain - CStrain > 0.0) {
        if (Temin > CStrain - Teo_n) Temin = CStrain - Teo_n;

        Tea = CStrain;
        // Target: the largest strain reached on the tension envelope, or up to fyp/(3*Esp) further if the
        // strain has decreased by more than fyp/(1.2*Esp)
        double dere = Cea[2] - Tea - fyp / (1.2 * Esp);
        if (dere < 0.0)
            dere = 0.0;
        else if (dere > fyp / 3.0 / Esp)
            dere = fyp / 3.0 / Esp;
        Teb = Teo_p + Temax + dere;

        Tfa = CStress;
        TEa = ReturnSlope(Cea[2] - CStrain);

        updateHardeningLocation(TeCumPlastic + Teb - Tea - (Backbone_f(Teb - Teo_p) - Tfa) / Esp);
        Tfb = Backbone_f(Teb - Teo_p);
        TEb = Backbone_E(Teb - Teo_p);

        SetTRp();
        TEsec = (Tfb - Tfa) / (Teb - Tea);
        clampMPSlopes();
        res += SetMP();

        T_ePlastic[3] = 0.0;
        TBranchNum    = 5;
        res           = Rule5(res);
    } else {
        if (TStrain - Teb <= ZeroTol) {
            // Compression envelope reached: the same half cycle continues there
            T_ePlastic[1] = T_ePlastic[2];
            TBranchNum    = 2;
            res           = Rule2(res);
        } else {
            TStress  = MP_f(TStrain);
            TTangent = MP_E(TStrain);
            growPlasticStrain(2, getPlasticStrain(Te_env[0] - TStrain, Tfa_env[0] - TStress), -1);
        }
    }
    return res;
}

// Rule 4: Loading Reversal Branch (mirror image of Rule 3)
int
ReinforcingSteel::Rule4(int res)
{
    if (TStrain - CStrain < 0.0) {
        if (Temax < CStrain - Teo_p) Temax = CStrain - Teo_p;

        Tea = CStrain;
        double dere = Cea[2] - Tea + fyp / (1.2 * Esp);
        if (dere > 0.0)
            dere = 0.0;
        else if (dere < -fyp / 3.0 / Esp)
            dere = -fyp / 3.0 / Esp;
        Teb = Teo_n + Temin + dere;

        Tfa = CStress;
        TEa = ReturnSlope(CStrain - Cea[2]);

        // Update buckling zero-stress crossing strain if reversing from tension
        if (Tfa > 0.0) {
            const double candCross = Tea - Tfa / Esp;
            if (candCross > TeCross) TeCross = candCross;
        }

        updateHardeningLocation(TeCumPlastic + Tea - Teb - (Tfa - Backbone_f(Teb - Teo_n)) / Esp);
        Tfb = Backbone_f(Teb - Teo_n);
        TEb = Backbone_E(Teb - Teo_n);

        SetTRn();
        TEsec = (Tfb - Tfa) / (Teb - Tea);
        clampMPSlopes();
        res += SetMP();

        T_ePlastic[3] = 0.0;
        TBranchNum    = 6;
        res           = Rule6(res);
    } else {
        if (TStrain - Teb >= -ZeroTol) {
            T_ePlastic[0] = T_ePlastic[2];
            TBranchNum    = 1;
            res           = Rule1(res);
        } else {
            TStress  = MP_f(TStrain);
            TTangent = MP_E(TStrain);
            growPlasticStrain(2, getPlasticStrain(TStrain - Te_env[1], TStress - Tfa_env[1]), 1);
        }
    }
    return res;
}

// Rebuild reversal branch 3 (or 4) after a sub-loop. ePos is the strain reached on returning
// branch 5 (or 6): the start of the rebuilt branch slides from its present start (Cea[2], Cfa[2])
// to the point where the returning branch would have met the envelope again. The plateau is that
// of the reversal branch (TRevFact), not the one found for the returning branch. The start can be
// off this backbone, because -IsoHard shortens the plateau at the reversal. eoA and eoB are the
// origins of the envelopes at the start and end of the branch.
void
ReinforcingSteel::returnToReversalBranch(double ePos, double eoA, double eoB)
{
    const double span = Ceb[3] - Cea[3];
    const double w    = (std::fabs(span) > ZeroTol) ? (ePos - Cea[3]) / span : 0.0;
    const Hardening H = (TRevFact != THardFact) ? hardeningAt(TRevFact) : TH;

    Tea = Cea[2] + w * (Ceb[3] - Cea[2]);
    Tfa = Backbone_f(Tea - eoA, H) + (1.0 - w) * (Cfa[2] - Backbone_f(Cea[2] - eoA, H));
    TEa = CEa[2];
    Teb = Ceb[2];
    Tfb = Backbone_f(Teb - eoB, H);
    TEb = Backbone_E(Teb - eoB, H);
}

// Rule 5: Loading Returning Branch
int
ReinforcingSteel::Rule5(int res)
{
    if (TStrain - CStrain < 0.0) {
        // The target is on branch 3, at the strain where branch 5 left it
        returnToReversalBranch(CStrain, Teo_p, Teo_n);

        SetTRn();
        TEsec = (Tfb - Tfa) / (Teb - Tea);
        clampMPSlopes();
        res += SetMP();

        const double fb = MP_f(Cea[3]);
        const double Eb = MP_E(Cea[3]);

        Tea = CStrain;
        Tfa = CStress;
        TEa = ReturnSlope(CStrain - Cea[3]);
        Teb = Cea[3];
        Tfb = fb;
        TEb = Eb;

        // Update buckling zero-stress crossing strain if reversing from tension
        if (Tfa > 0.0) {
            const double candCross = Tea - Tfa / Esp;
            if (candCross > TeCross) TeCross = candCross;
        }

        SetTRn();
        TEsec = (Tfb - Tfa) / (Teb - Tea);
        clampMPSlopes();
        res += SetMP();

        T_ePlastic[4] = 0.0;
        TBranchNum    = 7;
        res           = Rule7(res);
    } else {
        if (TStrain - Teb >= -ZeroTol) {
            setPlasticStrain(3, getPlasticStrain(Teb - Tea, Tfb - Tfa));
            TBranchNum    = 1;
            res           = Rule1(res);
        } else {
            TStress  = MP_f(TStrain);
            TTangent = MP_E(TStrain);
            growPlasticStrain(3, getPlasticStrain(TStrain - Tea, TStress - Tfa), 1);
            // Past the strain at which the tension envelope was left, the envelope half cycle
            // continues as well, so that the damage is continuous when Rule 1 is resumed
            const double ep = getPlasticStrain(TStrain - Te_env[1], TStress - Tfa_env[1]);
            if (ep > T_ePlastic[0])
                growPlasticStrain(0, ep, 1);
        }
    }
    return res;
}

// Rule 6: Unloading Returning Branch (mirror image of Rule 5)
int
ReinforcingSteel::Rule6(int res)
{
    if (TStrain - CStrain > 0.0) {
        returnToReversalBranch(CStrain, Teo_n, Teo_p);

        SetTRp();
        TEsec = (Tfb - Tfa) / (Teb - Tea);
        clampMPSlopes();
        res += SetMP();

        const double fb = MP_f(Cea[3]);
        const double Eb = MP_E(Cea[3]);

        Tea = CStrain;
        Tfa = CStress;
        TEa = ReturnSlope(Cea[3] - CStrain);
        Teb = Cea[3];
        Tfb = fb;
        TEb = Eb;

        SetTRp();
        TEsec = (Tfb - Tfa) / (Teb - Tea);
        clampMPSlopes();
        res += SetMP();

        T_ePlastic[4] = 0.0;
        TBranchNum    = 8;
        res           = Rule8(res);
    } else {
        if (TStrain - Teb <= ZeroTol) {
            setPlasticStrain(3, getPlasticStrain(Tea - Teb, Tfa - Tfb));
            TBranchNum    = 2;
            res           = Rule2(res);
        } else {
            TStress  = MP_f(TStrain);
            TTangent = MP_E(TStrain);
            growPlasticStrain(3, getPlasticStrain(Tea - TStrain, Tfa - TStress), -1);
            // The compression envelope half cycle continues as well (see Rule 5)
            const double ep = getPlasticStrain(Te_env[0] - TStrain, Tfa_env[0] - TStress);
            if (ep > T_ePlastic[1])
                growPlasticStrain(1, ep, -1);
        }
    }
    return res;
}

// Rule 7: Unloading First Transition Branch
int
ReinforcingSteel::Rule7(int res)
{
    if (TStrain - CStrain > 0.0) {
        // The target is on branch 5, at the strain where branch 7 left it
        SetPastCurve(TBranchNum - 2);

        const double fb = MP_f(Cea[4]);
        const double Eb = MP_E(Cea[4]);

        Tea = CStrain;
        Tfa = CStress;
        TEa = ReturnSlope(Cea[4] - CStrain);
        Teb = Cea[4];
        Tfb = fb;
        TEb = Eb;

        SetTRp();
        TEsec = (Tfb - Tfa) / (Teb - Tea);
        clampMPSlopes();
        res += SetMP();

        Tre = Tea;

        T_ePlastic[5] = 0.0;
        TBranchNum    = 9;
        res           = Rule9(res);
    } else {
        if (TStrain - Teb <= ZeroTol) {
            // Sub-loop 5-7 is closed: continue on the rebuilt branch 3
            setPlasticStrain(4, getPlasticStrain(Tea - Teb, Tfa - Tfb));
            returnToReversalBranch(Tea, Teo_p, Teo_n);

            SetTRn();
            TEsec = (Tfb - Tfa) / (Teb - Tea);
            clampMPSlopes();
            res += SetMP();

            if (THardFact != TRevFact) {
                THardFact = TRevFact;
                TH        = hardeningAt(THardFact);
            }
            TBranchNum = 3;
            res        = Rule3(res);
        } else {
            TStress  = MP_f(TStrain);
            TTangent = MP_E(TStrain);
            growPlasticStrain(4, getPlasticStrain(Tea - TStrain, Tfa - TStress), -1);
        }
    }
    return res;
}

// Rule 8: Loading First Transition Branch (mirror image of Rule 7)
int
ReinforcingSteel::Rule8(int res)
{
    if (TStrain - CStrain < 0.0) {
        SetPastCurve(TBranchNum - 2);

        const double fb = MP_f(Cea[4]);
        const double Eb = MP_E(Cea[4]);

        Tea = CStrain;
        Tfa = CStress;
        TEa = ReturnSlope(CStrain - Cea[4]);
        Teb = Cea[4];
        Tfb = fb;
        TEb = Eb;

        SetTRn();
        TEsec = (Tfb - Tfa) / (Teb - Tea);
        clampMPSlopes();
        res += SetMP();

        Tre = Tea;

        T_ePlastic[5] = 0.0;
        TBranchNum    = 10;
        res           = Rule10(res);
    } else {
        if (TStrain - Teb >= -ZeroTol) {
            setPlasticStrain(4, getPlasticStrain(Teb - Tea, Tfb - Tfa));
            returnToReversalBranch(Tea, Teo_n, Teo_p);

            SetTRp();
            TEsec = (Tfb - Tfa) / (Teb - Tea);
            clampMPSlopes();
            res += SetMP();

            if (THardFact != TRevFact) {
                THardFact = TRevFact;
                TH        = hardeningAt(THardFact);
            }
            TBranchNum = 4;
            res        = Rule4(res);
        } else {
            TStress  = MP_f(TStrain);
            TTangent = MP_E(TStrain);
            growPlasticStrain(4, getPlasticStrain(TStrain - Tea, TStress - Tfa), 1);
        }
    }
    return res;
}

// Rules 9 to 12: deeper sub-loops, with increasing branch numbers (9, 11, 13, ... inside branch 7
// and 10, 12, 14, ... inside branch 8). A reversal starts branch n + 2, with its target on the curve of
// branch n - 2, at the strain where the present branch left it. When the target is reached, the
// loop is closed and branch n - 4 continues on its stored curve.

// Rule 9: Loading Second Transition Branch
int
ReinforcingSteel::Rule9(int res)
{
    if (TStrain - CStrain < 0.0) {
        const double eb = Tea;
        if (TBranchNum + 4 <= LastRule_RS)
            Tre = Tea;
        SetPastCurve(TBranchNum - 2);

        const double fb = MP_f(Tre);
        const double Eb = MP_E(Tre);
        Tea = CStrain;
        Tfa = CStress;
        TEa = ReturnSlope(CStrain - eb);
        Teb = Tre;
        Tfb = fb;
        TEb = Eb;
        SetTRn();
        TEsec = (Tfb - Tfa) / (Teb - Tea);
        clampMPSlopes();
        res += SetMP();

        TBranchNum += 2;
        TBranchMem = (TBranchNum + 1) / 2;
        T_ePlastic[TBranchMem] = 0.0;
        res = Rule11(res);
    } else {
        if (TStrain - Teb >= -ZeroTol) {
            TBranchMem = (TBranchNum + 1) / 2;
            setPlasticStrain(TBranchMem, getPlasticStrain(Teb - Tea, Tfb - Tfa));
            TBranchNum   -= 4;
            SetPastCurve(TBranchNum);
            if (TBranchNum == 5)
                res = Rule5(res);
            else
                res = Rule9(res);
        } else {
            TStress  = MP_f(TStrain);
            TTangent = MP_E(TStrain);
            TBranchMem = (TBranchNum + 1) / 2;
            growPlasticStrain(TBranchMem, getPlasticStrain(TStrain - Tea, TStress - Tfa), 1);
        }
    }
    return res;
}

// Rule 10: Unloading Second Transition Branch (mirror image of Rule 9)
int
ReinforcingSteel::Rule10(int res)
{
    if (TStrain - CStrain > 0.0) {
        const double eb = Tea;
        if (TBranchNum + 4 <= LastRule_RS)
            Tre = Tea;

        SetPastCurve(TBranchNum - 2);

        const double fb = MP_f(Tre);
        const double Eb = MP_E(Tre);
        Tea = CStrain;
        Tfa = CStress;
        TEa = ReturnSlope(eb - CStrain);
        Teb = Tre;
        Tfb = fb;
        TEb = Eb;
        SetTRp();
        TEsec = (Tfb - Tfa) / (Teb - Tea);
        clampMPSlopes();
        res += SetMP();

        TBranchNum += 2;
        TBranchMem = (TBranchNum + 1) / 2;
        T_ePlastic[TBranchMem] = 0.0;
        res = Rule12(res);
    } else {
        if (TStrain - Teb <= ZeroTol) {
            TBranchMem = (TBranchNum + 1) / 2;
            setPlasticStrain(TBranchMem, getPlasticStrain(Tea - Teb, Tfa - Tfb));

            TBranchNum -= 4;
            SetPastCurve(TBranchNum);
            if (TBranchNum == 6)
                res = Rule6(res);
            else
                res = Rule10(res);
        } else {
            TStress  = MP_f(TStrain);
            TTangent = MP_E(TStrain);
            TBranchMem = (TBranchNum + 1) / 2;
            growPlasticStrain(TBranchMem, getPlasticStrain(Tea - TStrain, Tfa - TStress), -1);
        }
    }
    return res;
}

// Rule 11: Unloading Third Transition Branch
int
ReinforcingSteel::Rule11(int res)
{
    if (TStrain - CStrain > 0.0) {
        // At the last branch there is no memory for another loop. The two innermost loops are
        // dropped: the new branch gets the number n - 2 and its target is the start of branch n - 4.
        double eb = Tea;
        if (TBranchNum + 2 > LastRule_RS) {
            TBranchMem = (TBranchNum + 1) / 2;
            eb = Cea[TBranchMem - 2];
            SetPastCurve(TBranchNum - 6);
        } else {
            SetPastCurve(TBranchNum - 2);
        }
        const double fb = MP_f(eb);
        const double Eb = MP_E(eb);
        Tea = CStrain;
        Tfa = CStress;
        TEa = ReturnSlope(eb - CStrain);
        Teb = eb;
        Tfb = fb;
        TEb = Eb;
        SetTRp();
        TEsec = (Tfb - Tfa) / (Teb - Tea);
        clampMPSlopes();
        res += SetMP();

        if (TBranchNum + 2 > LastRule_RS)
            TBranchNum -= 2;
        else
            TBranchNum += 2;

        TBranchMem = (TBranchNum + 1) / 2;
        T_ePlastic[TBranchMem] = 0.0;
        res = Rule9(res);
    } else {
        if (TStrain - Teb <= ZeroTol) {
            TBranchMem = (TBranchNum + 1) / 2;
            setPlasticStrain(TBranchMem, getPlasticStrain(Tea - Teb, Tfa - Tfb));
            TBranchNum   -= 4;
            SetPastCurve(TBranchNum);
            if (TBranchNum == 7)
                res = Rule7(res);
            else
                res = Rule11(res);
        } else {
            TStress  = MP_f(TStrain);
            TTangent = MP_E(TStrain);
            TBranchMem = (TBranchNum + 1) / 2;
            growPlasticStrain(TBranchMem, getPlasticStrain(Tea - TStrain, Tfa - TStress), -1);
        }
    }
    return res;
}

// Rule 12: Loading Third Transition Branch (mirror image of Rule 11)
int
ReinforcingSteel::Rule12(int res)
{
    if (TStrain - CStrain < 0.0) {
        double eb = Tea;
        if (TBranchNum + 2 > LastRule_RS) {
            TBranchMem = (TBranchNum + 1) / 2;
            eb = Cea[TBranchMem - 2];
            SetPastCurve(TBranchNum - 6);
        } else {
            SetPastCurve(TBranchNum - 2);
        }

        const double fb = MP_f(eb);
        const double Eb = MP_E(eb);
        Tea = CStrain;
        Tfa = CStress;
        TEa = ReturnSlope(CStrain - eb);
        Teb = eb;
        Tfb = fb;
        TEb = Eb;
        SetTRn();
        TEsec = (Tfb - Tfa) / (Teb - Tea);
        clampMPSlopes();
        res += SetMP();

        if (TBranchNum + 2 > LastRule_RS)
            TBranchNum -= 2;
        else
            TBranchNum += 2;

        TBranchMem = (TBranchNum + 1) / 2;
        T_ePlastic[TBranchMem] = 0.0;
        res = Rule10(res);
    } else {
        if (TStrain - Teb >= -ZeroTol) {
            TBranchMem = (TBranchNum + 1) / 2;
            setPlasticStrain(TBranchMem, getPlasticStrain(Teb - Tea, Tfb - Tfa));
            TBranchNum   -= 4;
            SetPastCurve(TBranchNum);
            if (TBranchNum == 8)
                res = Rule8(res);
            else
                res = Rule12(res);
        } else {
            TStress  = MP_f(TStrain);
            TTangent = MP_E(TStrain);
            TBranchMem = (TBranchNum + 1) / 2;
            growPlasticStrain(TBranchMem, getPlasticStrain(TStrain - Tea, TStress - Tfa), 1);
        }
    }
    return res;
}

/*****************************************************************************************/
/********        Strength and stiffness degradation including buckling         ***********/
/*****************************************************************************************/
// Plastic part of a half cycle with the strain range ehalf and the stress range stressAmp
double
ReinforcingSteel::getPlasticStrain(double ehalf, double stressAmp) const
{
    const double ehalfPlastic = std::fabs(ehalf) - std::fabs(stressAmp / Esp);
    return (ehalfPlastic > 0.0) ? ehalfPlastic : 0.0;
}

// Damage of one half cycle after Coffin and Manson: (plastic strain/Cf)^(1/alpha)
double
ReinforcingSteel::damage(double ehalfPlastic) const
{
    if (!useFatigue || ehalfPlastic <= 0.0)
        return 0.0;
    return std::pow(ehalfPlastic / Fat1, Fat2);
}

// Derivative of damage() with respect to the plastic strain
double
ReinforcingSteel::damageDeriv(double ehalfPlastic) const
{
    if (!useFatigue || ehalfPlastic <= 0.0)
        return 0.0;
    return (Fat2 / Fat1) * std::pow(ehalfPlastic / Fat1, Fat2 - 1.0);
}

// Set the plastic strain of the half cycle of a branch and update the sums over all half cycles
void
ReinforcingSteel::setPlasticStrain(int branch, double ehalfPlastic)
{
    if (ehalfPlastic <= T_ePlastic[branch])
        return;
    TFatDamage   += damage(ehalfPlastic) - damage(T_ePlastic[branch]);
    TeCumPlastic += ehalfPlastic - T_ePlastic[branch];
    T_ePlastic[branch] = ehalfPlastic;
}

// The same for a half cycle that grows with the trial strain: dir = 1 in loading, -1 in unloading
void
ReinforcingSteel::growPlasticStrain(int branch, double ehalfPlastic, int dir)
{
    if (ehalfPlastic <= T_ePlastic[branch])
        return;
    setPlasticStrain(branch, ehalfPlastic);
    TDamageRate += damageDeriv(ehalfPlastic) * dir * (1.0 - TTangent / Esp);
}

// Strength factor for fatigue: linear cyclic degradation (Deg1) up to damage = 1, followed by a
// C1-smooth cubic Hermite transition to zero across damage in [1.0, 1.04]. Identical to
// (1 - Deg1*D) for D <= 1 and completely fractured at D >= 1.04, with continuous stress and
// continuous tangent at both D = 1.0 and D = 1.04.
double
ReinforcingSteel::scalefactor(void) const
{
    if (TBarFailed)
        return 0.0;
    if (!useFatigue)
        return 1.0;

    double sf = 1.0 - Deg1 * TFatDamage;
    if (sf <= 0.0)
        return 0.0;

    if (TFatDamage > 1.0) {
        const double t = (TFatDamage - 1.0) / 0.04;
        if (t >= 1.0)
            return 0.0;
        sf *= 1.0 - t * t * (3.0 - 2.0 * t);
    }

    return (sf > 0.0) ? sf : 0.0;
}

// Derivative of scalefactor() with respect to the natural strain
double
ReinforcingSteel::scalefactorDeriv(void) const
{
    if (TBarFailed || !useFatigue)
        return 0.0;

    const double lin = 1.0 - Deg1 * TFatDamage;
    if (lin <= 0.0)
        return 0.0;

    double dSfDDamage = -Deg1;
    if (TFatDamage > 1.0) {
        const double t = (TFatDamage - 1.0) / 0.04;
        if (t >= 1.0)
            return 0.0;
        const double h  = 1.0 - t * t * (3.0 - 2.0 * t);
        const double dh = -6.0 * t * (1.0 - t) / 0.04;
        dSfDDamage = -Deg1 * h + lin * dh;
    }
    return dSfDDamage * TDamageRate;
}

// Slope at the start of a branch after a reversal. It decreases with the largest strain reached on
// an envelope (see also Dodd and Restrepo-Posada, 1995).
double
ReinforcingSteel::ReturnSlope(double /*dea*/) const
{
    if (TeAbsMax > -TeAbsMin)
        return Esp * (0.82 + 1.0 / (5.55 + 1000.0 * TeAbsMax));
    else
        return Esp * (0.82 + 1.0 / (5.55 - 1000.0 * TeAbsMin));
}
