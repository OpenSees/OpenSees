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

// $Revision: 1.4 $
// $Date: 2006-08-03 23:42:19 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/uniaxial/ReinforcingSteel.h,v $

/* ****************************************************************** **
** THIS FILE WAS DEVELOPED AT UC DAVIS                                **
**                                                                    **
** Programmed by: Jon Mohle (jfmohle@ucdavis.edu)                     **
** Supervisor: Sashi Kunnath (skkunnath@ucdavis.edu)                  **
**                                                                    **
********************************************************************* */
// Written: Jon Mohle
// Created: October 2003
// Updated: September 2005
//
// Updated: January 2027
// Updated by: Marin Grubišić (University of Osijek, GRIT Engineering, Osijek, Croatia;
//             marin.grubisic@gfos.hr)
//   The changes are listed in ReinforcingSteel.cpp.
//
// Description: This file contains the class definition for
// ReinforcingSteel.
//
// Overview
//   - All rules work in natural strain, e' = ln(1 + e), and true stress, f' = f*(1 + e), in which
//     the backbone is the same in tension and compression. Engineering values are used only in
//     the input, setTrialStrain(), getStress(), getTangent() and the energy.
//   - TStress and TTangent are the values without buckling and fatigue. Both effects are applied
//     in getStress() and getTangent() and do not change the rules below.
//   - Members that begin with T are trial values and those that begin with C are committed values.
//     Every T value is restored from its C value in revertToLastCommit().
//   - The state is described by a branch number, and each branch has its own Rule function:
//       -1     fractured bar
//        0     no strain yet
//        1, 2  tension and compression envelopes (the backbone with a shifted origin)
//        3, 4  reversal from envelope 1 (or 2) towards the opposite envelope
//        5, 6  reversal from branch 3 (or 4) back towards the envelope that was left
//        7, 8  reversal from branch 5 (or 6) back towards branch 3 (or 4)
//        9...  deeper sub-loops: Rules 9 to 12 are used in turn, up to LastRule_RS
//     Branches 1, 4, 5, 8, 9, 12, ... are for increasing strain, the others for decreasing strain.

#ifndef ReinforcingSteel_h
#define ReinforcingSteel_h

#include "UniaxialMaterial.h"

// LastRule_RS is the highest branch number. The material remembers LastRule_RS/2 - 2 nested
// reversals, 28 for LastRule_RS = 60. In deeper sub-loops the two innermost loops are dropped (Rules
// 11 and 12), and the stress is then wrong until the loops are closed. The former value of 20 (8
// reversals) was often too small in strain histories with slowly decreasing amplitude.
// It must be at least 12 and divisible by 4. Each pair of rules requires 12 double variables in
// sendSelf()/recvSelf(); recvSelf() checks an explicit formatVersion sentinel and supports
// backward-compatible FileDatastore restoration of legacy 207-entry (LastRule_RS = 20) databases.
const int LastRule_RS = 60;
static_assert(LastRule_RS >= 12 && LastRule_RS % 4 == 0,
              "LastRule_RS must be at least 12 and divisible by 4");

class ReinforcingSteel : public UniaxialMaterial
{
 public:
  ReinforcingSteel(int tag, double fyield, double fultimate, double youngs, double youngs_hard,
                   double estrainhard, double eultimate, int buckModel, double slenderness,
                   double alpha, double r, double gama, double Fatigue1, double Fatigue2,
                   double Degrade1, double RC1, double RC2, double RC3, double A1, double HardLim);
  ReinforcingSteel(int tag);
  ~ReinforcingSteel();

  const char *getClassType(void) const { return "ReinforcingSteel"; }

  int setTrialStrain(double strain, double strainRate = 0.0);
  double getStrain(void);
  double getStress(void);
  double getTangent(void);
  double getInitialTangent(void);

  int commitState(void);
  int revertToLastCommit(void);
  int revertToStart(void);

  UniaxialMaterial *getCopy(void);

  int sendSelf(int commitTag, Channel &theChannel);
  int recvSelf(int commitTag, Channel &theChannel,
               FEM_ObjectBroker &theBroker);

  void Print(OPS_Stream &s, int flag = 0);

  virtual double getEnergy() { return Energy; }  // by SAJalali

 protected:

 private:
  double Energy;       // cumulative engineering strain energy (by SAJalali)
  double CEngStrain;   // last committed engineering strain (for Energy)
  double CEngStress;   // last committed engineering stress (for Energy)

  double ZeroTol;       // tolerance for strains and slopes that are treated as zero
  double reduction;     // -GABuck r: 0 = full buckling, 1 = no buckling
  double fsu_fraction;  // -GABuck gama: reference stress as a fraction of the ultimate stress
  double beta;          // -GABuck beta (amplification) or -DMBuck alpha (adjustment constant)
  int    TBarFailed;    // 1 if the bar has fractured by fatigue
  int    CBarFailed;

  // Natural (true) stress-strain backbone: elastic part and ultimate point
  double Esp;    // natural elastic modulus
  double eyp;    // natural yield strain
  double fyp;    // natural yield stress
  double esup;   // natural strain at peak engineering stress
  double Esup;   // natural peak stress & post-peak natural slope: fsu*(1+esu)

  // Plateau and strain hardening part of the backbone, which depends on where the
  // plateau ends and therefore changes with -IsoHard
  struct Hardening {
    double p;      // strain hardening exponent
    double eshp;   // natural strain at onset of strain hardening
    double fshp;   // natural stress at onset of strain hardening
    double Eshp;   // natural hardening modulus contribution (E'_sh - Esup)
    double fsup;   // natural stress parameter (Esup - (esup - eshp)*Esup)
    double Eypp;   // slope of the plateau line (of the hardening line without a plateau)
    double fint;   // stress intercept of that line
    double eshpa;  // start of the quadratic transition to strain hardening
    double eshpb;  // end of the quadratic transition
    double Eshpb;  // natural tangent of the hardening curve at eshpb
  };
  Hardening TH;    // with the current plateau length (THardFact)
  Hardening H0;    // with the full plateau

  // Engineering stress-strain user inputs
  double fy;     // engineering yield strength
  double fsu;    // engineering ultimate strength
  double Es;     // engineering elastic modulus
  double Esh;    // engineering initial hardening modulus
  double esh;    // engineering hardening strain
  double esu;    // engineering ultimate strain

  // Isotropic hardening / diminishing yield plateau parameters
  double a1;         // -IsoHard a1: loss of plateau length per plastic strain (0 = off)
  double hardLim;    // -IsoHard limit: smallest remaining fraction of the plateau
  double THardFact;  // remaining fraction of the plateau, used for TH
  double CHardFact;
  double TRevFact;   // the same fraction for the present reversal branch (3 or 4)
  double CRevFact;

  // Fatigue & buckling parameters
  // Plastic strain of the half cycle on each branch: [0] tension envelope, [1] compression
  // envelope, [(branch + 1)/2] for the other branches
  double T_ePlastic[LastRule_RS / 2 + 1];
  double C_ePlastic[LastRule_RS / 2 + 1];
  double TFatDamage;   // Miner's sum over all half cycles; the bar fractures above 1
  double CFatDamage;
  double LDratio;      // slenderness ratio of the bar between its supports
  double Fat1;         // Coffin-Manson constant Cf
  double Fat2;         // 1/alpha
  double Deg1;         // strength loss per unit damage, (Cf/Cd)^(1/alpha)
  bool   useFatigue;
  int    BuckleModel;  // 0 = none, 1 = Gomes and Appleton, 2 = Dhakal and Maekawa

  // d(fatigue damage)/d(natural strain), for the consistent tangent
  double TDamageRate;
  double CDamageRate;

  // Menegotto-Pinto calibration constants (-MPCurveParams), see SetTRp()
  double RC1;
  double RC2;
  double RC3;

  // Menegotto-Pinto curve of the present branch, from point a (start) to point b (target),
  // see SetMP()
  double TR;     // exponent
  double Tfch;   // stress that fixes where the curve bends
  double TQ;     // ratio of the final to the initial slope; 1 = straight line
  double TEsec;  // slope of the chord from a to b
  double Tea;    // strain, stress and slope at the start
  double Tfa;
  double TEa;
  double Teb;    // strain, stress and slope at the target
  double Tfb;
  double TEb;

  // Target strain of the branches that are started by Rules 9 and 10
  double Tre;
  double Cre;

  // Committed curves of all open branches, so that an outer curve can be resumed when a sub-loop
  // is closed. Index (branch + 1)/2: [2] branch 3 or 4, [3] branch 5 or 6, and so on.
  double CR[LastRule_RS / 2 + 1];
  double Cfch[LastRule_RS / 2 + 1];
  double CQ[LastRule_RS / 2 + 1];
  double CEsec[LastRule_RS / 2 + 1];
  double Cea[LastRule_RS / 2 + 1];
  double Cfa[LastRule_RS / 2 + 1];
  double CEa[LastRule_RS / 2 + 1];
  double Ceb[LastRule_RS / 2 + 1];
  double Cfb[LastRule_RS / 2 + 1];
  double CEb[LastRule_RS / 2 + 1];

  // Trial/committed reversal points (strain and stress) from the tension ([0]) and compression
  // ([1]) envelopes, used to measure envelope/reversal half-cycle plastic strain continuously
  double Te_env[2];
  double Ce_env[2];
  double Tfa_env[2];
  double Cfa_env[2];

  // Trial history variables
  int    TBranchNum;    // present branch, see the overview above
  int    TBranchMem;    // index of its curve in the arrays above
  double Teo_p;         // origin (strain shift) of the tension envelope
  double Teo_n;         // origin of the compression envelope
  double Temax;         // largest strain on the tension envelope, from Teo_p
  double Temin;         // smallest strain on the compression envelope, from Teo_n
  double TeAbsMax;      // largest and smallest total strain at a reversal from an envelope
  double TeAbsMin;
  double TeCumPlastic;  // plastic strain summed over all half cycles (for -IsoHard)
  double TeCross;  // zero-stress crossing strain after max tension (for buckling)

  // Committed history variables
  int    CBranchNum;
  double Ceo_p;
  double Ceo_n;
  double Cemax;
  double Cemin;
  double CeAbsMax;
  double CeAbsMin;
  double CeCumPlastic;
  double CeCross;

  // Trial state variables (in natural coordinates, unbuckled & unfatigued)
  double TStrain;
  double TStress;
  double TTangent;

  // Committed state variables (in natural coordinates, unbuckled & unfatigued)
  double CStrain;
  double CStress;
  double CTangent;

  // Private helper methods
  // Backbone and buckling
  double Backbone_f(double ess) const { return Backbone_f(ess, TH); }
  double Backbone_E(double ess) const { return Backbone_E(ess, TH); }
  double Backbone_f(double ess, const Hardening &H) const;
  double Backbone_E(double ess, const Hardening &H) const;
  void   Dhakal_ratio(double ess, double &phi, double &dPhi) const;
  double Buckled_stress_Dhakal(double ess, double fss) const;
  double Buckled_stress_Gomes(double ess, double fss) const;
  double Buckled_mod_Gomes(double ess, double fss, double Ess) const;
  double Buckled_mod_Dhakal(double ess, double fss, double Ess) const;

  // Menegotto-Pinto curves
  double MP_f(double e) const;
  double MP_E(double e) const;
  int    SetMP(void);
  void   SetTRp(void);
  void   SetTRn(void);
  void   SetPastCurve(int branch);

  // Branches
  int    BranchDriver(int res);
  int    Rule1(int res);
  int    Rule2(int res);
  int    Rule3(int res);
  int    Rule4(int res);
  int    Rule5(int res);
  int    Rule6(int res);
  int    Rule7(int res);
  int    Rule8(int res);
  int    Rule9(int res);
  int    Rule10(int res);
  int    Rule11(int res);
  int    Rule12(int res);

  // Format versioning for sendSelf/recvSelf (and legacy 207-entry FileDatastore restore)
  int recvLegacySelf(const Vector &legacy);

  // Fatigue, strength reduction and plateau length
  double damage(double ehalfPlastic) const;
  double damageDeriv(double ehalfPlastic) const;
  void   setPlasticStrain(int branch, double ehalfPlastic);
  void   growPlasticStrain(int branch, double ehalfPlastic, int dir);
  double getPlasticStrain(double ehalf, double stressAmp) const;
  double scalefactor(void) const;
  double scalefactorDeriv(void) const;
  double ReturnSlope(double dea) const;
  void   updateHardeningLocation(double PlasticStrain);
  Hardening hardeningAt(double factor) const;
  void   returnToReversalBranch(double ePos, double eoA, double eoB);
  void   clampMPSlopes(void);
};

#endif
