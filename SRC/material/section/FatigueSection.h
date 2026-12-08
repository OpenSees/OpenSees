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

// Written: Akiri Seki
// Created: Dec 2026
//
// Description: FatigueSection wraps another section and, once failed,
// reduces the selected response codes (P, Mz, Vy, My, Vz, T) to a small
// residual fraction (1e-8) of the current force and of the initial
// stiffness, as FatigueMaterial does. If no codes are given, every
// response of the wrapped section fails. There are two ways to fail it,
// both driven from the analysis script:
//
// 1. Default: the section accumulates fatigue damage with the
//    Coffin-Manson relationship and Miner's rule (modified rainflow
//    counting of FatigueMaterial) from a deformation the script passes
//    once per converged step through the parameter "deformation", e.g.
//    the normalized chord deformation dbar = (L - L0)/(k*L0) of
//    Seki and Simpson (2025), J. Struct. Eng., 151(8): 04025108:
//
//      section Fatigue 2 1 <P Mz ...> <-E0 E0> <-m m> <-Dmax Dmax> <-min min> <-max max>
//      parameter 2 element 1 section 2 deformation
//      updateParameter 2 $dbar
//
//    The section fails when the damage reaches Dmax.
//
// 2. With -manual, the script fails it directly through the parameter
//    "fail":
//
//      section Fatigue 2 1 <P Mz ...> -manual
//      parameter 1 element 1 section 2 fail
//      updateParameter 1 1
//
// Failure is one-way: it is only undone by revertToStart.

#ifndef FatigueSection_h
#define FatigueSection_h

#include <SectionForceDeformation.h>

#include <Vector.h>
#include <Matrix.h>
#include <ID.h>

class FatigueSection : public SectionForceDeformation
{
  public:
    FatigueSection();
    // manual = true: failure only through the "fail" parameter, and the
    // Coffin-Manson parameters are not used
    FatigueSection(int tag, SectionForceDeformation &theSection,
                   const ID &failCodes, bool manual = false,
                   double E0 = 0.0307, double m = -0.481,
                   double Dmax = 1.0,
                   double minDef = -1.0e16, double maxDef = 1.0e16);
    ~FatigueSection();

    const char *getClassType(void) const {return "FatigueSection";};

    int   setTrialSectionDeformation(const Vector &deforms);
    const Vector &getSectionDeformation(void);

    const Vector &getStressResultant(void);
    const Matrix &getSectionTangent(void);
    const Matrix &getInitialTangent(void);

    int   commitState(void);
    int   revertToLastCommit(void);
    int   revertToStart(void);

    SectionForceDeformation *getCopy(void);
    const ID &getType(void);
    int getOrder(void) const;

    int sendSelf(int cTag, Channel &theChannel);
    int recvSelf(int cTag, Channel &theChannel,
                 FEM_ObjectBroker &theBroker);

    Response *setResponse(const char **argv, int argc, OPS_Stream &s);
    int getResponse(int responseID, Information &info);

    void Print(OPS_Stream &s, int flag = 0);

    int setParameter(const char **argv, int argc, Parameter &param);
    int updateParameter(int parameterID, Information &info);

    bool isFailed(void) const {return failed;}

  private:
    int setFailedRows(void);
    const Matrix &scaleRows(const Matrix &k);
    int axialRow(void);

    // Coffin-Manson + Miner's rule to calculate fatigue damage (not used with -manual)
    void countDamage(double deformation, bool tension);
    double cycleDamage(double cycles, double range) const;
    void resetDamage(void);
    static const int damageStateSize = 25;
    void getDamageState(Vector &v) const;
    void setDamageState(const Vector &v);

    SectionForceDeformation *theSection;
    ID failCodes;     // section response codes that fail
    ID failedRow;     // 1 if row i of the section response fails
    bool failed;
    bool manual;      // true: failure only through "fail"

    // Coffin-Manson parameters and deformation limits
    double E0;
    double m;
    double Dmax;
    double minDef;
    double maxDef;

    // modified rainflow counting, same as FatigueMaterial
    double DI;        // damage index
    double X;         // range in consideration
    double Y;         // previous adjacent range
    double A;         // peak or valley 1
    double B;         // peak or valley 2
    double C;         // peak or valley 3
    double D;         // peak or valley 4
    int PCC;          // previous cycle counter flag
    int R1F;          // flag for first peak count
    double cSlope;    // current slope
    double PS;        // previous slope
    double EP;        // previous deformation
    int SF;           // start flag: 0 before the first deformation
    double DL;        // damage if the current deformation were the last peak

    // for recording ranges (SRx) and number of cycles (NCx)
    double SR1, NC1, SR2, NC2, SR3, NC3;

    Vector *s;        // scaled stress resultant
    Matrix *ks;       // scaled tangent

    int otherDbTag;

    static const double residual;
};

#endif
