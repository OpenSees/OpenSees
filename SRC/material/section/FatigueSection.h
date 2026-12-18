/********************************************************************************
Copyright (c) 2026, Akiri Seki
All rights reserved.

Redistribution and use in source and binary forms, with or without modification,
are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list
of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this
list of conditions and the following disclaimer in the documentation and/or other
materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED.
IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT,
INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE
OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED
OF THE POSSIBILITY OF SUCH DAMAGE.
******************************************************************************* */

// Written: Akiri Seki
// Created: Dec 2026
//
// Description: FatigueSection wraps another section and fails every
// response of it at once, as a fiber section whose fibers all fracture.
// Once failed, the section keeps 1e-8 of the current force and of the
// initial stiffness of the wrapped section, as FatigueMaterial does; the
// mass is kept. There are two fatigue modes, both driven from the
// analysis script:
//
// 1. Default: Coffin-Manson relationship and Miner's rule (modified
//    rainflow counting of FatigueMaterial) applied to a deformation the
//    script passes after each converged step through the parameter
//    "deformation", e.g. the normalized chord deformation of Seki and
//    Simpson (2025), J. Struct. Eng., 151(8): 04025108. Only the first
//    update after each converged step is counted.
// 2. -manual: no damage counting; the script fails the section through
//    the parameter "fail".
//
// Sensitivities (DDM) of the wrapped section are passed through; the
// damage itself is not differentiated.
//
// See OpenSees documentation for examples.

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
                   bool manual = false,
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

    double getRho(void);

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

    // sensitivity of the wrapped section (DDM)
    const Vector &getStressResultantSensitivity(int gradIndex, bool conditional);
    const Vector &getSectionDeformationSensitivity(int gradIndex);
    const Matrix &getSectionTangentSensitivity(int gradIndex);
    const Matrix &getInitialTangentSensitivity(int gradIndex);
    double getRhoSensitivity(int gradIndex);
    int commitSensitivity(const Vector &sectionDeformationGradient,
                          int gradIndex, int numGrads);

    bool isFailed(void) const {return failed;}

  private:
    void allocate(void);
    int axialRow(void);

    // Coffin-Manson + Miner's rule to calculate fatigue damage (not used with -manual)
    void countDamage(double deformation, bool tension);
    double cycleDamage(double cycles, double range) const;
    void resetDamage(void);
    static const int damageStateSize = 25;
    void getDamageState(Vector &v) const;
    void setDamageState(const Vector &v);

    SectionForceDeformation *theSection;
    bool failed;
    bool manual;      // true: failure only through "fail"
    bool counted;     // deformation already counted since the last commit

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

    Vector *s;        // stress resultant (or its sensitivity) times 1e-8
    Matrix *ks;       // tangent (or its sensitivity) times 1e-8

    int otherDbTag;
};

#endif
