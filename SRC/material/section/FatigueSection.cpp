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
// Description: Implementation of FatigueSection. See FatigueSection.h.
// The damage counting follows FatigueMaterial::commitState() (Uriz and
// Mahin), with the strain replaced by the deformation passed through the
// "deformation" parameter.

#include <FatigueSection.h>

#include <math.h>
#include <string.h>

#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <Information.h>
#include <Parameter.h>
#include <MaterialResponse.h>
#include <classTags.h>
#include <elementAPI.h>

// Fraction of the original force and stiffness kept by a failed response
const double FatigueSection::residual = 1.0e-8;

static int
parseSectionCode(const char *type)
{
  if (strcmp(type, "Mz") == 0) return SECTION_RESPONSE_MZ;
  if (strcmp(type, "P")  == 0) return SECTION_RESPONSE_P;
  if (strcmp(type, "Vy") == 0) return SECTION_RESPONSE_VY;
  if (strcmp(type, "My") == 0) return SECTION_RESPONSE_MY;
  if (strcmp(type, "Vz") == 0) return SECTION_RESPONSE_VZ;
  if (strcmp(type, "T")  == 0) return SECTION_RESPONSE_T;
  return SECTION_RESPONSE_NONE;
}

static const char *
sectionCodeName(int code)
{
  switch (code) {
  case SECTION_RESPONSE_MZ: return "Mz";
  case SECTION_RESPONSE_P:  return "P";
  case SECTION_RESPONSE_VY: return "Vy";
  case SECTION_RESPONSE_MY: return "My";
  case SECTION_RESPONSE_VZ: return "Vz";
  case SECTION_RESPONSE_T:  return "T";
  default:                  return "?";
  }
}

static int
sign(double a)
{
  if (a < 0)
    return -1;
  else if (a == 0)
    return 0;
  else
    return 1;
}

void *
OPS_FatigueSection(void)
{
  if (OPS_GetNumRemainingInputArgs() < 2) {
    opserr << "WARNING insufficient arguments\n";
    opserr << "Want: section Fatigue tag? secTag? <code1? code2? ...>"
           << " <-E0 E0?> <-m m?> <-Dmax Dmax?> <-min min?> <-max max?>\n"
           << "  or: section Fatigue tag? secTag? <code1? code2? ...> -manual\n"
           << "  (no codes: all responses of secTag fail)"
           << endln;
    return 0;
  }

  int idata[2];
  int numdata = 2;
  if (OPS_GetIntInput(&numdata, idata) < 0) {
    opserr << "WARNING invalid section Fatigue tag or secTag" << endln;
    return 0;
  }
  int tag = idata[0];
  int secTag = idata[1];

  SectionForceDeformation *theSec = OPS_getSectionForceDeformation(secTag);
  if (theSec == 0) {
    opserr << "WARNING section " << secTag << " does not exist\n";
    opserr << "section Fatigue: " << tag << endln;
    return 0;
  }

  // Default: Coffin-Manson damage, with the parameters of Seki and
  // Simpson (2025). -manual: failure only through the "fail" parameter.
  bool manual = false;
  bool damageOption = false;
  double E0 = 0.0307;
  double m = -0.481;
  double Dmax = 1.0;
  double minDef = -1.0e16;
  double maxDef = 1.0e16;

  ID codes(0, 6);
  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char *type = OPS_GetString();

    if (type[0] == '-') {
      double *value = 0;
      if (strcmp(type, "-manual") == 0) {
        manual = true;
        continue;
      }
      else if (strcmp(type, "-E0") == 0)
        value = &E0;
      else if (strcmp(type, "-m") == 0)
        value = &m;
      else if (strcmp(type, "-Dmax") == 0)
        value = &Dmax;
      else if (strcmp(type, "-min") == 0)
        value = &minDef;
      else if (strcmp(type, "-max") == 0)
        value = &maxDef;
      else {
        opserr << "WARNING unknown option " << type << "\n";
        opserr << "section Fatigue: " << tag << endln;
        return 0;
      }

      int one = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 ||
          OPS_GetDoubleInput(&one, value) < 0) {
        opserr << "WARNING invalid value for " << type << "\n";
        opserr << "section Fatigue: " << tag << endln;
        return 0;
      }
      damageOption = true;
      continue;
    }

    int code = parseSectionCode(type);
    if (code == SECTION_RESPONSE_NONE) {
      opserr << "WARNING invalid code " << type
             << " (want P, Mz, Vy, My, Vz, or T)\n";
      opserr << "section Fatigue: " << tag << endln;
      return 0;
    }
    codes[codes.Size()] = code;
  }

  // no codes given: every response of the wrapped section fails
  if (codes.Size() == 0) {
    const ID &type = theSec->getType();
    int order = theSec->getOrder();
    for (int i = 0; i < order; i++)
      codes[i] = type(i);
  }

  if (manual && damageOption) {
    opserr << "WARNING section Fatigue " << tag
           << ": -E0, -m, -Dmax, -min and -max cannot be used with -manual\n";
    return 0;
  }

  FatigueSection *theSection = new FatigueSection(tag, *theSec, codes, manual,
                                                  E0, m, Dmax, minDef, maxDef);
  if (theSection->getOrder() == 0) {
    // constructor reported the problem
    delete theSection;
    return 0;
  }

  return theSection;
}

FatigueSection::FatigueSection(int tag, SectionForceDeformation &theSec,
                               const ID &codes, bool isManual,
                               double e0, double slope_m, double dmax,
                               double defMin, double defMax)
  : SectionForceDeformation(tag, SEC_TAG_FatigueSection),
    theSection(0), failCodes(codes), failedRow(0), failed(false),
    manual(isManual), E0(e0), m(slope_m), Dmax(dmax),
    minDef(defMin), maxDef(defMax),
    s(0), ks(0), otherDbTag(0)
{
  this->resetDamage();

  if (!manual && (Dmax > 1.0 || Dmax < 0.0)) {
    opserr << "FatigueSection::FatigueSection - Dmax must be between 0 and 1,"
           << " assuming Dmax = 1; section Fatigue: " << tag << endln;
    Dmax = 1.0;
  }

  theSection = theSec.getCopy();
  if (theSection == 0) {
    opserr << "FatigueSection::FatigueSection -- failed to get copy of section "
           << theSec.getTag() << endln;
    return;
  }

  if (this->setFailedRows() < 0) {
    delete theSection;
    theSection = 0;
    return;
  }

  // the pseudo-peak check of the damage counting needs the axial force
  if (!manual && this->axialRow() < 0) {
    opserr << "FatigueSection::FatigueSection -- Coffin-Manson damage needs a section"
           << " with a P response (or use -manual); section Fatigue: "
           << this->getTag() << endln;
    delete theSection;
    theSection = 0;
    return;
  }
}

FatigueSection::FatigueSection()
  : SectionForceDeformation(0, SEC_TAG_FatigueSection),
    theSection(0), failCodes(0), failedRow(0), failed(false),
    manual(false), E0(0.0307), m(-0.481), Dmax(1.0),
    minDef(-1.0e16), maxDef(1.0e16),
    s(0), ks(0), otherDbTag(0)
{
  this->resetDamage();
}

FatigueSection::~FatigueSection()
{
  if (theSection != 0)
    delete theSection;
  if (s != 0)
    delete s;
  if (ks != 0)
    delete ks;
}

// Mark which rows of the wrapped section response fail, and size the
// work storage. Returns -1 if a code is not in the wrapped section.
int
FatigueSection::setFailedRows(void)
{
  const ID &type = theSection->getType();
  int order = theSection->getOrder();

  failedRow.resize(order);
  failedRow.Zero();

  for (int j = 0; j < failCodes.Size(); j++) {
    bool found = false;
    for (int i = 0; i < order; i++) {
      if (type(i) == failCodes(j)) {
        failedRow(i) = 1;
        found = true;
      }
    }
    if (!found) {
      opserr << "FatigueSection::FatigueSection -- section "
             << theSection->getTag() << " has no " << sectionCodeName(failCodes(j))
             << " response; section Fatigue: " << this->getTag() << endln;
      return -1;
    }
  }

  if (s == 0 || s->Size() != order) {
    if (s != 0) delete s;
    if (ks != 0) delete ks;
    s = new Vector(order);
    ks = new Matrix(order, order);
  }

  return 0;
}

// Row of the axial force P in the wrapped section response, or -1
int
FatigueSection::axialRow(void)
{
  const ID &type = theSection->getType();
  int order = theSection->getOrder();
  for (int i = 0; i < order; i++)
    if (type(i) == SECTION_RESPONSE_P)
      return i;
  return -1;
}

// Scale the failed rows of a wrapped-section matrix by the residual
const Matrix &
FatigueSection::scaleRows(const Matrix &k)
{
  *ks = k;
  int order = ks->noRows();
  for (int i = 0; i < order; i++)
    if (failedRow(i) == 1)
      for (int j = 0; j < order; j++)
        (*ks)(i, j) *= residual;
  return *ks;
}

void
FatigueSection::resetDamage(void)
{
  DI = 0;
  X = 0;
  Y = 0;
  A = 0;
  B = 0;
  C = 0;
  D = 0;
  PCC = 0;
  R1F = 0;
  cSlope = 0;
  PS = 0;
  EP = 0;
  SF = 0;
  DL = 0;

  SR1 = 0;
  NC1 = 0;
  SR2 = 0;
  NC2 = 0;
  SR3 = 0;
  NC3 = 0;
}

// Miner's rule contribution of a number of cycles at a range
double
FatigueSection::cycleDamage(double cycles, double range) const
{
  return cycles / fabs(pow((range/E0), 1/m));
}

// Count the deformation of one converged step, as in
// FatigueMaterial::commitState(). tension tells whether failure between
// peaks (a pseudo peak) is allowed, as FatigueMaterial does for a
// positive stress. Sets failed when the damage reaches Dmax.
void
FatigueSection::countDamage(double eps, bool tension)
{
  // NOTE (from FatigueMaterial): damage is not accumulated for ranges
  // smaller than 1e-10, to avoid floating point errors. This is meant
  // for low-cycle fatigue.

  // for recorder
  SR1 = 0;
  NC1 = 0;

  // No need to continue once failed
  if (failed)
    return;

  // Simple check to see if we reached the deformation limits
  if (eps >= maxDef || eps <= minDef) {
    failed = true;
    DI = Dmax;
    DL = Dmax;
    return;
  }

  // Initialize the fatigue parameters if they have not been yet
  if (SF == 0) {
    A = eps;
    SF = 1;
    EP = eps;
    PCC = 0;
    B = 0;
    C = 0;
    D = 0;
  }

  // Determine the slope of the deformation history
  if (EP == eps)
    cSlope = PS;          // no real slope here
  else
    cSlope = eps - EP;

  // If we are at a peak or a valley, then check for damage
  if (sign(PS) != sign(cSlope) && sign(PS) != 0) {

    if (R1F == 0) {       // mark second peak

      B = EP;
      Y = fabs(B-A);
      R1F = 1;

    } else {              // start at least the third peak

      // begin modified rainflow cycle counting
      if (PCC == 1) {
        D = EP;
        X = fabs(D-C);
      } else {
        C = EP;
        X = fabs(C-B);
      }

      if (X < Y) {

        PCC = PCC + 1;

        if (PCC == 1) {
          Y = fabs(C-B);
        } else if (PCC == 2) {
          // Count X = |D-C| as a 1.0 cycle
          DI = DI + cycleDamage(1.0, X);
          SR1 = X;
          NC1 = 1.0;
          // Reset parameters
          D = 0;
          C = 0;
          Y = fabs(B-A);
          PCC = 0;
        }

      } else {

        if (PCC == 1) {

          // Count Y = |C-B| as a 1.0 cycle
          DI = DI + cycleDamage(1.0, Y);
          SR1 = Y;
          NC1 = 1.0;
          // Reset parameters
          B = D;
          C = 0;
          D = 0;
          Y = fabs(B-A);
          PCC = 0;

        } else {

          // Count Y = |A-B| as a 0.5 cycle
          DI = DI + cycleDamage(0.5, Y);
          SR1 = Y;
          NC1 = 0.5;
          // Reset parameters
          A = B;
          B = C;
          C = 0;
          D = 0;
          Y = X;
          PCC = 0;
        }
      }
    }

    // Flag failure if we have reached that point
    if (DI >= Dmax)
      failed = true;
    DL = DI;
  }

  if (!failed) {

    // Check for damage although we may not be at a peak at all. Store
    // the damage as if this were the last peak (DL); commit it to DI
    // only if failure occurs.
    if (B == 0 && C == 0 && D == 0) {

      // If we have not yet found the second peak
      X = fabs(eps - A);

      if (fabs(X) < 1e-10) {
        DL = DI;
        SR2 = 0.0;
        NC2 = 0.0;
        SR3 = 0.0;
        NC3 = 0.0;
      } else {
        DL = DI + cycleDamage(0.5, X);
        SR2 = X;
        NC2 = 0.5;
        SR3 = 0.0;
        NC3 = 0.0;
      }

    } else if (B != 0 && C == 0 && D == 0) {

      // On our way to find point C. Range Y defined, no X yet
      X = fabs(eps - B);

      if (fabs(X) < 1e-10) {
        DL = DI;
        SR2 = 0.0;
        NC2 = 0.0;
      } else {
        DL = DI + cycleDamage(0.5, X);
        SR2 = X;
        NC2 = 0.5;
      }

      if (fabs(Y) < 1e-10) {
        SR3 = 0.0;
        NC3 = 0.0;
      } else {
        DL = DL + cycleDamage(0.5, Y);
        SR3 = Y;
        NC3 = 0.5;
      }

    } else if (B != 0 && C != 0 && D == 0) {

      // Two ranges stored, but no cycles for either stored. Either
      // 1.) |A-D| is the predominant 1/2 cycle and |B-C| a small full
      //     cycle, or
      // 2.) one full cycle at |D-C| and a 1/2 cycle at |A-B|.

      if (fabs(A-eps) > fabs(A-B)) {

        // count 1/2 cycle at |D-A| and one full cycle at |B-C|
        X = fabs(eps-A);

        if (fabs(Y) < 1e-10) {
          DL = DI;
          SR3 = 0.0;
          NC3 = 0.0;
        } else {
          DL = DI + cycleDamage(1.0, Y);
          SR3 = Y;
          NC3 = 1.0;
        }

        if (fabs(X) < 1e-10) {
          SR2 = 0.0;
          NC2 = 0.0;
        } else {
          DL = DL + cycleDamage(0.5, X);
          SR2 = X;
          NC2 = 0.5;
        }

      } else {

        // one full cycle of |C-D| and 1/2 cycle of |A-B|
        if (fabs(C-eps) < 1e-10) {
          DL = DI;
          SR3 = 0.0;
          NC3 = 0.0;
        } else {
          DL = DI + cycleDamage(1.0, fabs(C-eps));
          SR3 = fabs(C-eps);
          NC3 = 1.0;
        }

        if (fabs(A-B) < 1e-10) {
          SR2 = 0.0;
          NC2 = 0.0;
        } else {
          DL = DL + cycleDamage(0.5, fabs(A-B));
          SR2 = fabs(A-B);
          NC2 = 0.5;
        }
      }
    }

    // Did we fail before a peak? Only in tension, as FatigueMaterial
    // does for a positive stress.
    if (DL > Dmax && tension) {
      DI = DL;
      failed = true;
    }
  }

  PS = cSlope;     // previous slope
  EP = eps;        // previous deformation
}

// Coffin-Manson parameters and counting state, for send/recv
void
FatigueSection::getDamageState(Vector &v) const
{
  v(0) = E0;
  v(1) = m;
  v(2) = Dmax;
  v(3) = minDef;
  v(4) = maxDef;
  v(5) = DI;
  v(6) = X;
  v(7) = Y;
  v(8) = A;
  v(9) = B;
  v(10) = C;
  v(11) = D;
  v(12) = PCC;
  v(13) = R1F;
  v(14) = cSlope;
  v(15) = PS;
  v(16) = EP;
  v(17) = SF;
  v(18) = DL;
  v(19) = SR1;
  v(20) = NC1;
  v(21) = SR2;
  v(22) = NC2;
  v(23) = SR3;
  v(24) = NC3;
}

void
FatigueSection::setDamageState(const Vector &v)
{
  E0 = v(0);
  m = v(1);
  Dmax = v(2);
  minDef = v(3);
  maxDef = v(4);
  DI = v(5);
  X = v(6);
  Y = v(7);
  A = v(8);
  B = v(9);
  C = v(10);
  D = v(11);
  PCC = (int)v(12);
  R1F = (int)v(13);
  cSlope = v(14);
  PS = v(15);
  EP = v(16);
  SF = (int)v(17);
  DL = v(18);
  SR1 = v(19);
  NC1 = v(20);
  SR2 = v(21);
  NC2 = v(22);
  SR3 = v(23);
  NC3 = v(24);
}

int
FatigueSection::setTrialSectionDeformation(const Vector &deforms)
{
  return theSection->setTrialSectionDeformation(deforms);
}

const Vector &
FatigueSection::getSectionDeformation(void)
{
  return theSection->getSectionDeformation();
}

const Vector &
FatigueSection::getStressResultant(void)
{
  const Vector &sWrapped = theSection->getStressResultant();
  if (!failed)
    return sWrapped;

  *s = sWrapped;
  int order = s->Size();
  for (int i = 0; i < order; i++)
    if (failedRow(i) == 1)
      (*s)(i) *= residual;
  return *s;
}

const Matrix &
FatigueSection::getSectionTangent(void)
{
  if (!failed)
    return theSection->getSectionTangent();
  // as FatigueMaterial: once failed, the residual is a fraction of the
  // initial tangent, so it does not depend on the state at failure
  return this->scaleRows(theSection->getInitialTangent());
}

const Matrix &
FatigueSection::getInitialTangent(void)
{
  const Matrix &kWrapped = theSection->getInitialTangent();
  if (!failed)
    return kWrapped;
  return this->scaleRows(kWrapped);
}

int
FatigueSection::commitState(void)
{
  return theSection->commitState();
}

// Failure is one-way, so it is kept on revert to the last commit
int
FatigueSection::revertToLastCommit(void)
{
  return theSection->revertToLastCommit();
}

int
FatigueSection::revertToStart(void)
{
  failed = false;
  this->resetDamage();
  return theSection->revertToStart();
}

SectionForceDeformation *
FatigueSection::getCopy(void)
{
  FatigueSection *theCopy = new FatigueSection(this->getTag(), *theSection,
                                               failCodes, manual,
                                               E0, m, Dmax, minDef, maxDef);
  theCopy->failed = failed;

  static Vector state(damageStateSize);
  this->getDamageState(state);
  theCopy->setDamageState(state);

  return theCopy;
}

const ID &
FatigueSection::getType(void)
{
  return theSection->getType();
}

int
FatigueSection::getOrder(void) const
{
  return (theSection != 0) ? theSection->getOrder() : 0;
}

int
FatigueSection::setParameter(const char **argv, int argc, Parameter &param)
{
  if (argc < 1)
    return -1;

  if (strcmp(argv[0], "fail") == 0) {
    if (!manual) {
      opserr << "WARNING FatigueSection::setParameter - section " << this->getTag()
             << " fails from Coffin-Manson damage; the fail parameter needs -manual\n";
      return -1;
    }
    param.setValue(failed ? 1.0 : 0.0);
    return param.addObject(1, this);
  }

  if (strcmp(argv[0], "deformation") == 0) {
    if (manual) {
      opserr << "WARNING FatigueSection::setParameter - section " << this->getTag()
             << " uses -manual; the deformation parameter is not available\n";
      return -1;
    }
    param.setValue(0.0);
    return param.addObject(2, this);
  }

  return theSection->setParameter(argv, argc, param);
}

int
FatigueSection::updateParameter(int parameterID, Information &info)
{
  if (parameterID == 1 && manual) {
    // one-way: a value of 0 does not restore the section
    if (info.theDouble > 0.5)
      failed = true;
    return 0;
  }

  if (parameterID == 2 && !manual) {
    // one converged step of the deformation history; failure between
    // peaks is only allowed while the wrapped section is in tension
    bool wasFailed = failed;
    bool tension = theSection->getStressResultant()(this->axialRow()) > 0.0;
    this->countDamage(info.theDouble, tension);
    if (failed && !wasFailed)
      opserr << "FatigueSection: section tag " << this->getTag()
             << " failed, damage index " << DI << endln;
    return 0;
  }

  return -1;
}

Response *
FatigueSection::setResponse(const char **argv, int argc, OPS_Stream &output)
{
  if (argc > 0 && strcmp(argv[0], "fail") == 0) {
    output.tag("SectionOutput");
    output.attr("secType", this->getClassType());
    output.attr("secTag", this->getTag());
    output.tag("ResponseType", "fail");
    output.endTag();
    return new MaterialResponse(this, 100, 0.0);
  }

  if (argc > 0 && !manual && strcmp(argv[0], "damage") == 0) {
    output.tag("SectionOutput");
    output.attr("secType", this->getClassType());
    output.attr("secTag", this->getTag());
    output.tag("ResponseType", "DI");
    output.endTag();
    return new MaterialResponse(this, 101, 0.0);
  }

  if (argc > 0 && !manual && strcmp(argv[0], "cyclesAndRange") == 0) {
    output.tag("SectionOutput");
    output.attr("secType", this->getClassType());
    output.attr("secTag", this->getTag());
    output.tag("ResponseType", "NC1");
    output.tag("ResponseType", "SR1");
    output.tag("ResponseType", "NC2");
    output.tag("ResponseType", "SR2");
    output.tag("ResponseType", "NC3");
    output.tag("ResponseType", "SR3");
    output.endTag();
    return new MaterialResponse(this, 102, Vector(6));
  }

  Response *theResponse = SectionForceDeformation::setResponse(argv, argc, output);

  if (theResponse == 0)
    theResponse = theSection->setResponse(argv, argc, output);

  return theResponse;
}

int
FatigueSection::getResponse(int responseID, Information &info)
{
  if (responseID == 100)
    return info.setDouble(failed ? 1.0 : 0.0);

  if (responseID == 101)
    return info.setDouble(DI);

  if (responseID == 102) {
    static Vector cyclesAndRange(6);
    cyclesAndRange(0) = NC1;
    cyclesAndRange(1) = SR1;
    cyclesAndRange(2) = NC2;
    cyclesAndRange(3) = SR2;
    cyclesAndRange(4) = NC3;
    cyclesAndRange(5) = SR3;
    return info.setVector(cyclesAndRange);
  }

  return SectionForceDeformation::getResponse(responseID, info);
}

int
FatigueSection::sendSelf(int cTag, Channel &theChannel)
{
  int res = 0;

  if (otherDbTag == 0)
    otherDbTag = theChannel.getDbTag();

  int numCodes = failCodes.Size();

  static ID data(7);
  data(0) = this->getTag();
  data(1) = otherDbTag;
  data(2) = numCodes;
  data(3) = failed ? 1 : 0;
  data(4) = theSection->getClassTag();
  data(6) = manual ? 1 : 0;

  int secDbTag = theSection->getDbTag();
  if (secDbTag == 0) {
    secDbTag = theChannel.getDbTag();
    if (secDbTag != 0)
      theSection->setDbTag(secDbTag);
  }
  data(5) = secDbTag;

  res += theChannel.sendID(this->getDbTag(), cTag, data);
  if (res < 0) {
    opserr << "FatigueSection::sendSelf -- could not send data ID\n";
    return res;
  }

  res += theChannel.sendID(otherDbTag, cTag, failCodes);
  if (res < 0) {
    opserr << "FatigueSection::sendSelf -- could not send codes\n";
    return res;
  }

  if (!manual) {
    static Vector state(damageStateSize);
    this->getDamageState(state);
    res += theChannel.sendVector(otherDbTag, cTag, state);
    if (res < 0) {
      opserr << "FatigueSection::sendSelf -- could not send damage state\n";
      return res;
    }
  }

  res += theSection->sendSelf(cTag, theChannel);
  if (res < 0) {
    opserr << "FatigueSection::sendSelf -- could not send section\n";
    return res;
  }

  return res;
}

int
FatigueSection::recvSelf(int cTag, Channel &theChannel,
                         FEM_ObjectBroker &theBroker)
{
  int res = 0;

  static ID data(7);
  res += theChannel.recvID(this->getDbTag(), cTag, data);
  if (res < 0) {
    opserr << "FatigueSection::recvSelf -- could not receive data ID\n";
    return res;
  }

  this->setTag(data(0));
  otherDbTag = data(1);
  int numCodes = data(2);
  failed = (data(3) == 1);
  int secClassTag = data(4);
  manual = (data(6) == 1);

  failCodes.resize(numCodes);
  res += theChannel.recvID(otherDbTag, cTag, failCodes);
  if (res < 0) {
    opserr << "FatigueSection::recvSelf -- could not receive codes\n";
    return res;
  }

  if (!manual) {
    static Vector state(damageStateSize);
    res += theChannel.recvVector(otherDbTag, cTag, state);
    if (res < 0) {
      opserr << "FatigueSection::recvSelf -- could not receive damage state\n";
      return res;
    }
    this->setDamageState(state);
  } else {
    this->resetDamage();
  }

  if (theSection == 0 || theSection->getClassTag() != secClassTag) {
    if (theSection != 0)
      delete theSection;
    theSection = theBroker.getNewSection(secClassTag);
    if (theSection == 0) {
      opserr << "FatigueSection::recvSelf -- could not get a section with classTag "
             << secClassTag << endln;
      return -1;
    }
  }

  theSection->setDbTag(data(5));
  res += theSection->recvSelf(cTag, theChannel, theBroker);
  if (res < 0) {
    opserr << "FatigueSection::recvSelf -- could not receive section\n";
    return res;
  }

  if (this->setFailedRows() < 0)
    return -1;

  return res;
}

void
FatigueSection::Print(OPS_Stream &s, int flag)
{
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << "\t\t\t{";
    s << "\"name\": \"" << this->getTag() << "\", ";
    s << "\"type\": \"FatigueSection\", ";
    s << "\"section\": \"" << theSection->getTag() << "\", ";
    s << "\"dof\": [";
    for (int i = 0; i < failCodes.Size(); i++) {
      s << "\"" << sectionCodeName(failCodes(i)) << "\"";
      if (i < failCodes.Size() - 1)
        s << ", ";
    }
    s << "], ";
    if (manual) {
      s << "\"manual\": 1, ";
    } else {
      s << "\"E0\": " << E0 << ", ";
      s << "\"m\": " << m << ", ";
      s << "\"Dmax\": " << Dmax << ", ";
      s << "\"damage\": " << DI << ", ";
    }
    s << "\"failed\": " << (failed ? 1 : 0) << "}";
    return;
  }

  if (flag == OPS_PRINT_PRINTMODEL_MATERIAL) {
    theSection->Print(s, flag);
    return;
  }

  s << "\nFatigueSection, tag: " << this->getTag() << endln;
  s << "\tSection, tag: " << theSection->getTag() << endln;
  s << "\tFail codes:";
  for (int i = 0; i < failCodes.Size(); i++)
    s << " " << sectionCodeName(failCodes(i));
  s << endln;
  if (manual) {
    s << "\tFailure: manual (fail parameter)" << endln;
  } else {
    s << "\tCoffin-Manson: E0: " << E0 << " m: " << m << " Dmax: " << Dmax << endln;
    s << "\tDeformation limits: " << minDef << " " << maxDef << endln;
    s << "\tDamage index: " << DI << endln;
  }
  s << "\tFailed: " << (failed ? "yes" : "no") << endln;
  theSection->Print(s, flag);
}
