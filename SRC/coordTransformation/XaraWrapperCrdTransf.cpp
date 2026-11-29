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

// Purpose: implementation of XaraWrapperCrdTransf, a CrdTransf that wraps
// the xara FrameTransform<2,6> geometric transformations (see header).

// Written: Claude (opus 5.5) & fmk
// Adapted from xara's BasicFrameTransf3d (C.M. Perez).

#include <XaraWrapperCrdTransf.h>
#include <LinearCrdTransf3d.h>
#include <Node.h>
#include <Channel.h>
#include <elementAPI.h>
#include <classTags.h>
#include <string.h>
#include <string>
#include <array>

//
// xara sources (./Frame, ../matrix/Rotations.h)
//

#include <Rotations.h>
#ifndef OPS_PRINT_JSON_MATE_INDENT
#define OPS_PRINT_JSON_MATE_INDENT "       "
#endif
#include <FrameTransform.h>
#include <LinearFrameTransf.h>
#include <PDeltaFrameTransf3d.h>
#include <SouzaFrameTransf.h>
#include <EuclidFrameTransf.h>
#include "Isometry/LinearIsometry.h"
#include "Isometry/RankinIsometry.h"
#include "Isometry/BattiniIsometry.h"
#include "Isometry/CrisfieldIsometry.h"
#include "Isometry/SphericalIsometry.h"
#include "Isometry/IdentityIsometry.h"

using OpenSees::VectorND;
using OpenSees::MatrixND;

namespace {

  typedef OpenSees::FrameTransform<2,6> XaraTransf;

  struct MethodName {const char *name; int method;};

  // primary names first (used by getMethodName), then aliases
  const MethodName methodNames[] = {
    {"Linear",           XaraWrapperCrdTransf::Linear},
    {"LinearIsometric",  XaraWrapperCrdTransf::LinearIsometric},
    {"PDelta",           XaraWrapperCrdTransf::PDelta},
    {"Souza",            XaraWrapperCrdTransf::Souza},
    {"Rankin",           XaraWrapperCrdTransf::Rankin},
    {"Battini",          XaraWrapperCrdTransf::Battini},
    {"Crisfield",        XaraWrapperCrdTransf::Crisfield},
    {"CrisfieldNonOrth", XaraWrapperCrdTransf::CrisfieldNonOrth},
    {"Spherical",        XaraWrapperCrdTransf::Spherical},
    {"Identity",         XaraWrapperCrdTransf::Identity},
    // xara command names
    {"PDelta02",         XaraWrapperCrdTransf::PDelta},
    {"Corotational",     XaraWrapperCrdTransf::Rankin},
    {"Corotational01",   XaraWrapperCrdTransf::Souza},
    {"Corotational02",   XaraWrapperCrdTransf::Rankin},
    {"Corotational03",   XaraWrapperCrdTransf::Battini},
    {"Corotational04",   XaraWrapperCrdTransf::Crisfield},
    {"Corotational05",   XaraWrapperCrdTransf::CrisfieldNonOrth},
  };
  const int numMethodNames = sizeof(methodNames)/sizeof(MethodName);

  XaraTransf *
  newXaraTransf(int method, int tag, const Vector3D &vz,
                const std::array<Vector3D,2> *offsets)
  {
    using namespace OpenSees;
    const int flags = 0;   // offsets in global coordinates
    switch (method) {
    case XaraWrapperCrdTransf::Linear:
      return new LinearFrameTransf<2,6>(tag, vz, offsets, flags);
    case XaraWrapperCrdTransf::LinearIsometric:
      return new EuclidFrameTransf<2,6,LinearIsometry<2>>(tag, vz, offsets, flags);
    case XaraWrapperCrdTransf::PDelta:
      return new PDeltaFrameTransf<2,6>(tag, vz, offsets, flags, true);
    case XaraWrapperCrdTransf::Souza:
      return new SouzaFrameTransf<2,6>(tag, vz, offsets, flags);
    case XaraWrapperCrdTransf::Rankin:
      return new EuclidFrameTransf<2,6,RankinIsometry<2>>(tag, vz, offsets, flags);
    case XaraWrapperCrdTransf::Battini:
      return new EuclidFrameTransf<2,6,BattiniIsometry<2>>(tag, vz, offsets, flags);
    case XaraWrapperCrdTransf::Crisfield:
      return new EuclidFrameTransf<2,6,CrisfieldIsometry<2,true>>(tag, vz, offsets, flags);
    case XaraWrapperCrdTransf::CrisfieldNonOrth:
      return new EuclidFrameTransf<2,6,CrisfieldIsometry<2,false>>(tag, vz, offsets, flags);
    case XaraWrapperCrdTransf::Spherical:
      return new EuclidFrameTransf<2,6,SphericalIsometry<2>>(tag, vz, offsets, flags);
    case XaraWrapperCrdTransf::Identity:
      return new EuclidFrameTransf<2,6,IdentityIsometry<2>>(tag, vz, offsets, flags);
    default:
      return 0;
    }
  }

  //
  // Basic system (all OpenSees 3d frame transformations):
  //   q = [N, MzI, MzJ, MyI, MyJ, T]
  //   ub = [uxJ-uxI, rzI, rzJ, ryI, ryJ, rxJ-rxI]   (local dofs, 6 per node)
  //
  // ul (12) -> ub (6)
  inline void basicFromLocal(const VectorND<12> &ul, Vector &ub)
  {
    ub(0) = ul[6]  - ul[0];
    ub(1) = ul[5];
    ub(2) = ul[11];
    ub(3) = ul[4];
    ub(4) = ul[10];
    ub(5) = ul[9]  - ul[3];
  }

  // pl = Tbl^T q
  inline void localFromBasic(const Vector &q, VectorND<12> &pl)
  {
    pl.zero();
    pl[0]  = -q(0);
    pl[3]  = -q(5);
    pl[4]  =  q(3);
    pl[5]  =  q(1);
    pl[6]  =  q(0);
    pl[9]  =  q(5);
    pl[10] =  q(4);
    pl[11] =  q(2);
  }

  // kl = Tbl^T kb Tbl
  inline void localFromBasic(const Matrix &kb, MatrixND<12,12> &kl)
  {
    // nonzeros of Tbl: (basic row, local col, value)
    static const int    tr[8] = {0, 0, 1, 2, 3, 4, 5, 5};
    static const int    tc[8] = {0, 6, 5, 11, 4, 10, 3, 9};
    static const double tv[8] = {-1.0, 1.0, 1.0, 1.0, 1.0, 1.0, -1.0, 1.0};

    kl.zero();
    for (int a = 0; a < 8; a++)
      for (int b = 0; b < 8; b++)
        kl(tc[a], tc[b]) += tv[a] * kb(tr[a], tr[b]) * tv[b];
  }

} // namespace


void *
OPS_XaraWrapperCrdTransf()
{
  if (OPS_GetNumRemainingInputArgs() < 4) {
    opserr << "WARNING insufficient arguments - want: geomTransf Xara tag vecxzX vecxzY vecxzZ <-method name> <-jntOffset dXi dYi dZi dXj dYj dZj>\n";
    return 0;
  }

  int tag;
  int numData = 1;
  if (OPS_GetIntInput(&numData, &tag) < 0) {
    opserr << "WARNING geomTransf Xara - invalid tag\n";
    return 0;
  }

  Vector vec(3);
  numData = 3;
  if (OPS_GetDoubleInput(&numData, &vec(0)) < 0) {
    opserr << "WARNING geomTransf Xara " << tag << " - invalid vecxz\n";
    return 0;
  }

  Vector jntOffsetI(3), jntOffsetJ(3);
  int method = XaraWrapperCrdTransf::Rankin;

  while (OPS_GetNumRemainingInputArgs() > 0) {
    std::string type = OPS_GetString();
    if (type == "-jntOffset") {
      if (OPS_GetNumRemainingInputArgs() < 6) {
        opserr << "WARNING geomTransf Xara " << tag << " - -jntOffset needs 6 values\n";
        return 0;
      }
      if (OPS_GetDoubleInput(&numData, &jntOffsetI(0)) < 0) return 0;
      if (OPS_GetDoubleInput(&numData, &jntOffsetJ(0)) < 0) return 0;
    }
    else if (type == "-method") {
      if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING geomTransf Xara " << tag << " - -method needs a name\n";
        return 0;
      }
      const char *name = OPS_GetString();
      if (XaraWrapperCrdTransf::getMethod(name, method) != 0) {
        opserr << "WARNING geomTransf Xara " << tag << " - unknown method " << name << "\n";
        return 0;
      }
    }
    else {
      opserr << "WARNING geomTransf Xara " << tag << " - unknown option " << type.c_str() << "\n";
      return 0;
    }
  }

  return new XaraWrapperCrdTransf(tag, vec, jntOffsetI, jntOffsetJ, method);
}


int
XaraWrapperCrdTransf::getMethod(const char *name, int &theMethod)
{
  for (int i = 0; i < numMethodNames; i++)
    if (strcmp(name, methodNames[i].name) == 0) {
      theMethod = methodNames[i].method;
      return 0;
    }
  return -1;
}


const char *
XaraWrapperCrdTransf::getMethodName(int theMethod)
{
  for (int i = 0; i < numMethodNames; i++)
    if (methodNames[i].method == theMethod)
      return methodNames[i].name;
  return "Unknown";
}


XaraWrapperCrdTransf::XaraWrapperCrdTransf(int tag, const Vector &vecInLocXZPlane,
                                           const Vector &rigJntOffsetI,
                                           const Vector &rigJntOffsetJ,
                                           int theMethod)
  : CrdTransf(tag, CRDTR_TAG_XaraWrapperCrdTransf),
    method(theMethod), vecxz(3), offsetI(3), offsetJ(3), hasOffsets(false),
    theTransf(0), theLinear(0), nodeIPtr(0), nodeJPtr(0), ubCommit(6)
{
  for (int i = 0; i < 3; i++)
    vecxz(i) = vecInLocXZPlane(i);

  if (rigJntOffsetI.Size() == 3 && rigJntOffsetJ.Size() == 3) {
    offsetI = rigJntOffsetI;
    offsetJ = rigJntOffsetJ;
  }
  else if (rigJntOffsetI.Size() != 0 || rigJntOffsetJ.Size() != 0) {
    opserr << "XaraWrapperCrdTransf::XaraWrapperCrdTransf: Invalid joint offset vector size; offsets ignored\n";
  }
  hasOffsets = (offsetI.Norm() > 0.0 || offsetJ.Norm() > 0.0);

  if (method < 0 || method >= NumMethods) {
    opserr << "XaraWrapperCrdTransf::XaraWrapperCrdTransf: unknown method " << method
           << "; using Rankin\n";
    method = Rankin;
  }

  this->createTransforms();
}


XaraWrapperCrdTransf::XaraWrapperCrdTransf()
  : CrdTransf(0, CRDTR_TAG_XaraWrapperCrdTransf),
    method(Rankin), vecxz(3), offsetI(3), offsetJ(3), hasOffsets(false),
    theTransf(0), theLinear(0), nodeIPtr(0), nodeJPtr(0), ubCommit(6)
{

}


XaraWrapperCrdTransf::~XaraWrapperCrdTransf()
{
  this->destroyTransforms();
}


int
XaraWrapperCrdTransf::createTransforms(void)
{
  this->destroyTransforms();

  Vector3D vz {{vecxz(0), vecxz(1), vecxz(2)}};

  std::array<Vector3D,2> offsets{};
  if (hasOffsets)
    for (int i = 0; i < 3; i++) {
      offsets[0][i] = offsetI(i);
      offsets[1][i] = offsetJ(i);
    }

  theTransf = newXaraTransf(method, this->getTag(), vz, hasOffsets ? &offsets : 0);
  theLinear = new LinearCrdTransf3d(this->getTag(), vecxz, offsetI, offsetJ);

  if (theTransf == 0 || theLinear == 0) {
    opserr << "XaraWrapperCrdTransf::createTransforms - failed to create transformation "
           << this->getTag() << "\n";
    return -1;
  }
  return 0;
}


void
XaraWrapperCrdTransf::destroyTransforms(void)
{
  if (theTransf != 0)
    delete theTransf;
  if (theLinear != 0)
    delete theLinear;
  theTransf = 0;
  theLinear = 0;
}


int
XaraWrapperCrdTransf::initialize(Node *nodeIPointer, Node *nodeJPointer)
{
  if (nodeIPointer == 0 || nodeJPointer == 0) {
    opserr << "\nXaraWrapperCrdTransf::initialize";
    opserr << "\ninvalid pointers to the element nodes\n";
    return -1;
  }

  if (nodeIPointer->getNumberDOF() != 6 || nodeJPointer->getNumberDOF() != 6) {
    opserr << "XaraWrapperCrdTransf::initialize - transformation " << this->getTag()
           << " requires nodes with 6 dof\n";
    return -1;
  }

  if (theTransf == 0 && this->createTransforms() != 0)
    return -1;

  nodeIPtr = nodeIPointer;
  nodeJPtr = nodeJPointer;

  if (theLinear->initialize(nodeIPtr, nodeJPtr) != 0)
    return -1;

  std::array<Node*,2> nodes = {nodeIPtr, nodeJPtr};
  if (theTransf->initialize(nodes) != 0) {
    opserr << "XaraWrapperCrdTransf::initialize - xara transformation " << this->getTag()
           << " failed to initialize (check vecxz is not parallel to the element axis)\n";
    return -1;
  }

  ubCommit.Zero();
  return 0;
}


int
XaraWrapperCrdTransf::update(void)
{
  return theTransf->update();
}


double
XaraWrapperCrdTransf::getInitialLength(void)
{
  return theTransf->getInitialLength();
}


double
XaraWrapperCrdTransf::getDeformedLength(void)
{
  return theTransf->getDeformedLength();
}


int
XaraWrapperCrdTransf::commitState(void)
{
  ubCommit = this->getBasicTrialDisp();
  theLinear->commitState();
  return theTransf->commit();
}


int
XaraWrapperCrdTransf::revertToLastCommit(void)
{
  theLinear->revertToLastCommit();
  return theTransf->revertToLastCommit();
}


int
XaraWrapperCrdTransf::revertToStart(void)
{
  ubCommit.Zero();
  theLinear->revertToStart();
  return theTransf->revertToStart();
}


const Vector &
XaraWrapperCrdTransf::getBasicTrialDisp(void)
{
  static Vector ub(6);

  Vector3D wi = theTransf->getNodeRotationLogarithm(0);
  Vector3D wj = theTransf->getNodeRotationLogarithm(1);

  ub(0) = theTransf->getDeformedLength() - theTransf->getInitialLength();
  ub(1) = wi[2];
  ub(2) = wj[2];
  ub(3) = wi[1];
  ub(4) = wj[1];
  ub(5) = wj[0] - wi[0];

  return ub;
}


const Vector &
XaraWrapperCrdTransf::getBasicIncrDisp(void)
{
  static Vector dub(6);
  dub = this->getBasicTrialDisp();
  dub -= ubCommit;
  return dub;
}


const Vector &
XaraWrapperCrdTransf::getBasicIncrDeltaDisp(void)
{
  static Vector ddub(6);
  basicFromLocal(theTransf->getStateVariation(), ddub);
  return ddub;
}


const Vector &
XaraWrapperCrdTransf::getBasicTrialVel(void)
{
  // linear (small displacement) approximation
  return theLinear->getBasicTrialVel();
}


const Vector &
XaraWrapperCrdTransf::getBasicTrialAccel(void)
{
  // linear (small displacement) approximation
  return theLinear->getBasicTrialAccel();
}


const Vector &
XaraWrapperCrdTransf::getGlobalResistingForce(const Vector &q, const Vector &p0)
{
  static VectorND<12> pl;
  static Vector pg(&pl[0], 12);

  // basic -> local, then local -> global with the xara transformation
  localFromBasic(q, pl);
  theTransf->push(pl, OpenSees::Transform::Total);

  // element loads (p0 = [N, VyI, VyJ, VzI, VzJ]), in the element frame
  if (p0.Norm() > 0.0) {
    VectorND<12> pf{};
    pf[0] = p0(0);
    pf[1] = p0(1);
    pf[2] = p0(3);
    pf[7] = p0(2);
    pf[8] = p0(4);
    theTransf->push(pf, OpenSees::Transform::Total & ~(OpenSees::Transform::Adjoint | OpenSees::Transform::Logarithm));
    pl += pf;
  }

  return pg;
}


const Matrix &
XaraWrapperCrdTransf::getGlobalStiffMatrix(const Matrix &kb, const Vector &q)
{
  static MatrixND<12,12> kl;
  static Matrix kg(&kl(0,0), 12, 12);

  VectorND<12> pl;
  localFromBasic(q, pl);
  localFromBasic(kb, kl);

  // material + geometric stiffness in global coordinates
  theTransf->push(kl, pl, OpenSees::Transform::Total);

  return kg;
}


const Matrix &
XaraWrapperCrdTransf::getInitialGlobalStiffMatrix(const Matrix &kb)
{
  return theLinear->getInitialGlobalStiffMatrix(kb);
}


CrdTransf *
XaraWrapperCrdTransf::getCopy3d(void)
{
  return new XaraWrapperCrdTransf(this->getTag(), vecxz, offsetI, offsetJ, method);
}


int
XaraWrapperCrdTransf::getLocalAxes(Vector &xAxis, Vector &yAxis, Vector &zAxis)
{
  Vector3D x, y, z;
  int res = theTransf->getLocalAxes(x, y, z);
  for (int i = 0; i < 3; i++) {
    xAxis(i) = x[i];
    yAxis(i) = y[i];
    zAxis(i) = z[i];
  }
  return res;
}


int
XaraWrapperCrdTransf::getRigidOffsets(Vector &offsets)
{
  if (hasOffsets)
    for (int i = 0; i < 3; i++) {
      offsets(i)   = offsetI(i);
      offsets(i+3) = offsetJ(i);
    }
  return 0;
}


const Matrix &
XaraWrapperCrdTransf::getGlobalMatrixFromLocal(const Matrix &local)
{
  return theLinear->getGlobalMatrixFromLocal(local);
}


const Vector &
XaraWrapperCrdTransf::getPointGlobalCoordFromLocal(const Vector &localCoords)
{
  return theLinear->getPointGlobalCoordFromLocal(localCoords);
}


const Vector &
XaraWrapperCrdTransf::getPointGlobalDisplFromBasic(double xi, const Vector &basicDisps)
{
  return theLinear->getPointGlobalDisplFromBasic(xi, basicDisps);
}


const Vector &
XaraWrapperCrdTransf::getPointLocalDisplFromBasic(double xi, const Vector &basicDisps)
{
  return theLinear->getPointLocalDisplFromBasic(xi, basicDisps);
}


//
// Sensitivity: passed through to the xara transformation (as in xara's
// BasicFrameTransf3d). Not verified in OpenSees.
//
const Vector &
XaraWrapperCrdTransf::getBasicDisplSensitivity(int gradNumber)
{
  static VectorND<12> du;
  static Vector dub(6);
  du.zero();
  theTransf->pullTotalGrad(du, gradNumber);
  basicFromLocal(du, dub);
  return dub;
}


const Vector &
XaraWrapperCrdTransf::getBasicTrialDispShapeSensitivity(void)
{
  static VectorND<12> du;
  static Vector dub(6);
  du.zero();
  theTransf->pullFixedGrad(du);
  basicFromLocal(du, dub);
  return dub;
}


const Vector &
XaraWrapperCrdTransf::getGlobalResistingForceShapeSensitivity(const Vector &q,
                                                              const Vector &p0,
                                                              int gradNumber)
{
  static VectorND<12> dp;
  static Vector dpg(&dp[0], 12);

  VectorND<12> pl;
  localFromBasic(q, pl);
  if (p0.Norm() > 0.0) {
    pl[0] += p0(0);
    pl[1] += p0(1);
    pl[2] += p0(3);
    pl[7] += p0(2);
    pl[8] += p0(4);
  }

  dp.zero();
  theTransf->pushGrad(dp, pl);
  return dpg;
}


bool
XaraWrapperCrdTransf::isShapeSensitivity(void)
{
  return theTransf->isShapeSensitivity();
}


double
XaraWrapperCrdTransf::getdLdh(void)
{
  return theTransf->getLengthGrad();
}


double
XaraWrapperCrdTransf::getd1overLdh(void)
{
  double L = theTransf->getInitialLength();
  return -this->getdLdh()/(L*L);
}


int
XaraWrapperCrdTransf::sendSelf(int cTag, Channel &theChannel)
{
  // definition only: method, vecxz, offsets
  static Vector data(10);
  data(0) = method;
  for (int i = 0; i < 3; i++) {
    data(1+i) = vecxz(i);
    data(4+i) = offsetI(i);
    data(7+i) = offsetJ(i);
  }

  if (theChannel.sendVector(this->getDbTag(), cTag, data) < 0) {
    opserr << "XaraWrapperCrdTransf::sendSelf - failed to send data\n";
    return -1;
  }
  return 0;
}


int
XaraWrapperCrdTransf::recvSelf(int cTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
  static Vector data(10);
  if (theChannel.recvVector(this->getDbTag(), cTag, data) < 0) {
    opserr << "XaraWrapperCrdTransf::recvSelf - failed to receive data\n";
    return -1;
  }

  method = (int)data(0);
  for (int i = 0; i < 3; i++) {
    vecxz(i)   = data(1+i);
    offsetI(i) = data(4+i);
    offsetJ(i) = data(7+i);
  }
  hasOffsets = (offsetI.Norm() > 0.0 || offsetJ.Norm() > 0.0);

  return this->createTransforms();
}


void
XaraWrapperCrdTransf::Print(OPS_Stream &s, int flag)
{
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << "\t\t\t{\"name\": \"" << this->getTag() << "\", \"type\": \"XaraWrapperCrdTransf\"";
    s << ", \"method\": \"" << getMethodName(method) << "\"";
    s << ", \"vecInLocXZPlane\": [" << vecxz(0) << ", " << vecxz(1) << ", " << vecxz(2) << "]";
    if (hasOffsets) {
      s << ", \"iOffset\": [" << offsetI(0) << ", " << offsetI(1) << ", " << offsetI(2) << "]";
      s << ", \"jOffset\": [" << offsetJ(0) << ", " << offsetJ(1) << ", " << offsetJ(2) << "]";
    }
    s << "}";
    return;
  }

  s << "\nCrdTransf: " << this->getTag() << " Type: XaraWrapperCrdTransf";
  s << "\tmethod: " << getMethodName(method) << "\n";
  s << "\tvecxz: " << vecxz(0) << " " << vecxz(1) << " " << vecxz(2) << "\n";
  if (hasOffsets) {
    s << "\tnodeI Offset: " << offsetI(0) << " " << offsetI(1) << " " << offsetI(2) << "\n";
    s << "\tnodeJ Offset: " << offsetJ(0) << " " << offsetJ(1) << " " << offsetJ(2) << "\n";
  }
}
