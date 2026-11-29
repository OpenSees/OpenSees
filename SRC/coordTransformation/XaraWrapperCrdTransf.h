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

// Purpose: XaraWrapperCrdTransf is a 3d CrdTransf that wraps the geometric
// transformations of xara (https://xara.so), so they can be used by any
// existing OpenSees 3d frame element (elasticBeamColumn, dispBeamColumn,
// forceBeamColumn, ...). The xara sources are in ./Frame (the same files as
// xara SRC/coordTransformation/Frame, BSD 2-Clause, see Frame/LICENSE.txt)
// and ../matrix (Rotations.h, MatrixND, ...); this class is an
// adaptation of xara's BasicFrameTransf3d to the OpenSees CrdTransf interface.
//
// The formulation used is selected with -method:
//
//   Linear           LinearFrameTransf          (xara Linear)
//   LinearIsometric  Euclid + LinearIsometry    (xara LinearIsometric)
//   PDelta           PDeltaFrameTransf, consistent tangent (xara PDelta02)
//   Souza            SouzaFrameTransf           (xara Corotational01)
//   Rankin           Euclid + RankinIsometry    (xara Corotational02) [default]
//   Battini          Euclid + BattiniIsometry   (xara Corotational03)
//   Crisfield        Euclid + CrisfieldIsometry<orthogonal=true>  (xara Corotational04)
//   CrisfieldNonOrth Euclid + CrisfieldIsometry<orthogonal=false> (xara Corotational05)
//   Spherical        Euclid + SphericalIsometry (xara Spherical)
//   Identity         Euclid + IdentityIsometry  (xara Identity)
//
// The xara names Corotational01 ... Corotational05 are also accepted.
//
// Command:
//   geomTransf Xara tag vecxzX vecxzY vecxzZ <-method name>
//              <-jntOffset dXi dYi dZi dXj dYj dZj>
//
// Notes:
//   - 3d, ndf = 6 only (2 node elements).
//   - Joint offsets are in global coordinates, as for the other OpenSees
//     3d transformations.
//   - Initial stiffness, mass rotation (getGlobalMatrixFromLocal), basic
//     velocity and acceleration and the post-processing point methods are
//     computed with an internal LinearCrdTransf3d (as xara does for the
//     initial stiffness and mass).
//   - send/recv transmit the definition only (method, vecxz, offsets), not
//     the committed nodal rotations.
//
// References:
//   Perez, C.M. and Filippou, F.C. (2024) "On nonlinear geometric
//   transformations of finite elements", IJNME 125(17).
//   https://doi.org/10.1002/nme.7506


// Written: Claude (opus 5.5) & fmk
// Adapted from xara's BasicFrameTransf3d (C.M. Perez).

#ifndef XaraWrapperCrdTransf_h
#define XaraWrapperCrdTransf_h

#include <CrdTransf.h>
#include <Vector.h>
#include <Matrix.h>

class LinearCrdTransf3d;

namespace OpenSees {
  template <int nn, int ndf> class FrameTransform;
}

class XaraWrapperCrdTransf : public CrdTransf
{
public:
  enum Method {
    Linear = 0,
    LinearIsometric,
    PDelta,
    Souza,
    Rankin,
    Battini,
    Crisfield,
    CrisfieldNonOrth,
    Spherical,
    Identity,
    NumMethods
  };

  // returns 0 and sets method if name is known, -1 otherwise
  static int getMethod(const char *name, int &method);
  static const char *getMethodName(int method);

  XaraWrapperCrdTransf(int tag, const Vector &vecInLocXZPlane,
                       const Vector &rigJntOffsetI, const Vector &rigJntOffsetJ,
                       int method = Rankin);
  XaraWrapperCrdTransf();
  ~XaraWrapperCrdTransf();

  const char *getClassType() const {return "XaraWrapperCrdTransf";}

  int initialize(Node *nodeIPointer, Node *nodeJPointer);
  int update(void);
  double getInitialLength(void);
  double getDeformedLength(void);

  int commitState(void);
  int revertToLastCommit(void);
  int revertToStart(void);

  const Vector &getBasicTrialDisp(void);
  const Vector &getBasicIncrDisp(void);
  const Vector &getBasicIncrDeltaDisp(void);
  const Vector &getBasicTrialVel(void);
  const Vector &getBasicTrialAccel(void);

  const Vector &getGlobalResistingForce(const Vector &basicForce, const Vector &p0);
  const Matrix &getGlobalStiffMatrix(const Matrix &basicStiff, const Vector &basicForce);
  const Matrix &getInitialGlobalStiffMatrix(const Matrix &basicStiff);

  CrdTransf *getCopy3d(void);

  int getLocalAxes(Vector &xAxis, Vector &yAxis, Vector &zAxis);
  int getRigidOffsets(Vector &offsets);

  // rotate consistent mass matrix
  const Matrix &getGlobalMatrixFromLocal(const Matrix &local);

  // methods used in post-processing only
  const Vector &getPointGlobalCoordFromLocal(const Vector &localCoords);
  const Vector &getPointGlobalDisplFromBasic(double xi, const Vector &basicDisps);
  const Vector &getPointLocalDisplFromBasic(double xi, const Vector &basicDisps);

  // sensitivity (passed through to the xara transformation)
  const Vector &getBasicDisplSensitivity(int gradNumber);
  const Vector &getGlobalResistingForceShapeSensitivity(const Vector &pb, const Vector &p0, int gradNumber);
  const Vector &getBasicTrialDispShapeSensitivity(void);
  bool isShapeSensitivity(void);
  double getdLdh(void);
  double getd1overLdh(void);

  int sendSelf(int cTag, Channel &theChannel);
  int recvSelf(int cTag, Channel &theChannel, FEM_ObjectBroker &theBroker);

  void Print(OPS_Stream &s, int flag = 0);

private:
  int createTransforms(void);
  void destroyTransforms(void);

  int method;
  Vector vecxz;                  // vector in local x-z plane
  Vector offsetI, offsetJ;       // rigid joint offsets (global)
  bool hasOffsets;

  OpenSees::FrameTransform<2,6> *theTransf; // the xara transformation
  LinearCrdTransf3d *theLinear;  // initial stiffness, mass, vel/accel, post-processing

  Node *nodeIPtr, *nodeJPtr;
  Vector ubCommit;               // committed basic displacements
};

#endif
