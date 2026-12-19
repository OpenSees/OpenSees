/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the  **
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

// system AMG: Krylov method preconditioned by smoothed aggregation AMG (AMGCL)

#include <AMGSolver.h>

#ifndef _AMGCL_SOLVER

// built without AMGCL (-DAMGCL_DIR)
#include <OPS_Globals.h>

void *
OPS_AMGSolver(void)
{
  opserr << "WARNING system AMG - not in this build (it needs AMGCL: cmake -DAMGCL_DIR=,"
	 << " which makeMacDEPS.sh, makeUbuntuDEPS.sh and makeWINDEPS.bat download)\n";
  return 0;
}

#else

#include <SparseGenColLinSOE.h>
#include <AnalysisModel.h>
#include <DOF_Group.h>
#include <DOF_GrpIter.h>
#include <Domain.h>
#include <Node.h>
#include <ID.h>
#include <Vector.h>
#include <Channel.h>
#include <classTags.h>
#include <elementAPI.h>

#include <algorithm>
#include <chrono>
#include <string>
#include <tuple>
#include <utility>

#include <amgcl/backend/builtin.hpp>
#include <amgcl/adapter/crs_tuple.hpp>
#include <amgcl/make_solver.hpp>
#include <amgcl/amg.hpp>
#include <amgcl/coarsening/smoothed_aggregation.hpp>
#include <amgcl/relaxation/chebyshev.hpp>
#include <amgcl/relaxation/ilu0.hpp>
#include <amgcl/preconditioner/schur_pressure_correction.hpp>
#include <amgcl/solver/preonly.hpp>
#include <amgcl/relaxation/spai0.hpp>
#include <amgcl/solver/cg.hpp>
#include <amgcl/solver/bicgstab.hpp>
#include <amgcl/solver/gmres.hpp>

typedef amgcl::backend::builtin<double> AMGBackend;

typedef std::tuple<std::ptrdiff_t,
		   const std::vector<std::ptrdiff_t> &,
		   const std::vector<std::ptrdiff_t> &,
		   const std::vector<double> &> AMGMatrix;

// the AMGCL solver for one smoother and Krylov method, behind a common interface
class AMGSolverImpl
{
  public:
    virtual ~AMGSolverImpl() {}
    // solve with the matrix the hierarchy was built for, or with a new one
    virtual std::tuple<size_t, double> solve(const std::vector<double> &b,
					     std::vector<double> &x) = 0;
    virtual std::tuple<size_t, double> solve(const AMGMatrix &A, const std::vector<double> &b,
					     std::vector<double> &x) = 0;
};

template <template <class> class Relax, class Krylov>
class AMGSolverImplT : public AMGSolverImpl
{
  public:
    typedef amgcl::amg<AMGBackend, amgcl::coarsening::smoothed_aggregation, Relax> Precond;
    typedef amgcl::make_solver<Precond, Krylov> Solver;

    AMGSolverImplT(const AMGMatrix &A, const typename Solver::params &prm)
      : theSolver(A, prm) {}

    std::tuple<size_t, double> solve(const std::vector<double> &b, std::vector<double> &x) {
      return theSolver(b, x);
    }
    std::tuple<size_t, double> solve(const AMGMatrix &A, const std::vector<double> &b,
				     std::vector<double> &x) {
      return theSolver(A, b, x);
    }

  private:
    Solver theSolver;
};

template <template <class> class Relax, class Krylov>
static AMGSolverImpl *
makeImpl(const AMGMatrix &A, double tol, int maxIter, int nullCols,
	 const std::vector<double> &nullspace)
{
  typename AMGSolverImplT<Relax, Krylov>::Solver::params prm;
  prm.solver.tol = tol;
  prm.solver.maxiter = maxIter;
  if (nullCols > 0) {
    // the rigid body modes, with all connections taken as strong: as the
    // AMGCL elasticity tutorial (docs/tutorial/Nullspace.rst); 3D bricks:
    // 15-20 iterations, independent of the mesh size
    prm.precond.coarsening.nullspace.cols = nullCols;
    prm.precond.coarsening.nullspace.B = nullspace;
    prm.precond.coarsening.aggr.eps_strong = 0.0;
  }
  return new AMGSolverImplT<Relax, Krylov>(A, prm);
}

template <template <class> class Relax>
static AMGSolverImpl *
makeImpl(int krylov, const AMGMatrix &A, double tol, int maxIter, int nullCols,
	 const std::vector<double> &nullspace)
{
  if (krylov == AMGSolver::BiCGStab)
    return makeImpl<Relax, amgcl::solver::bicgstab<AMGBackend> >(A, tol, maxIter, nullCols, nullspace);
  else if (krylov == AMGSolver::GMRES)
    return makeImpl<Relax, amgcl::solver::gmres<AMGBackend> >(A, tol, maxIter, nullCols, nullspace);
  return makeImpl<Relax, amgcl::solver::cg<AMGBackend> >(A, tol, maxIter, nullCols, nullspace);
}

// saddle point systems (pressures, Lagrange multipliers): Schur complement
// pressure correction, a multigrid (preonly: one V-cycle) for each block
// The settings, from u-p brick blocks (35k to 520k equations: 53-66 GMRES
// iterations, independent of the size): block triangular (type 2), the
// pressure block Kpp unchanged (adjust_p 0), and for the pressures a multigrid
// with SPAI0 smoothing (Chebyshev fails on the negative definite Kpp). Not CG:
// the preconditioner is not symmetric
template <template <class> class Relax, class Krylov>
class AMGBlockImplT : public AMGSolverImpl
{
  public:
    typedef amgcl::make_solver<
      amgcl::amg<AMGBackend, amgcl::coarsening::smoothed_aggregation, Relax>,
      amgcl::solver::preonly<AMGBackend> > USolver;
    typedef amgcl::make_solver<
      amgcl::amg<AMGBackend, amgcl::coarsening::smoothed_aggregation, amgcl::relaxation::spai0>,
      amgcl::solver::preonly<AMGBackend> > PSolver;
    typedef amgcl::make_solver<
      amgcl::preconditioner::schur_pressure_correction<USolver, PSolver>, Krylov> Solver;

    AMGBlockImplT(const AMGMatrix &A, const typename Solver::params &prm)
      : theSolver(A, prm) {}

    std::tuple<size_t, double> solve(const std::vector<double> &b, std::vector<double> &x) {
      return theSolver(b, x);
    }
    std::tuple<size_t, double> solve(const AMGMatrix &A, const std::vector<double> &b,
				     std::vector<double> &x) {
      return theSolver(A, b, x);
    }

  private:
    Solver theSolver;
};

template <template <class> class Relax, class Krylov>
static AMGSolverImpl *
makeBlockImpl(const AMGMatrix &A, double tol, int maxIter, const std::vector<char> &pmask,
	      int nullCols, const std::vector<double> &nullspace)
{
  typename AMGBlockImplT<Relax, Krylov>::Solver::params prm;
  prm.solver.tol = tol;
  prm.solver.maxiter = maxIter;
  prm.precond.pmask = pmask;
  prm.precond.type = 2;
  prm.precond.adjust_p = 0;
  if (nullCols > 0) {
    prm.precond.usolver.precond.coarsening.nullspace.cols = nullCols;
    prm.precond.usolver.precond.coarsening.nullspace.B = nullspace;
    prm.precond.usolver.precond.coarsening.aggr.eps_strong = 0.0;
  }
  return new AMGBlockImplT<Relax, Krylov>(A, prm);
}

template <template <class> class Relax>
static AMGSolverImpl *
makeBlockImpl(int krylov, const AMGMatrix &A, double tol, int maxIter,
	      const std::vector<char> &pmask, int nullCols, const std::vector<double> &nullspace)
{
  if (krylov == AMGSolver::BiCGStab)
    return makeBlockImpl<Relax, amgcl::solver::bicgstab<AMGBackend> >(A, tol, maxIter, pmask, nullCols, nullspace);
  return makeBlockImpl<Relax, amgcl::solver::gmres<AMGBackend> >(A, tol, maxIter, pmask, nullCols, nullspace);
}


AMGSolver::AMGSolver(int k, int s, double t, int m, bool rig, bool reu, bool prt, int p)
  :SparseGenColLinSolver(SOLVER_TAGS_AMGSolver),
   krylov(k), smoother(s), precond(p), tol(t), maxIter(m), rigid(rig), reuse(reu), print(prt),
   numP(0), multipliers(false), nullCols(0), impl(0)
{

}

AMGSolver::~AMGSolver()
{
  if (impl != 0)
    delete impl;
}


int
AMGSolver::setSize(void)
{
  if (impl != 0)
    delete impl;
  impl = 0;

  int n = theSOE->size;
  int nnz = theSOE->nnz;
  int *colStartA = theSOE->colStartA;
  int *rowA = theSOE->rowA;

  // compressed rows, columns sorted, from the SOE's compressed columns:
  // going through the columns in order leaves each row sorted
  ptr.assign(n + 1, 0);
  for (int k = 0; k < nnz; k++)
    ptr[rowA[k] + 1]++;
  for (int i = 0; i < n; i++)
    ptr[i + 1] += ptr[i];

  col.resize(nnz);
  val.resize(nnz);
  csrPos.resize(nnz);
  std::vector<std::ptrdiff_t> next(ptr.begin(), ptr.end() - 1);
  for (int j = 0; j < n; j++)
    for (int k = colStartA[j]; k < colStartA[j + 1]; k++) {
      std::ptrdiff_t p = next[rowA[k]]++;
      col[p] = j;
      csrPos[p] = k;
    }

  classifyEquations();
  return 0;
}


// each equation is a translation or rotation of a node, a pore pressure or a
// Lagrange multiplier (no node). With -preconditioner schur, given by the user
// (u-p elements), the last DOF of each node with ndm+1 DOFs is a pressure
// (2D: ux uy p, 3D: ux uy uz p); the solver does not look at the elements.
// pmask marks the pressures and multipliers: with pressures the system is a
// saddle point one, solved with the pressure correction preconditioner;
// Lagrange multipliers are not solved. With -rigid, the rigid body modes
// (translations and rotations about the centroid) of the other equations, the
// near null space of a solid or frame; not formed for nodes whose DOFs are not
// translations (+ rotations), e.g. 4 DOFs in 3D with -preconditioner amg
void
AMGSolver::classifyEquations(void)
{
  int n = theSOE->size;
  pmask.assign(n, 0);
  numP = 0;
  multipliers = false;
  nullCols = 0;
  nullspace.clear();

  AnalysisModel *theModel = theSOE->theModel;
  Domain *theDomain = (theModel != 0) ? theModel->getDomainPtr() : 0;
  if (theDomain == 0)
    return;

  int ndm = 0;
  bool modes = rigid;
  std::vector<int> eqNode(n, -1);     // node (index into crds) of each equation
  std::vector<int> eqDof(n, -1);      // and its DOF at the node
  std::vector<const Vector *> crds;

  DOF_GrpIter &theGroups = theModel->getDOFs();
  DOF_Group *grp;
  while ((grp = theGroups()) != 0) {
    const ID &id = grp->getID();
    int nodeTag = grp->getNodeTag();
    Node *theNode = (nodeTag >= 0) ? theDomain->getNode(nodeTag) : 0;
    if (theNode == 0) {
      for (int d = 0; d < id.Size(); d++)  // Lagrange multipliers
	if (id(d) >= 0 && id(d) < n) {
	  pmask[id(d)] = 1;
	  multipliers = true;
	}
      continue;
    }
    const Vector &x = theNode->getCrds();
    if (ndm == 0)
      ndm = x.Size();
    int ndf = id.Size();
    int pDof = (precond == Schur && ndf == x.Size() + 1) ? x.Size() : -1;
    int nRot = (x.Size() == 2) ? 1 : 3;
    if (x.Size() != ndm || (ndm != 2 && ndm != 3) ||
	(pDof < 0 && ndf != ndm && ndf != ndm + nRot))
      modes = false;
    int g = (int)crds.size();
    crds.push_back(&x);
    for (int d = 0; d < ndf; d++) {
      int eq = id(d);
      if (eq < 0 || eq >= n)
	continue;
      if (d == pDof)
	pmask[eq] = 1;
      else if (eqNode[eq] < 0) {
	eqNode[eq] = g;
	eqDof[eq] = d;
      }
    }
  }

  for (int eq = 0; eq < n; eq++)
    if (pmask[eq])
      numP++;
    else if (eqNode[eq] < 0)
      modes = false;                  // should not happen
  if (numP == n)
    modes = false;
  if (numP == n) {                    // no displacements: plain AMG
    pmask.assign(n, 0);
    numP = 0;
  }
  if (!modes || crds.empty())
    return;

  double c[3] = {0.0, 0.0, 0.0};
  for (size_t g = 0; g < crds.size(); g++)
    for (int a = 0; a < ndm; a++)
      c[a] += (*crds[g])(a);
  for (int a = 0; a < ndm; a++)
    c[a] /= crds.size();

  // modes: translations 0..ndm-1, then the rotations; a rotation DOF r of a
  // node is 1 in rotation mode r. Rows: the equations not in pmask, in order
  // (as AMGCL takes the displacement block from the matrix)
  nullCols = (ndm == 2) ? 3 : 6;
  nullspace.assign((size_t)(n - numP) * nullCols, 0.0);
  size_t row = 0;
  for (int eq = 0; eq < n; eq++) {
    if (pmask[eq])
      continue;
    const Vector &x = *crds[eqNode[eq]];
    double dx = x(0) - c[0];
    double dy = x(1) - c[1];
    double dz = (ndm == 3) ? x(2) - c[2] : 0.0;
    int d = eqDof[eq];
    double *B = &nullspace[row++ * nullCols];
    B[d] = 1.0;                       // translation d, or rotation d-ndm
    if (d < ndm) {
      if (ndm == 2) {
	B[2] = (d == 0) ? -dy : dx;     // rotation about z
      } else {
	// rotations about x, y, z: (0,-z,y), (z,0,-x), (-y,x,0)
	const double rx[3] = {0.0, -dz, dy};
	const double ry[3] = {dz, 0.0, -dx};
	const double rz[3] = {-dy, dx, 0.0};
	B[3] = rx[d]; B[4] = ry[d]; B[5] = rz[d];
      }
    }
  }
}


int
AMGSolver::solve(void)
{
  if (theSOE == 0) {
    opserr << "WARNING AMGSolver::solve - no LinearSOE object has been set\n";
    return -1;
  }

  int n = theSOE->size;
  if (n == 0)
    return 0;

  // tried: the pressure correction preconditioner does not converge with
  // the multipliers of constraints Lagrange (which also makes multipliers of
  // the fixities): their Schur complement is far from its diagonal estimate
  if (multipliers) {
    opserr << "WARNING system AMG - cannot solve the equations of constraints Lagrange"
	   << " (Lagrange multipliers): use constraints Transformation, or a direct solver"
	   << " (e.g. system SparseDirect -symm)\n";
    return -4;
  }

  double *A = theSOE->A;
  double *B = theSOE->B;
  double *X = theSOE->X;

  typedef std::chrono::steady_clock Clock;
  Clock::time_point t0 = Clock::now();
  bool setup = false;

  AMGMatrix theMatrix(n, ptr, col, val);
  if (theSOE->factored == false) {
    for (size_t k = 0; k < val.size(); k++)
      val[k] = A[csrPos[k]];

    // build the multigrid hierarchy, or (-reuse) keep it and solve with the
    // new matrix: the old hierarchy still preconditions it well
    if (impl == 0 || !reuse) {
      if (impl != 0)
	delete impl;
      impl = 0;
      setup = true;
      if (precond == Schur && numP == 0) {
	opserr << "WARNING system AMG -preconditioner schur - no pressure DOFs: no node"
	       << " has ndm+1 DOFs (u-p elements); use -preconditioner amg\n";
	return -4;
      }
      try {
	if (precond == Schur && smoother == ILU0)
	  impl = makeBlockImpl<amgcl::relaxation::ilu0>(krylov, theMatrix, tol, maxIter, pmask, nullCols, nullspace);
	else if (precond == Schur)
	  impl = makeBlockImpl<amgcl::relaxation::chebyshev>(krylov, theMatrix, tol, maxIter, pmask, nullCols, nullspace);
	else if (smoother == ILU0)
	  impl = makeImpl<amgcl::relaxation::ilu0>(krylov, theMatrix, tol, maxIter, nullCols, nullspace);
	else
	  impl = makeImpl<amgcl::relaxation::chebyshev>(krylov, theMatrix, tol, maxIter, nullCols, nullspace);
      } catch (std::exception &e) {
	opserr << "WARNING AMGSolver::solve - multigrid setup failed: " << e.what() << endln;
	return -2;
      }
    }
    theSOE->factored = true;
  }

  // AMGCL (without Boost) takes std::vector for b and x
  Clock::time_point t1 = Clock::now();
  std::vector<double> rhs(B, B + n), x(n, 0.0);
  size_t iters;
  double error;
  try {
    if (reuse)
      std::tie(iters, error) = impl->solve(theMatrix, rhs, x);
    else
      std::tie(iters, error) = impl->solve(rhs, x);
  } catch (std::exception &e) {
    opserr << "WARNING AMGSolver::solve - " << e.what() << endln;
    return -3;
  }
  for (int i = 0; i < n; i++)
    X[i] = x[i];

  if (print) {
    double ts = std::chrono::duration<double>(t1 - t0).count();
    double ti = std::chrono::duration<double>(Clock::now() - t1).count();
    opserr << "AMG: " << (int)iters << " iterations, relative residual " << error
	   << (nullCols > 0 ? ", rigid body modes" : "");
    if (precond == Schur)
      opserr << ", schur (" << numP << " pressure equations)";
    if (setup)
      opserr << ", setup " << ts << " s";
    opserr << ", solve " << ti << " s" << endln;
  }

  if (!(error <= tol)) {
    opserr << "WARNING AMGSolver::solve - not converged in " << (int)iters
	   << " iterations, relative residual " << error << " (tol " << tol << ")\n";
    return -3;
  }
  return 0;
}


int
AMGSolver::sendSelf(int commitTag, Channel &theChannel)
{
  Vector data(8);
  data(0) = krylov; data(1) = tol; data(2) = maxIter;
  data(3) = rigid; data(4) = reuse; data(5) = print; data(6) = smoother;
  data(7) = precond;
  return theChannel.sendVector(0, commitTag, data);
}

int
AMGSolver::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
  Vector data(8);
  int res = theChannel.recvVector(0, commitTag, data);
  krylov = (int)data(0); tol = data(1); maxIter = (int)data(2);
  rigid = data(3) != 0.0; reuse = data(4) != 0.0; print = data(5) != 0.0;
  smoother = (int)data(6);
  precond = (int)data(7);
  return res;
}


// the next argument as a string. OPS_GetString returns 0 past the end in
// the Tcl interpreter (and "Invalid String Input!" for a non-string in Python):
// never construct a std::string from 0
static std::string
nextString(void)
{
  if (OPS_GetNumRemainingInputArgs() < 1)
    return std::string();
  const char *s = OPS_GetString();
  return (s != 0) ? std::string(s) : std::string();
}

void *
OPS_AMGSolver(void)
{
  // the solver, preconditioner and smoother must be given (-1: not given)
  int krylov = -1;
  int smoother = -1;
  double tol = 1.0e-10;
  int maxIter = 1000;
  int precond = -1;
  bool rigid = true, reuse = false, print = false;
  int numData = 1;

  while (OPS_GetNumRemainingInputArgs() > 0) {
    std::string arg = nextString();
    if (arg == "-tol") {
      if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&numData, &tol) < 0
	  || !(tol > 0.0)) {
	opserr << "WARNING system AMG -tol needs a value > 0\n";
	return 0;
      }
    } else if (arg == "-maxIter") {
      if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetIntInput(&numData, &maxIter) < 0
	  || maxIter < 1) {
	opserr << "WARNING system AMG -maxIter needs a value > 0\n";
	return 0;
      }
    } else if (arg == "-solver") {
      if (OPS_GetNumRemainingInputArgs() < 1) {
	opserr << "WARNING system AMG -solver needs cg, bicgstab or gmres\n";
	return 0;
      }
      std::string s = nextString();
      if (s == "cg" || s == "CG")
	krylov = AMGSolver::CG;
      else if (s == "bicgstab" || s == "BiCGStab")
	krylov = AMGSolver::BiCGStab;
      else if (s == "gmres" || s == "GMRES")
	krylov = AMGSolver::GMRES;
      else {
	opserr << "WARNING system AMG - unknown -solver " << s.c_str()
	       << ", use cg, bicgstab or gmres\n";
	return 0;
      }
    } else if (arg == "-smoother") {
      if (OPS_GetNumRemainingInputArgs() < 1) {
	opserr << "WARNING system AMG -smoother needs chebyshev or ilu0\n";
	return 0;
      }
      std::string s = nextString();
      if (s == "chebyshev" || s == "Chebyshev")
	smoother = AMGSolver::Chebyshev;
      else if (s == "ilu0" || s == "ILU0")
	smoother = AMGSolver::ILU0;
      else {
	opserr << "WARNING system AMG - unknown -smoother " << s.c_str()
	       << ", use chebyshev or ilu0\n";
	return 0;
      }
    } else if (arg == "-preconditioner") {
      if (OPS_GetNumRemainingInputArgs() < 1) {
	opserr << "WARNING system AMG -preconditioner needs amg or schur\n";
	return 0;
      }
      std::string s = nextString();
      if (s == "amg" || s == "AMG")
	precond = AMGSolver::AMG;
      else if (s == "schur" || s == "Schur")
	precond = AMGSolver::Schur;
      else {
	opserr << "WARNING system AMG - unknown -preconditioner " << s.c_str()
	       << ", use amg or schur\n";
	return 0;
      }
    } else if (arg == "-noRigid") {
      rigid = false;
    } else if (arg == "-reuse") {
      reuse = true;
    } else if (arg == "-print") {
      print = true;
    } else {
      opserr << "WARNING system AMG - unknown option " << arg.c_str() << "\n";
      return 0;
    }
  }

  if (krylov < 0 || precond < 0 || smoother < 0) {
    opserr << "WARNING system AMG - missing";
    if (krylov < 0) opserr << " -solver";
    if (precond < 0) opserr << " -preconditioner";
    if (smoother < 0) opserr << " -smoother";
    opserr << ": want system AMG -solver cg|gmres|bicgstab -preconditioner amg|schur"
	   << " -smoother chebyshev|ilu0 <-tol $tol> <-maxIter $n> <-noRigid> <-reuse> <-print>\n";
    return 0;
  }

  if (precond == AMGSolver::Schur && krylov == AMGSolver::CG) {
    opserr << "WARNING system AMG - -solver cg cannot be used with -preconditioner schur"
	   << " (the preconditioner is not symmetric): use gmres or bicgstab\n";
    return 0;
  }

  AMGSolver *theSolver = new AMGSolver(krylov, smoother, tol, maxIter, rigid, reuse, print, precond);
  return new SparseGenColLinSOE(*theSolver);
}

#endif // _AMGCL_SOLVER
