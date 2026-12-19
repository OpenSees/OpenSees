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

// Written: fmk & Claude (opus 5.5)
// Created: 12/26
//
// Description: implementation of SparseDirectSolver, see the header.

#include <SparseDirectSolver.h>
#include <SparseDirectBackend.h>
#include <SparseGenColLinSOE.h>
#include <SuperLU.h>
#include <classTags.h>
#include <elementAPI.h>
#include <OPS_Globals.h>
#include <ID.h>
#include <Channel.h>

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>

static bool sparseDirectFallbackReported = false;

// the SOE for a backend (Auto: best in the build) and matrix type; SuperLU when
// none of the backends was compiled in, or -backend superlu (backend < 0)
static SparseGenColLinSOE *
makeSparseDirectSOE(int backend, int matType, bool reuse, bool quiet)
{
  SparseGenColLinSolver *theSolver = 0;
  if (backend >= 0 && SparseDirectSolver::isAvailable(backend)) {
    theSolver = new SparseDirectSolver(backend, matType, reuse);
  } else {
    if (backend == SparseDirectSolver::Auto && !quiet && !sparseDirectFallbackReported) {
      opserr << "system SparseDirect - no Accelerate, PARDISO or MUMPS in this build, using SuperLU\n";
      sparseDirectFallbackReported = true;
    }
    theSolver = new SuperLU(2, 0.0, 6, 6, 'N');   // permSpec 2, as system SuperLU
  }
  return new SparseGenColLinSOE(*theSolver);
}

LinearSOE *
OPS_DefaultSparseDirectSOE(void)
{
  return makeSparseDirectSOE(SparseDirectSolver::Auto, SparseDirectBackend::Symmetric,
			     false, true);
}

// the next argument as a string: OPS_GetString returns 0 past the end in the
// Tcl interpreter; never construct a std::string from 0
static std::string
nextString(void)
{
  if (OPS_GetNumRemainingInputArgs() < 1)
    return std::string();
  const char *s = OPS_GetString();
  return (s != 0) ? std::string(s) : std::string();
}

void *
OPS_SparseDirectSolver(void)
{
  int matType = SparseDirectBackend::Unsymmetric;
  int backend = SparseDirectSolver::Auto;
  bool reuse = false;

  while (OPS_GetNumRemainingInputArgs() > 0) {
    std::string arg = nextString();
    if (arg == "-unsymm" || arg == "-unsym" || arg == "-unsymmetric") {
      matType = SparseDirectBackend::Unsymmetric;
    } else if (arg == "-symm" || arg == "-sym" || arg == "-symmetric") {
      matType = SparseDirectBackend::Symmetric;
    } else if (arg == "-spd" || arg == "-SPD") {
      matType = SparseDirectBackend::SPD;
    } else if (arg == "-reuse") {
      reuse = true;
    } else if (arg == "-backend") {
      if (OPS_GetNumRemainingInputArgs() < 1) {
	opserr << "WARNING system SparseDirect -backend needs a name: accelerate, pardiso, mumps or superlu\n";
	return 0;
      }
      std::string name = nextString();
      std::transform(name.begin(), name.end(), name.begin(), ::tolower);
      if (name == "auto")
	backend = SparseDirectSolver::Auto;
      else if (name == "accelerate")
	backend = SparseDirectSolver::Accelerate;
      else if (name == "pardiso" || name == "mkl")
	backend = SparseDirectSolver::Pardiso;
      else if (name == "mumps")
	backend = SparseDirectSolver::Mumps;
      else if (name == "superlu")
	backend = -1;
      else {
	opserr << "WARNING system SparseDirect - unknown backend " << name.c_str()
	       << ", use accelerate, pardiso, mumps or superlu\n";
	return 0;
      }
    } else {
      opserr << "WARNING system SparseDirect - unknown option " << arg.c_str()
	     << ", ignored\n";
    }
  }

  // a backend this build does not have (e.g. accelerate in a gcc or Linux build):
  // use the default choice, so the same script runs with every build
  if (backend > 0 && !SparseDirectSolver::isAvailable(backend)) {
    const char *names[] = {"auto", "accelerate", "pardiso", "mumps"};
    opserr << "WARNING system SparseDirect - backend " << names[backend]
	   << " not available in this build, using the default\n";
    backend = SparseDirectSolver::Auto;
  }

  return makeSparseDirectSOE(backend, matType, reuse, false);
}


bool
SparseDirectSolver::isAvailable(int backend)
{
  bool haveAccelerate = false;
  bool havePardiso = false;
  bool haveMumps = false;
#ifdef _ACCELERATE_SPARSE
  haveAccelerate = true;
#endif
#ifdef _PARDISO
  havePardiso = true;
#endif
#ifdef _MUMPS_SEQ
  haveMumps = true;
#endif

  switch (backend) {
  case Accelerate: return haveAccelerate;
  case Pardiso:    return havePardiso;
  case Mumps:      return haveMumps;
  case Auto:       return haveAccelerate || havePardiso || haveMumps;
  default:         return false;
  }
}


SparseDirectSolver::SparseDirectSolver(int backend, int type, bool reuseFactor)
  :SparseGenColLinSolver(SOLVER_TAGS_SparseDirectSolver),
   backendType(backend), matType(type), reuse(reuseFactor), haveFactor(false),
   theBackend(0),
   symmetryWarned(false)
{

}


SparseDirectSolver::~SparseDirectSolver()
{
  if (theBackend != 0)
    delete theBackend;
}


int
SparseDirectSolver::createBackend(void)
{
  if (theBackend != 0)
    return 0;

  int backend = backendType;
  if (backend == Auto) {
    // PARDISO where there is MKL; Accelerate for symmetric matrices on macOS
    // (it has no LU, only QR, for unsymmetric ones); otherwise MUMPS
#if defined(_PARDISO)
    backend = Pardiso;
#elif defined(_ACCELERATE_SPARSE) && defined(_MUMPS_SEQ)
    backend = (matType == SparseDirectBackend::Unsymmetric) ? Mumps : Accelerate;
#elif defined(_ACCELERATE_SPARSE)
    backend = Accelerate;
#elif defined(_MUMPS_SEQ)
    backend = Mumps;
#endif
  }

  if (backend == Accelerate)
    theBackend = newAccelerateSparseBackend(matType);
  else if (backend == Pardiso)
    theBackend = newPardisoSparseBackend(matType);
  else if (backend == Mumps)
    theBackend = newMumpsSparseBackend(matType);

  if (theBackend == 0) {
    opserr << "WARNING SparseDirectSolver - requested backend not available in this build\n";
    return -1;
  }
  return 0;
}


int
SparseDirectSolver::setSize(void)
{
  if (theSOE == 0) {
    opserr << "WARNING SparseDirectSolver::setSize() - no LinearSOE set\n";
    return -1;
  }

  if (this->createBackend() < 0)
    return -1;

  int n = theSOE->size;
  if (n <= 0)
    return 0;

  const int *soeColStart = theSOE->colStartA;
  const int *soeRow = theSOE->rowA;
  bool lowerOnly = (matType != SparseDirectBackend::Unsymmetric);

  // sorted copy of each column of the SOE pattern: (row, SOE position)
  std::vector<std::pair<int,int> > column;
  std::vector<long> fullStart(n + 1);
  std::vector<int> fullRow;
  std::vector<int> fullPos;
  fullRow.reserve(theSOE->nnz);
  fullPos.reserve(theSOE->nnz);

  fullStart[0] = 0;
  for (int j = 0; j < n; j++) {
    column.clear();
    for (int k = soeColStart[j]; k < soeColStart[j+1]; k++)
      column.push_back(std::make_pair(soeRow[k], k));
    std::sort(column.begin(), column.end());
    for (size_t k = 0; k < column.size(); k++) {
      fullRow.push_back(column[k].first);
      fullPos.push_back(column[k].second);
    }
    fullStart[j+1] = (long)fullRow.size();
  }

  // backend pattern
  colStart.assign(n + 1, 0);
  rowIndex.clear();
  soePos.clear();
  transPos.clear();

  for (int j = 0; j < n; j++) {
    bool haveDiag = false;
    for (long k = fullStart[j]; k < fullStart[j+1]; k++) {
      int i = fullRow[k];
      if (i == j)
	haveDiag = true;
      if (lowerOnly && i < j)
	continue;
      rowIndex.push_back(i);
      soePos.push_back(fullPos[k]);

      if (lowerOnly && i > j) {
	// position of (j,i), i.e. row j in column i
	std::vector<int>::const_iterator first = fullRow.begin() + fullStart[i];
	std::vector<int>::const_iterator last  = fullRow.begin() + fullStart[i+1];
	std::vector<int>::const_iterator it = std::lower_bound(first, last, j);
	if (it != last && *it == j)
	  transPos.push_back(fullPos[it - fullRow.begin()]);
	else
	  transPos.push_back(-2);  // transpose not in the pattern
      } else if (lowerOnly) {
	transPos.push_back(-1);    // diagonal
      }
    }
    if (!haveDiag) {
      // the SOE always stores the diagonal, so this should not happen
      opserr << "WARNING SparseDirectSolver::setSize() - no diagonal in column "
	     << j << endln;
      return -1;
    }
    colStart[j+1] = (long)rowIndex.size();
  }

  values.resize(rowIndex.size());
  haveFactor = false;
  symmetryWarned = false;

  if (theBackend->analyze(n, colStart.data(), rowIndex.data()) < 0) {
    opserr << "WARNING SparseDirectSolver::setSize() - "
	   << theBackend->name() << " analysis failed\n";
    return -1;
  }

  return 0;
}


void
SparseDirectSolver::checkSymmetry(void)
{
  if (symmetryWarned || matType == SparseDirectBackend::Unsymmetric)
    return;

  const double *A = theSOE->A;
  double maxA = 0.0;
  double maxDiff = 0.0;
  for (size_t p = 0; p < soePos.size(); p++) {
    double a = A[soePos[p]];
    maxA = std::max(maxA, std::fabs(a));
    if (transPos[p] >= 0)
      maxDiff = std::max(maxDiff, std::fabs(a - A[transPos[p]]));
    else if (transPos[p] == -2)
      maxDiff = std::max(maxDiff, std::fabs(a));
  }

  if (maxDiff > 1.0e-8 * maxA) {
    opserr << "WARNING SparseDirectSolver - matrix declared symmetric is not: max |A(i,j)-A(j,i)| = "
	   << maxDiff << ", max |A(i,j)| = " << maxA
	   << "; only the lower triangle is used: for an unsymmetric model use"
	   << " system SparseDirect -unsymm (the default system, when none is given,"
	   << " is SparseDirect -symm)\n";
    symmetryWarned = true;
  }
}


int
SparseDirectSolver::solve(void)
{
  if (theSOE == 0) {
    opserr << "WARNING SparseDirectSolver::solve() - no LinearSOE set\n";
    return -1;
  }
  if (theBackend == 0) {
    opserr << "WARNING SparseDirectSolver::solve() - no backend, setSize() failed\n";
    return -1;
  }

  int n = theSOE->size;
  if (n == 0)
    return 0;

  if (theSOE->factored == false) {
    const double *A = theSOE->A;
    bool same = reuse && haveFactor;
    if (same) {
      // compare with the values last factored while copying; exact
      // comparison (a NaN always counts as a change)
      for (size_t p = 0; p < soePos.size(); p++) {
	double a = A[soePos[p]];
	if (a != values[p]) {
	  same = false;
	  values[p] = a;
	}
      }
    } else {
      for (size_t p = 0; p < soePos.size(); p++)
	values[p] = A[soePos[p]];
    }

    if (!same) {
      this->checkSymmetry();
      haveFactor = false;
      if (theBackend->factor(values.data()) < 0)
	return -2;
      haveFactor = true;
    }
    theSOE->factored = true;
  }

  if (theBackend->solve(theSOE->B, theSOE->X) < 0)
    return -3;

  return 0;
}


int
SparseDirectSolver::sendSelf(int commitTag, Channel &theChannel)
{
  static ID data(3);
  data(0) = backendType;
  data(1) = matType;
  data(2) = reuse ? 1 : 0;
  return theChannel.sendID(0, commitTag, data);
}


int
SparseDirectSolver::recvSelf(int commitTag, Channel &theChannel,
			     FEM_ObjectBroker &theBroker)
{
  static ID data(3);
  if (theChannel.recvID(0, commitTag, data) < 0)
    return -1;
  backendType = data(0);
  matType = data(1);
  reuse = (data(2) != 0);
  haveFactor = false;
  if (theBackend != 0) {
    delete theBackend;
    theBackend = 0;
  }
  return 0;
}
