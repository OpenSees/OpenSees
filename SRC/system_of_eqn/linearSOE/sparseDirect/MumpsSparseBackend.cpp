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
// Description: SparseDirectBackend using sequential MUMPS (built without
// MPI, -DMUMPS_SEQ_DIR):
//    Unsymmetric -> SYM = 0 (LU)
//    Symmetric   -> SYM = 2 (LDL^T, general symmetric)
//    SPD         -> SYM = 1 (LDL^T, positive definite)
// The matrix is given to MUMPS as 1-based triplets (centralized assembled
// format). The analysis (JOB=1) is done with the first factorization of a
// pattern, as MUMPS may use the values to scale and permute; later
// factorizations of the same pattern are JOB=2 only.

#include <SparseDirectBackend.h>

#ifdef _MUMPS_SEQ

#include <dmumps_c.h>
#include <OPS_Globals.h>
#include <string.h>
#include <vector>

#define MUMPS_ICNTL(I) icntl[(I)-1]
#define MUMPS_INFOG(I) infog[(I)-1]
#define MUMPS_USE_COMM_WORLD -987654

class MumpsSparseBackend : public SparseDirectBackend
{
  public:
    MumpsSparseBackend(int type)
      :matType(type), n(0), initialized(false), haveAnalysis(false),
       haveFactor(false), workspace(20)
    {
      memset(&id, 0, sizeof(id));
    }

    ~MumpsSparseBackend()
    {
      if (initialized) {
	id.job = -2;
	dmumps_c(&id);
      }
    }

    const char *name(void) const
    {
      switch (matType) {
      case Symmetric: return "MUMPS symmetric";
      case SPD:       return "MUMPS SPD";
      default:        return "MUMPS unsymmetric";
      }
    }

    int analyze(int size, const long *colStart, const int *rowIndex)
    {
      if (!initialized) {
	id.job = -1;
	id.par = 1;
	id.sym = (matType == Symmetric) ? 2 : (matType == SPD ? 1 : 0);
	id.comm_fortran = MUMPS_USE_COMM_WORLD;
	dmumps_c(&id);
	if (id.MUMPS_INFOG(1) < 0) {
	  opserr << "WARNING SparseDirect (MUMPS) - initialization failed, INFOG(1) = "
		 << id.MUMPS_INFOG(1) << endln;
	  return -1;
	}
	initialized = true;

	// no output
	id.MUMPS_ICNTL(1) = -1;
	id.MUMPS_ICNTL(2) = -1;
	id.MUMPS_ICNTL(3) = -1;
	id.MUMPS_ICNTL(4) = 0;
      }

      n = size;
      long nnz = colStart[n];
      irn.resize(nnz);
      jcn.resize(nnz);
      for (int j = 0; j < n; j++)
	for (long k = colStart[j]; k < colStart[j+1]; k++) {
	  irn[k] = rowIndex[k] + 1;
	  jcn[k] = j + 1;
	}

      id.n = n;
      id.nz = 0;
      id.nnz = (MUMPS_INT8)nnz;
      id.irn = irn.data();
      id.jcn = jcn.data();

      haveAnalysis = false;
      haveFactor = false;
      return 0;
    }

    int factor(const double *values)
    {
      if (!initialized)
	return -1;

      id.a = const_cast<double *>(values);

      // workspace estimates can be too small: retry with more relaxation
      for (int attempt = 0; attempt < 4; attempt++) {
	id.MUMPS_ICNTL(14) = workspace;

	if (!haveAnalysis) {
	  id.job = 1;
	  dmumps_c(&id);
	  if (id.MUMPS_INFOG(1) < 0) {
	    this->reportError("analysis");
	    return -2;
	  }
	  haveAnalysis = true;
	}

	id.job = 2;
	dmumps_c(&id);
	int info = id.MUMPS_INFOG(1);
	if (info >= 0) {
	  haveFactor = true;
	  return 0;
	}
	if (info != -8 && info != -9)
	  break;
	workspace *= 2;
      }

      haveFactor = false;
      this->reportError("factorization");
      return -2;
    }

    int solve(const double *b, double *x)
    {
      if (!haveFactor)
	return -3;

      // MUMPS overwrites the right hand side with the solution
      if (x != b)
	memcpy(x, b, n * sizeof(double));
      id.rhs = x;
      id.nrhs = 1;
      id.lrhs = n;
      id.job = 3;
      dmumps_c(&id);
      if (id.MUMPS_INFOG(1) < 0) {
	this->reportError("solve");
	return -3;
      }
      return 0;
    }

  private:
    void reportError(const char *phase)
    {
      int info = id.MUMPS_INFOG(1);
      opserr << "WARNING SparseDirect (" << this->name() << ") - " << phase
	     << " failed, INFOG(1) = " << info << ", INFOG(2) = " << id.MUMPS_INFOG(2);
      switch (info) {
      case -6:
	opserr << ": matrix is singular in structure";
	break;
      case -10:
	opserr << ": matrix is numerically singular";
	break;
      case -8:
      case -9:
	opserr << ": workspace too small";
	break;
      case -13:
	opserr << ": out of memory";
	break;
      default:
	break;
      }
      opserr << endln;
    }

    int matType;
    int n;
    DMUMPS_STRUC_C id;
    std::vector<MUMPS_INT> irn, jcn;
    bool initialized;
    bool haveAnalysis;
    bool haveFactor;
    int workspace;   // ICNTL(14), percentage increase of the estimated workspace
};

SparseDirectBackend *
newMumpsSparseBackend(int matType)
{
  return new MumpsSparseBackend(matType);
}

#else

SparseDirectBackend *
newMumpsSparseBackend(int matType)
{
  return 0;
}

#endif
