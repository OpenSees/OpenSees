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
// Description: SparseDirectBackend using Intel oneMKL PARDISO (x86-64).
//    Unsymmetric -> mtype 11 (real unsymmetric)
//    Symmetric   -> mtype -2 (real symmetric indefinite)
//    SPD         -> mtype  2 (real symmetric positive definite)
//
// PARDISO wants compressed sparse row storage. The column-compressed pattern
// given to analyze() is passed unchanged:
//  - unsymmetric: CSC of A is CSR of A^T, so iparm[11] = 2 makes PARDISO
//    solve with the transpose of what it was given, i.e. A x = b.
//  - symmetric: the lower triangle in CSC is the upper triangle in CSR,
//    which is what PARDISO expects for mtype 2 and -2.
//
// Analysis (ordering + symbolic factorization, phase 11) is done once per
// pattern, together with the first numerical factorization (phase 12); later
// factorizations of the same pattern are phase 22 only. Threads are set
// with MKL_NUM_THREADS or OMP_NUM_THREADS.

#include <SparseDirectBackend.h>

#ifdef _PARDISO

#include <mkl.h>
#include <OPS_Globals.h>
#include <vector>

static const char *
pardisoError(MKL_INT error)
{
  switch (error) {
  case  0: return "no error";
  case -1: return "input inconsistent";
  case -2: return "not enough memory";
  case -3: return "reordering problem";
  case -4: return "zero pivot, numerical factorization or iterative refinement problem";
  case -5: return "unclassified (internal) error";
  case -6: return "reordering failed";
  case -7: return "diagonal matrix is singular";
  case -8: return "32-bit integer overflow problem";
  case -9: return "not enough memory for OOC";
  case -10: return "error opening OOC files";
  case -11: return "read/write error with OOC files";
  case -12: return "pardiso_64 called from 32-bit library";
  case -13: return "interrupted by the mkl_progress function";
  case -15: return "internal error during iterative refinement";
  default: return "unknown error";
  }
}

class PardisoSparseBackend : public SparseDirectBackend
{
  public:
    PardisoSparseBackend(int type)
      :matType(type), n(0), haveAnalysis(false), haveMemory(false),
       values(0)
    {
      if (matType == Symmetric)
	mtype = -2;
      else if (matType == SPD)
	mtype = 2;
      else
	mtype = 11;

      for (int i = 0; i < 64; i++) {
	pt[i] = 0;
	iparm[i] = 0;
      }
      pardisoinit(pt, &mtype, iparm);

      iparm[1] = 2;      // METIS nested dissection ordering
      iparm[7] = 2;      // up to 2 iterative refinement steps
      iparm[34] = 1;     // zero-based indexing
      if (mtype == 11)
	iparm[11] = 2;   // we pass CSR of A^T, so solve the transposed system
    }

    ~PardisoSparseBackend()
    {
      this->release();
    }

    const char *name(void) const
    {
      switch (matType) {
      case Symmetric: return "PARDISO symmetric indefinite";
      case SPD:       return "PARDISO SPD";
      default:        return "PARDISO unsymmetric";
      }
    }

    int analyze(int size, const long *colStart, const int *rowIndex)
    {
      this->release();

      n = size;
      MKL_INT nnz = (MKL_INT)colStart[n];
      ia.resize(n + 1);
      for (int i = 0; i <= n; i++)
	ia[i] = (MKL_INT)colStart[i];
      ja.assign(rowIndex, rowIndex + nnz);

      // the analysis is done with the first factorization, as the
      // scaling and matching for unsymmetric matrices need the values
      haveAnalysis = false;
      return 0;
    }

    int factor(const double *a)
    {
      values = a;
      MKL_INT phase = haveAnalysis ? 22 : 12;
      MKL_INT error = this->call(phase, 0, 0);
      haveMemory = true;
      if (error != 0) {
	opserr << "WARNING SparseDirect (" << this->name() << ") - "
	       << (phase == 12 ? "analysis/" : "") << "factorization failed, error "
	       << (int)error << ": " << pardisoError(error) << endln;
	haveAnalysis = false;
	return -2;
      }
      haveAnalysis = true;
      return 0;
    }

    int solve(const double *b, double *x)
    {
      if (!haveAnalysis)
	return -3;
      MKL_INT error = this->call(33, const_cast<double *>(b), x);
      if (error != 0) {
	opserr << "WARNING SparseDirect (" << this->name() << ") - solve failed, error "
	       << (int)error << ": " << pardisoError(error) << endln;
	return -3;
      }
      return 0;
    }

  private:
    MKL_INT call(MKL_INT phase, double *b, double *x)
    {
      MKL_INT maxfct = 1, mnum = 1, nrhs = 1, msglvl = 0, error = 0;
      MKL_INT size = n;
      MKL_INT idum = 0;
      double ddum = 0.0;
      pardiso(pt, &maxfct, &mnum, &mtype, &phase, &size,
	      const_cast<double *>(values), ia.data(), ja.data(),
	      &idum, &nrhs, iparm, &msglvl,
	      b != 0 ? b : &ddum, x != 0 ? x : &ddum, &error);
      return error;
    }

    void release(void)
    {
      if (haveMemory) {
	this->call(-1, 0, 0);
	haveMemory = false;
      }
      haveAnalysis = false;
    }

    int matType;
    MKL_INT mtype;
    int n;
    void *pt[64];
    MKL_INT iparm[64];
    std::vector<MKL_INT> ia, ja;
    bool haveAnalysis;
    bool haveMemory;
    const double *values;   // PARDISO reads A again during refinement in phase 33
};

SparseDirectBackend *
newPardisoSparseBackend(int matType)
{
  return new PardisoSparseBackend(matType);
}

#else

SparseDirectBackend *
newPardisoSparseBackend(int matType)
{
  return 0;
}

#endif
