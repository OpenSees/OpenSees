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
// Description: SparseDirectBackend using the sparse solvers in Apple's
// Accelerate framework (macOS 10.13+):
//    Unsymmetric -> QR  (Accelerate has no sparse LU)
//    Symmetric   -> LDL^T with threshold partial pivoting
//    SPD         -> Cholesky
// The symbolic factorization is kept until the pattern changes; a new set of
// values is factored with SparseRefactor(), reusing the factor storage.

#include <SparseDirectBackend.h>

#ifdef _ACCELERATE_SPARSE

#include <Accelerate/Accelerate.h>     // clang only (CMakeLists.txt)
#include <OPS_Globals.h>
#include <stdlib.h>
#include <vector>

static void
accelerateReportError(const char *message)
{
  // without this callback Accelerate calls __builtin_trap() on a parameter error
  opserr << "WARNING SparseDirect (Accelerate): " << message << endln;
}

static const char *
accelerateStatus(SparseStatus_t status)
{
  switch (status) {
  case SparseStatusOK:            return "ok";
  case SparseFactorizationFailed: return "factorization failed";
  case SparseMatrixIsSingular:    return "matrix is singular";
  case SparseInternalError:       return "internal error";
  case SparseParameterError:      return "parameter error";
  case SparseStatusReleased:      return "factorization released";
  default:                        return "unknown status";
  }
}

class AccelerateSparseBackend : public SparseDirectBackend
{
  public:
    AccelerateSparseBackend(int type)
      :matType(type), n(0), haveSymbolic(false), haveNumeric(false)
    {}

    ~AccelerateSparseBackend()
    {
      this->release();
    }

    const char *name(void) const
    {
      switch (matType) {
      case Symmetric: return "Accelerate LDLT";
      case SPD:       return "Accelerate Cholesky";
      default:        return "Accelerate QR";
      }
    }

    int analyze(int size, const long *colStart, const int *rowIndex)
    {
      this->release();

      n = size;
      int nnz = (int)colStart[n];
      columnStarts.assign(colStart, colStart + n + 1);
      rowIndices.assign(rowIndex, rowIndex + nnz);

      structure.rowCount = n;
      structure.columnCount = n;
      structure.columnStarts = columnStarts.data();
      structure.rowIndices = rowIndices.data();
      structure.blockSize = 1;
      structure.attributes.transpose = false;
      structure.attributes._reserved = 0;
      structure.attributes._allocatedBySparse = false;
      if (matType == Unsymmetric) {
	structure.attributes.kind = SparseOrdinary;
	structure.attributes.triangle = SparseLowerTriangle; // ignored
      } else {
	structure.attributes.kind = SparseSymmetric;
	structure.attributes.triangle = SparseLowerTriangle;
      }

      SparseSymbolicFactorOptions options;
      options.control = SparseDefaultControl;
      // symmetric/SPD: METIS nested dissection, not the default (AMD). 3D brick cube,
      // Cholesky: same time up to ~30k dof, 3.4x faster and 40% less memory at 390k
      // dof; LDLT 5.4x faster at 200k dof
      options.orderMethod = (matType == Unsymmetric) ? SparseOrderDefault : SparseOrderMetis;
      options.order = NULL;
      options.ignoreRowsAndColumns = NULL;
      options.malloc = malloc;
      options.free = free;
      options.reportError = accelerateReportError;

      SparseFactorization_t type = SparseFactorizationQR;
      if (matType == Symmetric)
	type = SparseFactorizationLDLTTPP;
      else if (matType == SPD)
	type = SparseFactorizationCholesky;

      symbolic = SparseFactor(type, structure, options);
      if (symbolic.status != SparseStatusOK) {
	opserr << "WARNING SparseDirect (Accelerate) - symbolic factorization failed: "
	       << accelerateStatus(symbolic.status) << endln;
	SparseCleanup(symbolic);
	return -1;
      }
      haveSymbolic = true;
      return 0;
    }

    int factor(const double *values)
    {
      if (!haveSymbolic)
	return -1;

      SparseMatrix_Double A;
      A.structure = structure;
      A.data = const_cast<double *>(values);

      if (haveNumeric && numeric.status == SparseStatusOK) {
	SparseRefactor(A, &numeric);
      } else {
	if (haveNumeric)
	  SparseCleanup(numeric);
	numeric = SparseFactor(symbolic, A);
	haveNumeric = true;
      }

      if (numeric.status != SparseStatusOK) {
	opserr << "WARNING SparseDirect (" << this->name() << ") - factorization failed: "
	       << accelerateStatus(numeric.status) << endln;
	return -2;
      }
      return 0;
    }

    int solve(const double *b, double *x)
    {
      if (!haveNumeric || numeric.status != SparseStatusOK)
	return -3;

      DenseVector_Double B, X;
      B.count = n;
      B.data = const_cast<double *>(b);
      X.count = n;
      X.data = x;
      SparseSolve(numeric, B, X);
      return 0;
    }

  private:
    void release(void)
    {
      if (haveNumeric)
	SparseCleanup(numeric);
      if (haveSymbolic)
	SparseCleanup(symbolic);
      haveNumeric = false;
      haveSymbolic = false;
    }

    int matType;
    int n;
    std::vector<long> columnStarts;  // Accelerate keeps pointers to these
    std::vector<int> rowIndices;
    SparseMatrixStructure structure;
    SparseOpaqueSymbolicFactorization symbolic;
    SparseOpaqueFactorization_Double numeric;
    bool haveSymbolic;
    bool haveNumeric;
};

SparseDirectBackend *
newAccelerateSparseBackend(int matType)
{
  return new AccelerateSparseBackend(matType);
}

#else

SparseDirectBackend *
newAccelerateSparseBackend(int matType)
{
  return 0;
}

#endif
