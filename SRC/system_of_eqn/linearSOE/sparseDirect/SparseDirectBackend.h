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

#ifndef SparseDirectBackend_h
#define SparseDirectBackend_h

// Written: fmk & Claude (opus 5.5)
// Created: 12/26
//
// Description: internal interface used by SparseDirectSolver to talk to a
// platform sparse direct solver (Apple Accelerate, Intel MKL PARDISO, ...).
//
// The pattern handed to analyze() is compressed sparse column, 0-based, with
// the row indices of each column sorted in increasing order and the diagonal
// present. For an unsymmetric matrix it is the full matrix; for a symmetric
// or SPD matrix only the lower triangle (row >= col) is given.
//
// Calling sequence: analyze() whenever the pattern changes, then factor()
// whenever the values change, then solve() any number of times.

class SparseDirectBackend
{
  public:
    enum MatrixType { Unsymmetric = 0, Symmetric = 1, SPD = 2 };

    virtual ~SparseDirectBackend() {}

    virtual const char *name(void) const = 0;

    virtual int analyze(int n, const long *colStart, const int *rowIndex) = 0;
    virtual int factor(const double *values) = 0;
    virtual int solve(const double *b, double *x) = 0;
};

// factories, each returns 0 if that back end was not compiled in
SparseDirectBackend *newAccelerateSparseBackend(int matType);
SparseDirectBackend *newPardisoSparseBackend(int matType);
SparseDirectBackend *newMumpsSparseBackend(int matType);

#endif
