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

#ifndef SparseDirectSolver_h
#define SparseDirectSolver_h

// Written: fmk & Claude (opus 5.5)
// Created: 12/26
//
// Description: SparseDirectSolver is a SparseGenColLinSolver that hands the
// system to the best sparse direct solver available on the platform:
//    x86-64 with Intel oneMKL  -> PARDISO
//    macOS                     -> Apple Accelerate (symmetric, SPD), and
//                                 MUMPS for unsymmetric if built with it
//    otherwise                 -> sequential MUMPS (-DMUMPS_SEQ_DIR)
// If none was compiled in, OPS_SparseDirectSolver() falls back to SuperLU.
//
// The matrix can be declared unsymmetric (default), symmetric (indefinite) or
// symmetric positive definite. For the symmetric types only the lower
// triangle is passed to the back end; the solver checks at each
// factorization that the matrix really is symmetric and warns once if not.
//
// With -reuse the matrix values are compared with those of the last
// factorization and, if identical, the factorization is reused (no extra
// memory: the backend copy of the values is compared while it is filled).
//
//   system SparseDirect <-unsymm | -symm | -spd> <-backend accelerate|pardiso|mumps|superlu>
//                       <-reuse>

#include <SparseGenColLinSolver.h>
#include <vector>

class SparseDirectBackend;

class SparseDirectSolver : public SparseGenColLinSolver
{
  public:
    enum Backend { Auto = 0, Accelerate = 1, Pardiso = 2, Mumps = 3 };

    SparseDirectSolver(int backend = Auto, int matType = 0, bool reuse = false);
    ~SparseDirectSolver();

    int solve(void);
    int setSize(void);

    int sendSelf(int commitTag, Channel &theChannel);
    int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);

    // true if the given back end was compiled in (Auto: any of them)
    static bool isAvailable(int backend);

  private:
    int createBackend(void);
    void checkSymmetry(void);

    int backendType;
    int matType;
    bool reuse;           // skip factorization if the values are unchanged
    bool haveFactor;      // backend holds a factorization of 'values'
    SparseDirectBackend *theBackend;

    // backend storage: CSC, sorted rows, full or lower triangle; entry p of
    // the backend matrix is A[soePos[p]] of the SOE matrix
    std::vector<long> colStart;
    std::vector<int> rowIndex;
    std::vector<int> soePos;
    std::vector<double> values;

    // symmetric types: for each entry p, SOE position of the transposed
    // entry (-1 diagonal, -2 transposed entry not in the pattern)
    std::vector<int> transPos;
    bool symmetryWarned;
};

void *OPS_SparseDirectSolver(void);

// the system used when a script gives no system command: SparseDirect -symm
// (best backend in the build, symmetric indefinite; SuperLU if none)
class LinearSOE;
LinearSOE *OPS_DefaultSparseDirectSOE(void);

#endif
