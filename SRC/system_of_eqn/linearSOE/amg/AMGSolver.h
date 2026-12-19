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
                                                                        
// Description: system AMG - an iterative solver for large sparse systems:
// a Krylov method (CG, BiCGStab or GMRES) preconditioned by smoothed
// aggregation algebraic multigrid, using the AMGCL library (MIT licence,
// https://github.com/ddemidov/amgcl). For solids and frames the rigid body
// modes, from the node coordinates, are given to the multigrid as its near
// null space, which keeps the iterations few as the model grows.
// -preconditioner schur (ideal for u-p problems: the last DOF of each node
// with ndm+1 DOFs is taken as a pressure) gives a Schur complement pressure
// correction preconditioner: one multigrid for the displacements, one for the
// pressures. Not for constraints Lagrange.
//
//   system AMG -solver cg|bicgstab|gmres -preconditioner amg|schur
//              -smoother chebyshev|ilu0 <-tol $tol> <-maxIter $n>
//              <-noRigid> <-reuse> <-print>
// (the solver, preconditioner and smoother must be given)

#ifndef AMGSolver_h
#define AMGSolver_h

#include <SparseGenColLinSolver.h>
#include <vector>
#include <cstddef>

class AMGSolverImpl;

class AMGSolver : public SparseGenColLinSolver
{
  public:
    enum Krylov { CG = 0, BiCGStab = 1, GMRES = 2 };
    enum Smoother { Chebyshev = 0, ILU0 = 1 };
    enum Preconditioner { AMG = 0, Schur = 1 };

    AMGSolver(int krylov = CG, int smoother = Chebyshev, double tol = 1.0e-10,
	      int maxIter = 1000, bool rigid = true, bool reuse = false,
	      bool print = false, int precond = AMG);
    ~AMGSolver();

    int solve(void);
    int setSize(void);

    int sendSelf(int commitTag, Channel &theChannel);
    int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);

  private:
    void classifyEquations(void);

    int krylov, smoother, precond;
    double tol;
    int maxIter;
    bool rigid, reuse, print;

    // the matrix in compressed rows (the SOE stores it by column)
    std::vector<std::ptrdiff_t> ptr, col;
    std::vector<double> val;
    std::vector<int> csrPos;       // csrPos[k]: position in the SOE A of val[k]

    // pmask[eq] 1: a pressure (schur) or a Lagrange multiplier equation
    std::vector<char> pmask;
    int numP;
    bool multipliers;              // some of them Lagrange multipliers

    // rigid body modes, row-major (equations not in pmask) x nullCols
    std::vector<double> nullspace;
    int nullCols;

    AMGSolverImpl *impl;           // AMGCL solver (multigrid hierarchy)
};

void *OPS_AMGSolver(void);

#endif
