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


#ifndef PetscSolver_h
#define PetscSolver_h

// Description: PetscSolver solves the distributed system of a PetscSOE with a
// PETSc KSP (Krylov method and preconditioner, or a direct solver through
// -ksp_type preonly), chosen at run time by PETSc options, e.g.
//   system Petsc -ksp_type cg -pc_type gamg
// The KSP is kept between solves; its preconditioner is rebuilt only when the
// matrix has changed since the last solve.

#include <petscksp.h>
#include <LinearSOESolver.h>
#include <string>

class PetscSOE;

class PetscSolver : public LinearSOESolver
{
public:
    PetscSolver();
    ~PetscSolver();

    int solve(void);
    int setSize(void);
    virtual int setLinearSOE(PetscSOE &theSOE);

    // PETSc runtime options, e.g. "-ksp_type cg -pc_type gamg", from system Petsc;
    // PetscSOE::setSize gives them to PETSc on every process
    void setOptions(const std::string &opts) { options = opts; }
    const std::string &getOptions(void) const { return options; }

    int sendSelf(int commitTag, Channel &theChannel);
    int recvSelf(int commitTag, Channel &theChannel,
                    FEM_ObjectBroker &theBroker);

protected:
    PetscSOE *theSOE;

private:
    KSP ksp;
    bool is_KSP_initialized;
    std::string options;
};

#endif
