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


#include <OPS_Globals.h>
#include <PetscSolver.h>
#include <PetscSOE.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <Vector.h>

PetscSolver::PetscSolver()
    : LinearSOESolver(SOLVER_TAGS_PetscSolver), theSOE(0), ksp(0),
      is_KSP_initialized(false)
{
}

PetscSolver::~PetscSolver()
{
    // not after PetscFinalize (at the end of the run)
    PetscBool finalized = PETSC_FALSE;
    PetscFinalized(&finalized);
    if (is_KSP_initialized && !finalized)
        KSPDestroy(&ksp);
}

int
PetscSolver::solve(void)
{
    int size = theSOE->size;
    int processID = theSOE->processID;
    PetscErrorCode ierr;

    // the matrix: values added by every process, to rows any process owns
    ierr = MatAssemblyBegin(theSOE->A, MAT_FINAL_ASSEMBLY);
    CHKERRQ(ierr);
    ierr = MatAssemblyEnd(theSOE->A, MAT_FINAL_ASSEMBLY);
    CHKERRQ(ierr);

    if (!is_KSP_initialized)
    {
        ierr = KSPCreate(PETSC_COMM_WORLD, &ksp);
        CHKERRQ(ierr);
        ierr = KSPSetOperators(ksp, theSOE->A, theSOE->A);
        CHKERRQ(ierr);
        ierr = KSPSetFromOptions(ksp);   // -ksp_type, -pc_type, -ksp_rtol, ...
        CHKERRQ(ierr);
        is_KSP_initialized = true;
    }
    else
    {
        ierr = KSPSetOperators(ksp, theSOE->A, theSOE->A);
        CHKERRQ(ierr);
    }
    // keep the preconditioner (factorization, AMG hierarchy) while the matrix
    // is unchanged, e.g. linear dynamic analyses or ModifiedNewton
    ierr = KSPSetReusePreconditioner(ksp, theSOE->isFactored ? PETSC_TRUE : PETSC_FALSE);
    CHKERRQ(ierr);

    // the right hand side: each process has added its part to its full copy
    // of B; process 0 sums them and sends the sum back to all
    static Vector recvVector(1);
    Vector *vectX = theSOE->vectX;
    Vector *vectB = theSOE->vectB;
    vectX->Zero();
    int numChannels = theSOE->numChannels;
    Channel **theChannels = theSOE->theChannels;
    if (processID != 0)
    {
        Channel *theChannel = theChannels[0];
        theChannel->sendVector(0, 0, *vectB);
        theChannel->recvVector(0, 0, *vectB);
    }
    else
    {
        if (recvVector.Size() != size)
            recvVector.resize(size);
        for (int j = 0; j < numChannels; j++)
        {
            theChannels[j]->recvVector(0, 0, recvVector);
            *vectB += recvVector;
        }
        for (int j = 0; j < numChannels; j++)
            theChannels[j]->sendVector(0, 0, *vectB);
    }

    // this process's rows of B into the PETSc vector b
    PetscInt nLocal = 0;
    PetscScalar *bArray = 0;
    VecGetLocalSize(theSOE->b, &nLocal);
    VecGetArray(theSOE->b, &bArray);
    for (PetscInt i = 0; i < nLocal; i++)
        bArray[i] = theSOE->B[theSOE->startRow + i];
    VecRestoreArray(theSOE->b, &bArray);

    ierr = KSPSolve(ksp, theSOE->b, theSOE->x);
    CHKERRQ(ierr);

    // a solve that did not converge is a failure (the same on every process)
    KSPConvergedReason reason;
    KSPGetConvergedReason(ksp, &reason);
    if (reason < 0)
    {
        PetscInt its = 0;
        const char *why = "";
        KSPGetIterationNumber(ksp, &its);
        KSPGetConvergedReasonString(ksp, &why);
        if (processID == 0)
            opserr << "WARNING system Petsc - the solve failed (" << why << ") after "
                   << (int)its << " iterations\n";
        theSOE->isFactored = 0;
        return -1;
    }
    theSOE->isFactored = 1;

    // this process's rows of x into X; process 0 sums the parts and sends X to all
    const PetscScalar *xArray = 0;
    VecGetArrayRead(theSOE->x, &xArray);
    for (PetscInt i = 0; i < nLocal; i++)
        theSOE->X[theSOE->startRow + i] = xArray[i];
    VecRestoreArrayRead(theSOE->x, &xArray);

    if (processID != 0)
    {
        Channel *theChannel = theChannels[0];
        theChannel->sendVector(0, 0, *vectX);
        theChannel->recvVector(0, 0, *vectX);
    }
    else
    {
        if (recvVector.Size() != size)
            recvVector.resize(size);
        for (int j = 0; j < numChannels; j++)
        {
            theChannels[j]->recvVector(0, 0, recvVector);
            *vectX += recvVector;
        }
        for (int j = 0; j < numChannels; j++)
            theChannels[j]->sendVector(0, 0, *vectX);
    }

    return 0;
}

int
PetscSolver::setSize()
{
    // a new matrix: a new KSP at the next solve
    if (is_KSP_initialized)
    {
        KSPDestroy(&ksp);
        is_KSP_initialized = false;
    }
    return 0;
}

int
PetscSolver::setLinearSOE(PetscSOE &theSys)
{
    theSOE = &theSys;
    return 0;
}

int
PetscSolver::sendSelf(int cTag, Channel &theChannel)
{
    // the options go to the other processes in PetscSOE::setSize
    return 0;
}

int
PetscSolver::recvSelf(int cTag, Channel &theChannel,
                         FEM_ObjectBroker &theBroker)
{
    return 0;
}
