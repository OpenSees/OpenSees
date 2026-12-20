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
                                                                        
// Description: This file contains the implementation of MumpsSolver

// $Revision: 1.6 $
// $Date: 2008-04-01 00:35:04 $
// $Source: /usr/local/cvs/OpenSees/SRC/system_of_eqn/linearSOE/mumps/MumpsSolver.cpp,v $

// Written: fmk 
// Created: 02/06

#include <iostream>

#include <MumpsSolver.h>
#include <MumpsSOE.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <OPS_Globals.h>

#define ICNTL(I) icntl[(I)-1] /* macro s.t. indices match documentation */
#define CNTL(I) cntl[(I)-1]

#ifdef _PARALLEL_PROCESSING
#include <mpi.h>
#define OPENSEES_INCLUDED_MPI
#endif

#ifdef _PARALLEL_INTERPRETERS
#include <mpi.h>
#define OPENSEES_INCLUDED_MPI
#endif

#ifndef OPENSEES_INCLUDED_MPI
// sequential MUMPS: mpi.h from the MUMPS install's libseq stubs (include/mumps_seq)
#include <mpi.h>
#endif

#define MUMPS_USE_COMM_WORLD -987654

MumpsSolver::MumpsSolver(int ICNTL7, int ICNTL14, double BLREPS)
  :LinearSOESolver(SOLVER_TAGS_MumpsSolver),
   theMumpsSOE(0)
{
  memset(&id, 0, sizeof(id));

  init = false;
  id.job=-1; 
  id.par=1; 

#ifdef OPENSEES_INCLUDED_MPI
#ifdef _OPENMPI
  //  id.comm_fortran=-987654;
  id.comm_fortran=0;
#else
  id.comm_fortran=MPI_Comm_c2f(MPI_COMM_WORLD);
#endif
#else
  id.comm_fortran=MUMPS_USE_COMM_WORLD;
#endif

  // applied after the JOB=-1 initialization, which resets ICNTL to defaults
  icntl7 = ICNTL7;
  icntl14 = ICNTL14;
  blrEps = BLREPS;

  needsSetSize = false;
}

MumpsSolver::~MumpsSolver()
{
  if (init == true) {
    id.job=-2; 
    dmumps_c(&id); /* Terminate instance */
  }
}

int 
MumpsSolver::initializeMumps(void)
{
  if (needsSetSize == false) {
    return 0;
  }
  else {
    
    if (init == false) {
      id.sym = theMumpsSOE->matType;
      id.job=-1; 
      dmumps_c(&id);
      init = true;

      id.ICNTL(7) = icntl7;
      id.ICNTL(14) = icntl14;
      // -blr: block low-rank factorization (BLR), dropping tolerance blrEps
      if (blrEps > 0.0) {
        id.ICNTL(35) = 2;     // BLR in the factorization and the solve
        id.CNTL(7) = blrEps;
      }
    }
    
    int nnz = theMumpsSOE->nnz;
    int *rowA = theMumpsSOE->rowA;
    int *colA = theMumpsSOE->colA;
    
    // increment row and col A values by 1 for mumps fortran indexing
    for (int i = 0; i < nnz; i++) {
      rowA[i]++;
      colA[i]++;
    }
    
    // analyze the matrix
    id.n = theMumpsSOE->size;
    id.nz = theMumpsSOE->nnz;
    id.irn = theMumpsSOE->rowA;
    id.jcn = theMumpsSOE->colA;
    id.a = theMumpsSOE->A;
    id.rhs = theMumpsSOE->X;
    
    // No outputs 
    id.ICNTL(1) = -1; id.ICNTL(2) = -1; id.ICNTL(3) = -1; id.ICNTL(4) = 0;

    // Call the MUMPS package to factor & solve the system
    id.job = 1;
    dmumps_c(&id);

    // decrement row and col A values by 1 to return to C++ indexing
    for (int i = 0; i < nnz; i++) {
      rowA[i]--;
      colA[i]--;
    }

    // INFOG(1) < 0 is an error, > 0 only a warning
    int info = id.infog[0];
    if (info < 0) {
      opserr << "WARNING MumpsSolver::setSize(void)- ";
      opserr << " Error " << info << " returned in analysis dmumps()\n";
      return info;
    }
    info = 0;
    
    needsSetSize = false;
    
    return info;
  }
}

int 
MumpsSolver::solveAfterInitialization(void)
{
  int nnz = theMumpsSOE->nnz;
  int n = theMumpsSOE->size;
  int *rowA = theMumpsSOE->rowA;
  int *colA = theMumpsSOE->colA;

  double *X = theMumpsSOE->X;
  double *B = theMumpsSOE->B;

  // increment row and col A values by 1 for mumps fortran indexing
  for (int i=0; i<nnz; i++) {
    rowA[i]++;
    colA[i]++;
    //    opserr << rowA[i] << " " << colA[i] << " " << theMumpsSOE->A[i] << endln;
  }
  
  for (int i=0; i<n; i++)
    X[i] = B[i];

  int info = 0;
  if (theMumpsSOE->factored == false) {

    // factor the matrix
    id.n   = theMumpsSOE->size; 
    id.nz  = theMumpsSOE->nnz; 
    id.irn = theMumpsSOE->rowA;
    id.jcn = theMumpsSOE->colA;
    id.a   = theMumpsSOE->A; 
    id.rhs = theMumpsSOE->X;

    // No outputs 
    id.ICNTL(1)=-1; id.ICNTL(2)=-1; id.ICNTL(3)=-1; id.ICNTL(4)=0;
    // Call the MUMPS package to factor & solve the system
    id.job = 5;
    dmumps_c(&id);

    // only a successful factorization may be reused by a later job 3
    theMumpsSOE->factored = (id.infog[0] >= 0);
  } else {
    // factor the matrix
    id.n   = theMumpsSOE->size; 
    id.nz  = theMumpsSOE->nnz; 
    id.irn = theMumpsSOE->rowA;
    id.jcn = theMumpsSOE->colA;
    id.a   = theMumpsSOE->A; 
    id.rhs = theMumpsSOE->X;

    // No outputs 
    id.ICNTL(1)=-1; id.ICNTL(2)=-1; id.ICNTL(3)=-1; id.ICNTL(4)=0;
    // Call the MUMPS package to factor & solve the system
    id.job = 3;
    dmumps_c(&id);
  }	


  
  // decrement row and col A values by 1 to return to C++ indexing (also on failure: a
  // later solve increments them again)
  for (int i=0; i<nnz; i++) {
    rowA[i]--;
    colA[i]--;
  }

  // INFOG(1) < 0 is an error, > 0 only a warning
  info = id.infog[0];
  if (info < 0) {	
    opserr << "WARNING MumpsSolver::solve(void)- ";
    opserr << " Error " << info << " returned in dmumps()\n";
	switch(info) {
	  case -5:
	  case -7:
		opserr << " out of memory allocation error\n";
		break;
	  case -6:  
		opserr << " cause: Matrix is Singular in Structure: check your model\n";
		break;
	  case -8:
	  case -9:
		opserr << "Work array too small; use -ICNTL14 option, the default is -ICNTL 20 make 20 larger\n";
		break;
	  case -10:  
		opserr << " cause: Matrix is Singular Numerically\n";
		break;
	  default:
		break;
	}
    return info;
  }

  return 0;
}

int
MumpsSolver::solve(void)
{
	int initializationResult = initializeMumps();

	if (initializationResult == 0)
		return solveAfterInitialization();
	else
		return initializationResult;
}

int 
MumpsSOE::setMumpsSolver(MumpsSolver &newSolver)
{
  return this->setSolver(newSolver);
}


int
MumpsSolver::setSize()
{
	needsSetSize = true;
	return 0;
}

int
MumpsSolver::sendSelf(int cTag, Channel &theChannel)
{
  // nothing to do
  return 0;
}

int
MumpsSolver::recvSelf(int ctag,
		      Channel &theChannel, 
		      FEM_ObjectBroker &theBroker)
{
  // nothing to do
  return 0;
}

int 
MumpsSolver::setLinearSOE(MumpsSOE &theSOE)
{
  theMumpsSOE = &theSOE;
  return 0;
}













