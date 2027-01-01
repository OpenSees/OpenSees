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
                                                                        
// $Revision: 1.5 $
// $Date: 2008-04-14 21:20:09 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/uniaxial/Concrete04.h,v $
                                                                        
                                                                        
#ifndef Concrete04_h
#define Concrete04_h

// File: Concrete04.h
//
// Written: N.Mitra (nmitra@u.washington.edu)
// Created: 09/04
// Revision: A
//
// Description: This file contains the class definition for 
// Concrete04.h 
//   - No tension 
//   - Linear unloading/reloading
//
// What: "@(#) Concrete04.h, revA"
// Revision: 1. Adding in Exponential tension part (05-16-05)
// Revision: 2. Optional cyclic rules of Martinez-Rueda and Elnashai (12/2026):
//   '-cyclic MartinezRueda', see Concrete04.cpp for the equations. Without the
//   option the response is that of the original material.
//   By Marin Grubišić (University of Osijek, GRIT Engineering, Osijek, Croatia;
//   marin.grubisic@gfos.hr)

#include <UniaxialMaterial.h>

class Concrete04 : public UniaxialMaterial
{
 public:
//  Concrete04 (int tag, double fpc, double eco, double ecu, double Ec0, double fct);
  Concrete04 (int tag, double fpc, double eco, double ecu, double Ec0, double fct, double etu);  
  Concrete04 (int tag, double fpc, double eco, double ecu, double Ec0, double fct, double etu, double beta,
	      int cyclicRule = KarsanJirsa);
  Concrete04 (int tag, double fpc, double eco, double ecu, double Ec0);
  Concrete04 ();

  // Unloading and reloading rules
  enum {KarsanJirsa = 0, MartinezRueda = 1};
  // Rule from its name in the input, -1 if unknown
  static int getCyclicRule(const char *name);
  // 0 if the parameters are valid for the rule, otherwise prints why not and returns -1
  static int checkCyclicInput(int cyclicRule, double fpc, double eco, double ecu,
			      double Ec0, double fct, double etu, double beta);
  ~Concrete04();

  const char *getClassType(void) const {return "Concrete04";};
  
  int setTrialStrain(double strain, double strainRate = 0.0); 
  double getStrain(void);      
  double getStress(void);
  double getTangent(void);
  double getInitialTangent(void) {return Ec0;}
  
  int commitState(void);
  int revertToLastCommit(void);
  int revertToStart(void);        
  
  UniaxialMaterial *getCopy(void);
  
  int sendSelf(int commitTag, Channel &theChannel);  
  int recvSelf(int commitTag, Channel &theChannel, 
	       FEM_ObjectBroker &theBroker);    
  
  void Print(OPS_Stream &s, int flag =0);
  
  // LOWES: add function for use with variable hinge lnegth model
  int getMaterialType(void);
  // LOWES: end
  
 protected:
  
 private:
  /*** Material Properties ***/
  double fpc;    // Compressive strength
  double epsc0;  // Strain at compressive strength
  double epscu;  // Strain at crushing strength
  double Ec0;    // initial tangent
  double fct;   // Concrete tensile strength
  double etu;   // ultimate tensile strain              
  double beta;  // exponential curve parameter, residual stress (as a factor of ft)
  // at etu. 
  
  /*** CONVERGED History Variables ***/
  double CminStrain;   // Smallest previous concrete strain (compression)
  double CmaxStrain;  
  double CunloadSlope; // Unloading (reloading) slope from CminStrain
  double CendStrain;   // Strain at the end of unloading from CminStrain
  double CcompStrain;   // strain value at which the compression unloading intersects the   
  // zero stress value or the strain value at which tensile reloading starts.                                  
  double CUtenStress;      // tensile stress value at which unloading begins
  double CUtenSlope;      // unloading tensile slope value
  
  /*** CONVERGED State Variables ***/
  double Cstrain;
  double Cstress;   
  double Ctangent;	// Don't need Ctangent other than for revert and sendSelf/recvSelf
  // Storing it is better than recomputing it!!!
  
  double TminStrain;
  /*** TRIAL History Variables ***/      
  double TmaxStrain;
  double TunloadSlope;
  double TendStrain;
  double TcompStrain;
  double TUtenStress;
  double TUtenSlope;
  
  /*** TRIAL State Variables ***/
  double Tstrain;
  double Tstress;
  double Ttangent; // Not really a state variable, but declared here
  // for convenience
  
  void CompReload(void);
  void CompEnvelope(void);
  void setCompUnloadEnv(void);
  void TensReload(void);
  void TensEnvelope(void);
  void setTenUnload(void);

  /*** Cyclic rules of Martinez-Rueda and Elnashai (1997) ***/
  // Compressive strains and stresses are POSITIVE in this part.
  int cyclicRule;

  enum {Envelope = 0, Unloading = 1, Reloading = 2, Returning = 3, Tension = 4, Crushed = 5};
  struct CyclicState {
    int branch;     // branch of the current point
    double eun;     // largest compressive strain so far
    double epl;     // inelastic strain, for eun
    double fnew;    // stress of the reloading line at eun
    double ere;     // strain at which reloading returns to the envelope
    double e0, f0;  // point at which the current branch started
    double wmax;    // largest tensile strain so far, measured from epl
  };
  CyclicState Ccyc;  // committed
  CyclicState Tcyc;  // trial

  // Constants of the rules, from the material properties
  double popR, eps35, epl35, epsFocal, sigFocal;

  void setCyclicConstants(void);
  static void resetCyclicState(CyclicState &state);
  double popovics(double e, double scale, double &tangent) const;
  double focalStrain(double eun) const;
  double manderPlasticStrain(double eun) const;
  double plasticStrain(double eun) const;
  void cyclicTrial(double e);
  void cyclicEnvelope(double e);
  void cyclicTension(double e);
  void cyclicUnload(double e);
  void cyclicReload(double e);
};


#endif
