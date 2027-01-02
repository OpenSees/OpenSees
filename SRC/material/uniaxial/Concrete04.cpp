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
                                                                        
// $Revision: 1.6 $
// $Date: 2008-07-07 22:58:34 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/uniaxial/Concrete04.cpp,v $
                                                                        
// Written: N.Mitra (nmitra@u.washington.edu) 
// Created: 09/04
// Revision: A
//
// Description: This file contains the class implementation for 
// Concrete04 based on Popovics pre and post compression curve 
// for concrete. 
//
// What: "@(#) Concrete04.C, revA"
// Revision 1. Adding in exponential tensile envelope for concrete
// Dt. 05-16-05
// Revision 2. Optional cyclic rules of Martinez-Rueda and Elnashai, 12/2026
//   by Marin Grubišić (University of Osijek, GRIT Engineering, Osijek, Croatia;
//   marin.grubisic@gfos.hr)
//   - option -cyclic MartinezRueda; the original rules remain the default
//   - etu and beta are included in sendSelf and recvSelf
//   - a database of an older version can be restored if the material has no tension
//   - ft without etu and unknown arguments are errors


#include <Concrete04.h>
#include <Vector.h>
#include <Matrix.h>
#include <Channel.h>
#include <Information.h>
#include <math.h>
#include <string.h>
#include <float.h>
#include <elementAPI.h>

void* OPS_Concrete04()
{
    int numdata = OPS_GetNumRemainingInputArgs();
    if(numdata < 5) {
	opserr << "WARNING insufficient arguments\n";
	opserr << "Want: uniaxialMaterial Concrete04 tag? fpc? epsc0? epscu? Ec0?";
	opserr << " <ft? etu? <beta?> > <-cyclic KarsanJirsa|MartinezRueda>\n";
	return 0;
    }

    int tag;
    numdata = 1;
    if(OPS_GetIntInput(&numdata,&tag) < 0) {
	opserr << "WARNING invalid tag\n";
	return 0;
    }

    double data[4];
    numdata = 4;
    if(OPS_GetDoubleInput(&numdata,data) < 0) {
	opserr << "WARNING invalid double data\n";
	return 0;
    }

    // optional numbers: none, <ft etu> or <ft etu beta>
    double data2[3] = {0.0, 0.0, 0.0};
    int numOptional = 0;
    numdata = 1;
    while (numOptional < 3 && OPS_GetNumRemainingInputArgs() > 0) {
	int numRemaining = OPS_GetNumRemainingInputArgs();
	if (OPS_GetDoubleInput(&numdata,&data2[numOptional]) < 0) {
	    // not a number: Python has moved past the argument, Tcl has not
	    if (OPS_GetNumRemainingInputArgs() < numRemaining)
		OPS_ResetCurrentInputArg(-1);
	    break;
	}
	numOptional++;
    }

    int cyclicRule = Concrete04::KarsanJirsa;
    while (OPS_GetNumRemainingInputArgs() > 0) {
	const char* flag = OPS_GetString();
	if (flag == 0 || strcmp(flag,"-cyclic") != 0) {
	    opserr << "WARNING uniaxialMaterial Concrete04 " << tag << ": invalid optional argument";
	    if (flag != 0)
		opserr << " " << flag;
	    opserr << "\n";
	    return 0;
	}
	const char* rule = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : 0;
	cyclicRule = Concrete04::getCyclicRule(rule);
	if (cyclicRule < 0) {
	    opserr << "WARNING uniaxialMaterial Concrete04 " << tag
		   << ": -cyclic needs KarsanJirsa or MartinezRueda\n";
	    return 0;
	}
    }

    if (numOptional == 1) {
	opserr << "WARNING uniaxialMaterial Concrete04 " << tag << ": ft needs etu\n";
	return 0;
    }

    double beta = 0.0;
    if (numOptional == 2)
	beta = 0.1;
    else if (numOptional == 3)
	beta = data2[2];

    if (Concrete04::checkCyclicInput(cyclicRule,data[0],data[1],data[2],data[3],data2[0],data2[1],beta) < 0) {
	opserr << "uniaxialMaterial Concrete04 " << tag << "\n";
	return 0;
    }

    UniaxialMaterial* mat = 0;
    if (numOptional == 0 && cyclicRule == Concrete04::KarsanJirsa) {
	mat = new Concrete04(tag,data[0],data[1],data[2],data[3]);
    } else {
	mat = new Concrete04(tag,data[0],data[1],data[2],data[3],data2[0],data2[1],beta,cyclicRule);
    }

    return mat;
}

Concrete04::Concrete04
(int tag, double FPC, double EPSC0, double EPSCU, double EC0, double FCT, double ETU)
  :UniaxialMaterial(tag, MAT_TAG_Concrete04),
   fpc(FPC), epsc0(EPSC0), epscu(EPSCU), Ec0(EC0), fct(FCT), etu(ETU), beta(0.1),
   CminStrain(0.0), CendStrain(0.0), CcompStrain(0.0), CUtenStress(FCT),
   Cstrain(0.0), Cstress(0.0), CmaxStrain(0.0), cyclicRule(KarsanJirsa)
{
  fpc = -fabs(fpc);
  epsc0 = -fabs(epsc0);
  epscu = -fabs(epscu);
	   
  // Make all concrete parameters negative
  if (fpc > 0.0 || epsc0 > 0.0 || epscu > 0.0) {
    opserr << "error: negative values required for concrete stress-strain model" << endln;
  }
  
  if (fct < 0.0) {
    fct = 0.0;
    opserr << "warning: fct less than 0.0 so the tensile response part is being set to 0" << endln;
  }
  
  Ctangent = Ec0;
  CunloadSlope = Ec0;
  CUtenSlope = Ec0;
  
  // Set trial values
  setCyclicConstants();
  resetCyclicState(Ccyc);
  this->revertToLastCommit();
}

Concrete04::Concrete04
(int tag, double FPC, double EPSC0, double EPSCU, double EC0, double FCT, double ETU, double BETA,
 int rule)
  :UniaxialMaterial(tag, MAT_TAG_Concrete04),
   fpc(FPC), epsc0(EPSC0), epscu(EPSCU), Ec0(EC0), fct(FCT), etu(ETU), beta(BETA),
   CminStrain(0.0), CendStrain(0.0), CcompStrain(0.0), CUtenStress(FCT),
   Cstrain(0.0), Cstress(0.0), CmaxStrain(0.0), cyclicRule(rule)
{
  fpc = -fabs(fpc);
  epsc0 = -fabs(epsc0);
  epscu = -fabs(epscu);
	   
  // Make all concrete parameters negative
  if (fpc > 0.0 || epsc0 > 0.0 || epscu > 0.0) {
    opserr << "error: negative values required for concrete stress-strain model" << endln;
  }
  
  if (fct < 0.0) {
    fct = 0.0;
    opserr << "warning: fct less than 0.0 so the tensile response part is being set to 0" << endln;
  }
  
  Ctangent = Ec0;
  CunloadSlope = Ec0;
  CUtenSlope = Ec0;
  
  // Set trial values
  setCyclicConstants();
  resetCyclicState(Ccyc);
  this->revertToLastCommit();
}


Concrete04::Concrete04
(int tag, double FPC, double EPSC0, double EPSCU, double EC0)
  :UniaxialMaterial(tag, MAT_TAG_Concrete04),
   fpc(FPC), epsc0(EPSC0), epscu(EPSCU), Ec0(EC0), fct(0.0), etu(0.0), beta(0.0),
   CminStrain(0.0), CendStrain(0.0), CcompStrain(0.0), CUtenStress(0.0),
   Cstrain(0.0), Cstress(0.0), CmaxStrain(0.0), cyclicRule(KarsanJirsa)
{
  fpc = -fabs(fpc);
  epsc0 = -fabs(epsc0);
  epscu = -fabs(epscu);
	   
  // Make all concrete parameters negative
  if (fpc > 0.0 || epsc0 > 0.0 || epscu > 0.0) {
    opserr << "error: negative values required for concrete stress-strain model" << endln;
  }
  
  Ctangent = Ec0;
  CunloadSlope = Ec0;
  CUtenSlope = 0.0;
  
  // Set trial values
  setCyclicConstants();
  resetCyclicState(Ccyc);
  this->revertToLastCommit();
  
}

Concrete04::Concrete04():UniaxialMaterial(0, MAT_TAG_Concrete04),
			 fpc(0.0), epsc0(0.0), epscu(0.0), Ec0(0.0), fct(0.0), etu(0.0), beta(0.0),
			 CminStrain(0.0), CunloadSlope(0.0), CendStrain(0.0), CcompStrain(0.0), CUtenStress(0.0),
			 CUtenSlope(0.0), Cstrain(0.0), Cstress(0.0), CmaxStrain(0.0), cyclicRule(KarsanJirsa)
{
  Ctangent = 0.0;
  // Set trial values
  setCyclicConstants();
  resetCyclicState(Ccyc);
  this->revertToLastCommit();
  
}

Concrete04::~Concrete04()
{
  // Does nothing
}

int Concrete04::setTrialStrain (double strain, double strainRate)
{
  if (cyclicRule == MartinezRueda) {
    cyclicTrial(strain);
    return 0;
  }

  /*// Reset trial history variables to last committed state*/
  TminStrain = CminStrain;   
  TmaxStrain = CmaxStrain;   
  TendStrain = CendStrain;   
  TunloadSlope = CunloadSlope;   
  TUtenSlope = CUtenSlope;
  Tstrain = Cstrain;   
  Tstress = Cstress;   
  Ttangent = Ctangent;

  /* // Set trial strain*/  
  if (fct == 0.0 && strain > 0.0) {    
    Tstrain = strain;
    Tstress = 0.0;    
    Ttangent = 0.0;    
    TUtenSlope = 0.0;    
    return 0;  
  }

  /*// Determine change in strain from last converged state*/  
  double dStrain = strain - Cstrain;

  if (fabs(dStrain) < DBL_EPSILON)       
    return 0;

  Tstrain = strain;  

  /*// Calculate the trial state given the change in strain  // determineTrialState (dStrain);*/
  TunloadSlope = CunloadSlope;  
  TUtenSlope = CUtenSlope;
  if (dStrain <= 0.0) {	  /*// Material can be either in Compression-Reloading	  // or Tension-Unloading state.*/
    if (Tstrain > 0.0) {         
      /*// Material is in Tension-Unloading State*/		  
      Ttangent = TUtenSlope;		  
      Tstress = Tstrain * TUtenSlope; 	  
    } else {
      /*// Material is in Compression-Reloading State*/      
      TminStrain = CminStrain;      
      TendStrain = CendStrain;      
      TunloadSlope = CunloadSlope;      
      CompReload();
    }
  } else {
    /*// Material can be either in Compression-Unloading	  // or Tension-Reloading State.*/
    if (Tstrain >= 0.0) {    /*// Material is in Tension-Reloading State*/      
      TmaxStrain = CmaxStrain;                  
      if (Tstrain < TmaxStrain) {        
	Tstress = Tstrain * CUtenSlope;        
	Ttangent = CUtenSlope;        
	TUtenSlope = CUtenSlope;      
      } else {        
	TmaxStrain = Tstrain;        
	TensEnvelope();        
	setTenUnload();      
      }        
    } else {
      if (Tstrain <= TendStrain) {          
	Ttangent = TunloadSlope;          
	Tstress = Ttangent * (Tstrain - TendStrain);        
      } else {          
	Tstress = 0.0;          
	Ttangent = 0.0;        
      }        
    }  
  }    
  return 0;
}

void Concrete04::CompReload()
{
  if (Tstrain <= TminStrain) {
    
    TminStrain = Tstrain;
    
    /*// Determine point on envelope*/
    CompEnvelope ();
    setCompUnloadEnv ();
    
  }
  else if (Tstrain < TendStrain) {
    Ttangent = TunloadSlope;
    Tstress = Ttangent*(Tstrain-TendStrain);
  }
  else if (Tstrain <= 0.0) {
    Tstress = 0.0;
    Ttangent = 0.0;
  }
}

void Concrete04::CompEnvelope()
{
  if (Tstrain >= epscu) {
    double Esec = fpc/epsc0;
    double r = 0.0;
    if (Esec >= Ec0) {
      r = 400.0;
    } else {
      r = Ec0/(Ec0-Esec);
    }
    double eta = Tstrain/epsc0;
    Tstress = fpc*eta*r/(r-1+pow(eta,r));
    Ttangent = fpc*r*(r-1)*(1-pow(eta,r))/(pow((r-1+pow(eta,r)),2)*epsc0);
  } else {
    Tstress = 0.0;
    Ttangent = 0.0;
  }
  
}

void Concrete04::setCompUnloadEnv()	{
  double tempStrain = TminStrain;
  
  if (tempStrain < epscu)
    tempStrain = epscu;
  
  double eta = tempStrain/epsc0;
  
  double ratio = 0.707*(eta-2.0) + 0.834; // unloading parameter as per Karsan-Jirsa
  
  if (eta < 2.0)
    ratio = 0.145*eta*eta + 0.13*eta;
  
  TendStrain = ratio*epsc0;
  
  double temp1 = TminStrain - TendStrain;
  
  double temp2 = Tstress/Ec0;
  
  if (temp1 > -DBL_EPSILON) {	// temp1 should always be negative
    TunloadSlope = Ec0;
  }
  else if (temp1 <= temp2) {
    TendStrain = TminStrain - temp1;
    TunloadSlope = Tstress/temp1;
  }
  else {
    TendStrain = TminStrain - temp2;
    TunloadSlope = Ec0;
  }
  
  
  if (Tstrain >= 0.0) {
    /*opserr << "actually made it in here" << endln;*/
    /*TunloadSlope = Ec0;*/
  }
  
}

void Concrete04::TensReload()
{  TensEnvelope();  setTenUnload();}

void Concrete04::TensEnvelope()
{  double ect = fct / Ec0;    
  if (Tstrain <= ect) {    
    Tstress = Tstrain * Ec0;    
    Ttangent = Ec0;
  } else if (Tstrain > etu) {    
    Tstress = 0.0;    
    Ttangent = 0.0;  
  } else {    
    Tstress = fct * pow(beta, (Tstrain - ect) / (etu - ect));    
    Ttangent = fct * pow(beta, (Tstrain - ect) / (etu - ect)) * log(beta) / (etu - ect);  
  }
}

void Concrete04::setTenUnload(){
  TUtenStress = Tstress;
  TUtenSlope = Tstress / Tstrain;
}
/*
 * Cyclic rules of Martinez-Rueda and Elnashai, option '-cyclic MartinezRueda'
 *
 * J.E. Martinez-Rueda and A.S. Elnashai, "Confined concrete model under cyclic
 * load", Materials and Structures 30 (1997) 139-147. The equation numbers below
 * are those of the paper. Compression is positive in this part.
 *
 * Envelope: Popovics, eq. (1), the same as in the original Concrete04, until epscu.
 *
 * Inelastic strain epl, from the envelope stress fun at the largest strain eun:
 *   eun <= e35         epl = eun - fun/Ec                                  (29)
 *   eun <= 2.5*ecc     epl = eun - (eun + ea)*fun/(fun + Ec*ea)       (8), (30)
 *   otherwise          epl = (|ff|*eun - |ef|*fun)/(|ff| + fun)            (31)
 *                      |ef| = fcr*eplcr/(Ec*(ecr - eplcr) - fcr)           (32)
 *                      |ff| = Ec*|ef|                                      (33)
 * Unloading: parabola from the point of reversal to (epl, 0), eq. (35)
 * Reloading: line to (eun, fnew), then line to (ere, envelope), eqs. (36) - (43)
 * Tension: starts at epl with the strength ft*(1 - epl/ecc), eqs. (25) - (28).
 *   A crack is permanent.
 *
 * Misprints of the paper that are corrected here:
 *   (30) the factor fun is missing, see (8)
 *   (31) printed as (fcr*eun - |ef|)/(fcr + fun)
 *   (32) printed with ecr*eplcr in place of ecr - eplcr
 *   (41) printed as Sr*eun, but Sr is a ratio to ecc
 *
 * Differences from the paper, which keep the response stable:
 *   1. The loss of strength (envelope - fnew) and the distance ere - eun are
 *      multiplied by ((eun - ero)/(eun - epl))^2, where ero is the strain at which
 *      reloading starts. After complete unloading that is the rule of the paper.
 *      Without it, reloading after a small unloading has a negative stiffness.
 *   2. epl does not drop where (29) changes to (30).
 *   3. epl uses the envelope stress also on the line from eun to ere.
 *   4. That line does not exceed the envelope.
 *   5. If etu > ft/Ec, the exponential softening of Concrete04 follows cracking.
 *      Otherwise the tensile stress drops to zero, as in the paper.
 */

int Concrete04::getCyclicRule(const char *name)
{
  if (name == 0)
    return -1;
  if (strcmp(name, "MartinezRueda") == 0 || strcmp(name, "MartinezRuedaElnashai") == 0)
    return MartinezRueda;
  if (strcmp(name, "KarsanJirsa") == 0)
    return KarsanJirsa;
  return -1;
}

int Concrete04::checkCyclicInput(int rule, double fc, double ec, double ecu,
				 double Ec, double ft, double et, double b)
{
  if (rule != MartinezRueda)
    return 0;

  fc = fabs(fc);
  ec = fabs(ec);
  ecu = fabs(ecu);

  // NaN and infinity do not pass this comparison
  const double input[7] = {fc, ec, ecu, Ec, ft, et, b};
  for (int i = 0; i < 7; i++) {
    if (!(fabs(input[i]) <= DBL_MAX)) {
      opserr << "WARNING Concrete04 -cyclic MartinezRueda: all values must be finite\n";
      return -1;
    }
  }
  if (!(fc > 0.0 && ec > 0.0 && ecu > 0.0)) {
    opserr << "WARNING Concrete04 -cyclic MartinezRueda: fpc, epsc0 and epscu must not be zero\n";
    return -1;
  }
  if (!(Ec*ec > fc*(1.0 + 1.0e-6))) {
    opserr << "WARNING Concrete04 -cyclic MartinezRueda: Ec0 must be larger than fpc/epsc0\n";
    return -1;
  }
  if (!(ft >= 0.0)) {
    opserr << "WARNING Concrete04 -cyclic MartinezRueda: ft must not be negative\n";
    return -1;
  }
  if (ft > 0.0 && et > ft/Ec && !(b > 0.0 && b <= 1.0)) {
    opserr << "WARNING Concrete04 -cyclic MartinezRueda: beta must be > 0 and <= 1\n";
    return -1;
  }
  return 0;
}

void Concrete04::resetCyclicState(CyclicState &s)
{
  s.branch = Envelope;
  s.eun = s.epl = s.fnew = s.ere = s.e0 = s.f0 = s.wmax = 0.0;
}

// Popovics curve with the peak (scale*epsc0, scale*fpc)
double Concrete04::popovics(double e, double scale, double &tangent) const
{
  const double ec = -scale*epsc0;
  const double fc = -scale*fpc;
  const double x = e/ec;
  const double xr = pow(x, popR);
  if (!(xr < 1.0e150)) {  // steep curve (Ec close to fpc/epsc0), avoid inf/inf
    tangent = 0.0;
    return 0.0;
  }
  const double d = popR - 1.0 + xr;
  tangent = fc/ec*popR*(popR - 1.0)*(1.0 - xr)/(d*d);
  return fc*x*popR/d;
}

void Concrete04::setCyclicConstants()
{
  popR = eps35 = epl35 = epsFocal = sigFocal = 0.0;
  if (cyclicRule != MartinezRueda)
    return;

  const double fc = -fpc;
  const double ec = -epsc0;
  popR = Ec0/(Ec0 - fc/ec);

  // strain at 0.35*fc on the ascending branch
  double lo = 0.0, hi = ec, k;
  for (int i = 0; i < 100; i++) {
    eps35 = 0.5*(lo + hi);
    if (popovics(eps35, 1.0, k) < 0.35*fc)
      lo = eps35;
    else
      hi = eps35;
  }
  epl35 = fmax(0.0, eps35 - popovics(eps35, 1.0, k)/Ec0);

  // focal point, eqs. (32) to (34); (8) is inserted in (32), which removes the division
  // by zero that occurs for a steep envelope with fcr = 0
  const double ecr = 2.5*ec;
  const double fcr = popovics(ecr, 1.0, k);
  const double eacr = focalStrain(ecr);
  epsFocal = manderPlasticStrain(ecr)*(fcr + Ec0*eacr)/(Ec0*ecr - fcr);
  sigFocal = Ec0*epsFocal;
}

// Strain ea, eqs. (9) and (10)
double Concrete04::focalStrain(double eun) const
{
  const double ec = -epsc0;
  return fmax(ec/(ec + eun), 0.09*eun/ec)*sqrt(eun*ec);
}

// Eq. (8)
double Concrete04::manderPlasticStrain(double eun) const
{
  double k;
  const double fun = popovics(eun, 1.0, k);
  const double ea = focalStrain(eun);
  return eun - (eun + ea)*fun/(fun + Ec0*ea);
}

double Concrete04::plasticStrain(double eun) const
{
  if (eun <= 0.0)
    return 0.0;
  double k;
  if (eun <= eps35)
    return fmax(0.0, eun - popovics(eun, 1.0, k)/Ec0);
  if (eun <= -2.5*epsc0)
    return fmax(epl35, manderPlasticStrain(eun));
  const double fun = popovics(eun, 1.0, k);
  return fmin(eun, (sigFocal*eun - epsFocal*fun)/(sigFocal + fun));
}

// The trial state depends only on the committed state and on the trial strain
void Concrete04::cyclicTrial(double strain)
{
  Tcyc = Ccyc;
  Tstrain = strain;

  if (Ccyc.branch == Crushed) {
    Tstress = 0.0;
    Ttangent = 0.0;
    return;
  }

  if (strain == Cstrain) {
    Tstress = Cstress;
    Ttangent = Ctangent;
    return;
  }

  const double e = -strain;
  if (e <= Ccyc.epl)
    cyclicTension(e);
  else if (e > -Cstrain)
    cyclicReload(e);
  else
    cyclicUnload(e);
}

void Concrete04::cyclicEnvelope(double e)
{
  Tcyc.eun = e;
  if (e > -epscu) {
    Tcyc.branch = Crushed;
    Tcyc.epl = Tcyc.ere = e;
    Tcyc.fnew = Tcyc.e0 = Tcyc.f0 = 0.0;
    Tstress = 0.0;
    Ttangent = 0.0;
    return;
  }
  const double f = popovics(e, 1.0, Ttangent);
  Tcyc.branch = Envelope;
  Tcyc.epl = plasticStrain(e);
  Tcyc.fnew = f;
  Tcyc.ere = e;
  Tcyc.e0 = e;
  Tcyc.f0 = f;
  Tstress = -f;
}

void Concrete04::cyclicTension(double e)
{
  Tcyc.branch = Tension;
  Tstress = 0.0;
  Ttangent = 0.0;

  const double w = Tcyc.epl - e;  // tensile strain, >= 0
  const bool newMaximum = w > Tcyc.wmax;
  if (newMaximum)
    Tcyc.wmax = w;

  const double reduction = 1.0 + Tcyc.epl/epsc0;  // eq. (25)
  if (fct <= 0.0 || reduction <= 0.0)
    return;

  const double et = fct/Ec0;
  if (Tcyc.wmax <= et) {
    Ttangent = reduction*Ec0;
    Tstress = Ttangent*w;
  } else if (Tcyc.wmax <= etu) {
    const double f = reduction*fct*pow(beta, (Tcyc.wmax - et)/(etu - et));
    if (newMaximum) {
      Tstress = f;
      Ttangent = f*log(beta)/(etu - et);
    } else {
      Ttangent = f/Tcyc.wmax;
      Tstress = Ttangent*w;
    }
  }
}

void Concrete04::cyclicUnload(double e)
{
  if (Ccyc.branch != Unloading) {
    Tcyc.branch = Unloading;
    Tcyc.e0 = -Cstrain;
    Tcyc.f0 = -Cstress;
  }
  const double length = Tcyc.e0 - Tcyc.epl;
  const double x = (e - Tcyc.epl)/length;
  Tstress = -Tcyc.f0*x*x;
  Ttangent = 2.0*Tcyc.f0*x/length;
}

void Concrete04::cyclicReload(double e)
{
  if (Ccyc.branch == Envelope) {
    cyclicEnvelope(e);
    return;
  }

  double k;
  if (Ccyc.branch == Unloading || Ccyc.branch == Tension) {
    // a new reloading line starts at the committed point or at (epl, 0)
    if (Ccyc.branch == Tension) {
      Tcyc.e0 = Tcyc.epl;
      Tcyc.f0 = 0.0;
    } else {
      Tcyc.e0 = -Cstrain;
      Tcyc.f0 = -Cstress;
    }
    if (Tcyc.eun <= Tcyc.epl || Tcyc.e0 >= Tcyc.eun) {
      // no compression so far
      if (Tcyc.eun <= 0.0) {
	cyclicEnvelope(e);
	return;
      }
    } else {
      double depth = (Tcyc.eun - Tcyc.e0)/(Tcyc.eun - Tcyc.epl);
      depth = depth*depth;
      const double fun = popovics(Tcyc.eun, 1.0, k);
      const double fcp = popovics(Tcyc.eun, 0.9, k);                          // (36) - (39)
      const double eret = 0.5*(Tcyc.eun + 0.00273*(-epsc0) + 1.2651*Tcyc.eun);  // (40) - (43)
      Tcyc.fnew = fmin(Tcyc.fnew, fun - (fun - fcp)*depth);
      Tcyc.ere = fmax(Tcyc.ere, Tcyc.eun + (eret - Tcyc.eun)*depth);
    }
    Tcyc.branch = Reloading;
  }

  if (Tcyc.branch == Reloading) {
    if (e <= Tcyc.eun && Tcyc.eun > Tcyc.e0) {
      Ttangent = (Tcyc.fnew - Tcyc.f0)/(Tcyc.eun - Tcyc.e0);
      Tstress = -(Tcyc.f0 + Ttangent*(e - Tcyc.e0));
      return;
    }
    // beyond the largest strain: line from (eun, fnew) to the envelope at ere
    Tcyc.branch = Returning;
    Tcyc.e0 = Tcyc.eun;
    Tcyc.f0 = Tcyc.fnew;
  }

  if (e >= Tcyc.ere || e > -epscu) {
    cyclicEnvelope(e);
    return;
  }

  const double fre = popovics(Tcyc.ere, 1.0, k);
  double slope = (fre - Tcyc.f0)/(Tcyc.ere - Tcyc.e0);
  double f = Tcyc.f0 + slope*(e - Tcyc.e0);
  const double fenv = popovics(e, 1.0, k);
  if (f > fenv) {
    f = fenv;
    slope = k;
  }
  Tcyc.eun = e;
  Tcyc.epl = plasticStrain(e);
  Tcyc.fnew = f;
  Tstress = -f;
  Ttangent = slope;
}

double Concrete04::getStress ()
{     return Tstress;}

double Concrete04::getStrain (){   return Tstrain;}

double Concrete04::getTangent ()
{   return Ttangent;}

int Concrete04::commitState ()
{
  /*// History variables*/   
  CminStrain = TminStrain;   
  CmaxStrain = TmaxStrain;   
  CunloadSlope = TunloadSlope;   
  CendStrain = TendStrain;   
  CUtenSlope = TUtenSlope;
  CcompStrain = TcompStrain;
  CUtenStress = TUtenStress;
  CUtenSlope = TUtenSlope;
  
  /*// State variables*/   
  Cstrain = Tstrain;   
  Cstress = Tstress;   
  Ctangent = Ttangent;      
  Ccyc = Tcyc;
  return 0;
}

int Concrete04::revertToLastCommit ()
{
  /*// Reset trial history variables to last committed state*/
  TminStrain = CminStrain;   
  TmaxStrain = CmaxStrain;   
  TunloadSlope = CunloadSlope;   
  TendStrain = CendStrain;   
  TUtenSlope = CUtenSlope;
  TcompStrain = CcompStrain;
  TUtenStress = CUtenStress;
  TUtenSlope = CUtenSlope;
  
  /*// Recompute trial stress and tangent*/   
  Tstrain = Cstrain;   
  Tstress = Cstress;   
  Ttangent = Ctangent;
  Tcyc = Ccyc;
  return 0;
}

int Concrete04::revertToStart ()
{
  
  /*// History variables*/
  CminStrain = 0.0;   CmaxStrain = 0.0;   CunloadSlope = Ec0;   CendStrain = 0.0;   CUtenSlope = Ec0;
  /*// State variables*/
  Cstrain = 0.0;   Cstress = 0.0;   Ctangent = Ec0;
  resetCyclicState(Ccyc);
  /*// Reset trial variables and state*/   this->revertToLastCommit();      return 0;
}

UniaxialMaterial* Concrete04::getCopy ()
{
  Concrete04* theCopy = new Concrete04(this->getTag(),
				       fpc, epsc0, epscu, Ec0, fct, etu, beta, cyclicRule);
  
  /*// Converged history variables*/
  theCopy->CminStrain = CminStrain;   theCopy->CmaxStrain = CmaxStrain;   theCopy->CunloadSlope = CunloadSlope;   theCopy->CendStrain = CendStrain;   theCopy->CUtenSlope = CUtenSlope;
  
  /*// Converged state variables*/   theCopy->Cstrain = Cstrain;   theCopy->Cstress = Cstress;   theCopy->Ctangent = Ctangent;
  theCopy->Ccyc = Ccyc;

  // the trial state of the copy is the committed state
  theCopy->revertToLastCommit();
  
  return theCopy;
}

// Version of the data of sendSelf. A database finds a vector by its size, so a format with
// another size also needs an attempt to read the previous size in recvSelf.
static const int formatVersion = 1;
static const int formatSize = 28;
static const int legacySize = 16;  // until 12/2026: without etu, beta and the cyclic rules

int Concrete04::sendSelf (int commitTag, Channel& theChannel)
{   
  int res = 0;   

  static Vector data(formatSize);
  data(0) = this->getTag();
  
  /* Material properties*/   
  data(1) = fpc;   
  data(2) = epsc0;   
  data(3) = epscu;   
  data(4) = Ec0;   
  data(5) = fct;

  /*// History variables from last converged state*/
  data(6) = CminStrain;   
  data(7) = CmaxStrain;
  data(8) = CunloadSlope;   
  data(9) = CendStrain;   
  data(10) = CcompStrain;
  data(11) = CUtenStress;   
  data(12) = CUtenSlope;   

  
  /*// State variables from last converged state*/   
  data(13) = Cstrain;   
  data(14) = Cstress;   
  data(15) = Ctangent;   

  data(16) = etu;
  data(17) = beta;

  // Cyclic rules of Martinez-Rueda and Elnashai
  data(18) = cyclicRule;
  data(19) = Ccyc.branch;
  data(20) = Ccyc.eun;
  data(21) = Ccyc.epl;
  data(22) = Ccyc.fnew;
  data(23) = Ccyc.ere;
  data(24) = Ccyc.e0;
  data(25) = Ccyc.f0;
  data(26) = Ccyc.wmax;

  data(27) = formatVersion;
  /*// Data is only sent after convergence, so no trial variables   // need to be sent through data vector*/
  
  res = theChannel.sendVector(this->getDbTag(), commitTag, data);   
  if (res < 0)       
    opserr << "Concrete04::sendSelf() - failed to send data\n";
  return res;
}

int Concrete04::recvSelf (int commitTag, Channel& theChannel,
			  FEM_ObjectBroker& theBroker)
{
  int res = 0;
  Vector data(formatSize);
  res = theChannel.recvVector(this->getDbTag(), commitTag, data);

  if (res < 0 && theChannel.isDatastore() == 1) {
    // Database of an older version: 16 values, original rules
    Vector legacy(legacySize);
    res = theChannel.recvVector(this->getDbTag(), commitTag, legacy);
    if (res == 0 && legacy(5) > 0.0) {
      opserr << "Concrete04::recvSelf() - material " << int(legacy(0))
	     << " was saved by an older version of OpenSees, which did not save etu and beta."
	     << " It has tension (ft = " << legacy(5) << "), so it cannot be restored\n";
      this->setTag(0);
      return -1;
    }
    if (res == 0) {
      static bool first = true;
      if (first)
	opserr << "Concrete04::recvSelf() - the database was saved by an older version of OpenSees;"
	       << " materials without tension are restored with the original rules, and the"
	       << " FileDatastore::recvVector() messages for them can be ignored\n";
      first = false;

      CyclicState state;
      resetCyclicState(state);
      data.Zero();
      for (int i = 0; i < legacySize; i++)
	data(i) = legacy(i);
      data(18) = KarsanJirsa;
      data(19) = state.branch;
      data(27) = formatVersion;
    }
  }
  
  if (res < 0) {
    opserr << "Concrete04::recvSelf() - failed to receive data\n";
    this->setTag(0);      
  }
  else if (int(data(27)) != formatVersion) {
    opserr << "Concrete04::recvSelf() - unknown version of the saved data: " << data(27) << "\n";
    this->setTag(0);
    res = -1;
  }
  else {
    this->setTag(int(data(0)));
    
    /*// Material properties */
    fpc = data(1);
    epsc0 = data(2);
    epscu = data(3);
    Ec0 = data(4);
    fct = data(5);
    
    /*// History variables from last converged state*/
    CminStrain = data(6);      
    CmaxStrain = data(7); 
    CunloadSlope = data(8);      
    CendStrain = data(9);      
    CcompStrain = data(10);      
    CUtenStress = data(11);      
    CUtenSlope = data(12);      

    
    /*// State variables from last converged state*/      
    Cstrain = data(13);      
    Cstress = data(14);      
    Ctangent = data(15);

    etu = data(16);
    beta = data(17);

    // Cyclic rules of Martinez-Rueda and Elnashai
    cyclicRule = int(data(18));
    Ccyc.branch = int(data(19));
    Ccyc.eun = data(20);
    Ccyc.epl = data(21);
    Ccyc.fnew = data(22);
    Ccyc.ere = data(23);
    Ccyc.e0 = data(24);
    Ccyc.f0 = data(25);
    Ccyc.wmax = data(26);
    setCyclicConstants();
    
    /*// Set trial state variables*/      
    this->revertToLastCommit();
  }
  
  return res;
}

void Concrete04::Print (OPS_Stream& s, int flag)
{
	if (flag == OPS_PRINT_PRINTMODEL_MATERIAL) {
		s << "Concrete04, tag: " << this->getTag() << endln;
		s << "  fpc: " << fpc << endln;
		s << "  epsc0: " << epsc0 << endln;
		s << "  fct: " << fct << endln;
		s << "  epscu: " << epscu << endln;
		s << "  Ec0:  " << Ec0 << endln;
		s << "  etu:  " << etu << endln;
		s << "  beta: " << beta << endln;
		if (cyclicRule == MartinezRueda)
			s << "  cyclic: MartinezRueda" << endln;
	}

	if (flag == OPS_PRINT_PRINTMODEL_JSON) {
		s << "\t\t\t{";
		s << "\"name\": \"" << this->getTag() << "\", ";
		s << "\"type\": \"Concrete04\", ";
		s << "\"Ec\": " << Ec0 << ", ";
		s << "\"fc\": " << fpc << ", ";
		s << "\"epsc\": " << epsc0 << ", ";
		s << "\"ft\": " << fct << ", ";
		s << "\"epstu\": " << etu << ", ";
		s << "\"epscu\": " << epscu << ", ";
		s << "\"beta\": " << beta;
		if (cyclicRule == MartinezRueda)
			s << ", \"cyclic\": \"MartinezRueda\"";
		s << "}";
	}
}

/*// LOWES: add functions for variable hinge-length model*/
int
Concrete04::getMaterialType()
{
	return 0;
}
/*// LOWES: end*/
