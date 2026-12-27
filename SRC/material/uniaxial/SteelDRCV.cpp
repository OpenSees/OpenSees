/********************************************************************************
(C) Copyright 1999-2026, The Regents of the University of California
(C) Copyright 2026, Juan Fernando Velásquez Bedoya
All Rights Reserved.

Redistribution and use in source and binary forms, with or without modification,
are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list
of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this
list of conditions and the following disclaimer in the documentation and/or other
materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED.
IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT,
INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE
OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED
OF THE POSSIBILITY OF SUCH DAMAGE.
******************************************************************************* */
/* ********************************************************************
** Code developed at UC San Diego
**
** Programmed by: Rodrigo Carreno (rpcarren@ucsd.edu)
** Supervisor: Jose Restrepo (jrestrepo@ucsd.edu)
**
** ********************************************************************/
// Written by: Rodrigo Carreño
// Created	 : February 2017

// Description: Definition of Dodd-Restrepo Steel model including post
// necking behavior and alternative computations of the Bauschinger curve

/* Modification by: Juan Fernando Velásquez Bedoya (jfvelasq@unal.edu.co)
** Date       : April 2026
** Description: Extension of Dodd-Restrepo-Carreño Steel model (SteelDRC)
**              to include strain-rate effects (SteelDRCV) using
**              Voigt-type formulation with parameters kf and np_visc,
**              and quadrant-dependent pinching for bond-slip stiffness
**              degradation governed by lambda and np.
**
** FIXES (May 2026):
**   - Hermite C1 smoothing at yield point (elastic->plateau)
**   - Hermite C1 smoothing at hardening onset (plateau->hardening)
**   - Complete tangent for pinching (product rule)
**   - NaN/Inf protection in all critical functions
**   - Division by zero protection in bausch1, nurbs, bauschBezierCubic
**   - Global NaN/Inf clamping in setTrialStrain
**
** FIXES (July 2026):
**   - setTrialStrain: el pinching se evalua SOLO con estado comprometido
**     (fQ, ventana e0/e1, factores congelados bf[]); se elimino la
**     reclasificacion de cuadrante y el recalculo de la ventana con la
**     secante de prueba, que hacian sigma(eps) discontinua entre
**     iteraciones del elemento (fallo de compatibilidad en
**     forceBeamColumn con lambda != 0)
**   - Se elimino el indexado bf[M] por direccion instantanea del
**     incremento (inconsistente con el indexado por lado de ciclo de
**     commitState y biestable durante las iteraciones de Newton)
**   - betaF1: piso suave bf1 = 0.10 + 0.90*sin^np(q) con derivada
**     continua (antes piso duro con derivada discontinua)
**   - Nuevo estado trialStressMech/commitStressMech: la maquina de
**     pinching clasifica cuadrantes e interpola el cruce por cero con
**     el esfuerzo mecanico en ambos extremos (antes mezclaba esfuerzo
**     con y sin pinching, dando ventanas distintas en trial y commit)
**   - commitState: se actualiza Ca (antes quedaba fijo en el valor
**     inicial y el desempate direccional de Cuadrante() era erroneo)
** ********************************************************************/

#include <elementAPI.h>
#include "SteelDRCV.h"

#include <Vector.h>
#include <Matrix.h>
#include <Channel.h>
#include <cmath>
#include <float.h>
#include <limits>

// Paso de tiempo del integrador (OPS_Globals / G3Globals). Lo fija el comando
// "analyze N dt" en analisis TRANSIENT (ops_Dt = dt) y queda en 0.0 en analisis
// ESTATICO (el comando "analyze N" no lo toca). Se usa para reconstruir la
// velocidad de deformacion del amortiguador viscoso (kf*|deps/dt|^np_visc):
// activo solo en dinamico, nulo en cuasi-estatico.
extern double ops_Dt;

// ===================================================================================
// Warnings for when a safeguard cap or fallback changes the computed response.
// Each one is reported only the first time it is hit (these functions are called
// for every fiber at every iteration), so the output is not flooded.
// ===================================================================================
enum SteelDRCV_Cap {
	SteelDRCV_CapBetaDeriv = 0,  // pinching derivative dbeta/deps clamped
	SteelDRCV_CapBetaMin,        // pinching factor beta raised to its floor
	SteelDRCV_CapStressNaN,      // NaN/Inf stress replaced by committed stress
	SteelDRCV_CapTangentNaN,     // NaN/Inf/huge tangent replaced
	SteelDRCV_CapTangentMax,     // tangent clamped to +/-(20E + |tangVisc|)
	SteelDRCV_NumCaps
};

static bool SteelDRCV_capWarned[SteelDRCV_NumCaps] = { false, false, false, false, false };

static void SteelDRCV_capWarning(int cap, int tag, double strain,
                                 const char *what, double before, double after)
{
	if (SteelDRCV_capWarned[cap])
		return;
	SteelDRCV_capWarned[cap] = true;
	opserr << "WARNING SteelDRCV";
	if (tag >= 0)
		opserr << " (tag " << tag << ", strain " << strain << ")";
	opserr << ": " << what << " " << before << " limited to " << after
	       << " - further occurrences will not be reported\n";
}

// ===================================================================================
// DECLARACIONES DE FUNCIONES
// ===================================================================================

void Cuadrante(double d, double f, double d2, double f2,
               std::string &Q, std::string &C, const std::string &Cprev);

void betaF1(double es2, double e0, double e1, double np,
            double &bf1, double &bfc);

// ===================================================================================

void *
OPS_SteelDRCV()
{
	UniaxialMaterial *theMaterial = 0;

	int numdata = OPS_GetNumRemainingInputArgs();
	if (numdata < 6) {
		opserr << "WARNING insufficient arguments\n";
		opserr << "uniaxialMaterial SteelDRCV ";
		opserr << "tag? Es? fy? eu? fu? esh?";
		opserr << "<-P?><-shPoint?><-omegaFac?><-bausch?><-stiffness?><-EuAsy?>\n";
		return 0;
	}
	int tag;
	numdata = 1;
	if (OPS_GetIntInput(&numdata, &tag) < 0) {
		opserr << "WARNING invalid tag\n";
		return 0;
	}
	double data[5];
	numdata = 5;
	if (OPS_GetDoubleInput(&numdata, data) < 0) {
		opserr << "WARNING invalid double data\n";
		return 0;
	}
	double Psh = 3.0;
	double efract = -1;
	double omegaFac = 1.0;
	int bauschType = 1;
	int stiffopt = 0;
	double temp[2] = { 0.0,0.0 };
	double temp1[2] = { 125.0,0.75 };
	double Dfu = 1.0;
	double lambda = 1.5;
	double np = 2.0;
	double EuAsy = 0.80;

	while (OPS_GetNumRemainingInputArgs() > 0) {
		const char * type = OPS_GetString();
		if (strcmp(type, "-Psh") == 0 || strcmp(type, "-psh") == 0 || strcmp(type, "-PSh") == 0 || strcmp(type, "-PSH") == 0) {
			numdata = 1;
			if (OPS_GetDoubleInput(&numdata, &Psh) < 0) {
				opserr << "WARNING invalid double data for -Psh\n";
				return 0;
			}
		}
		else if (strcmp(type, "-shPoint") == 0 || strcmp(type, "-SHpoint") == 0 || strcmp(type, "-shpoint") == 0) {
			numdata = 2;
			if (OPS_GetDoubleInput(&numdata, temp) < 0) {
				opserr << "WARNING invalid double input for -shPoint\n";
				return 0;
			}
		}
		else if (strcmp(type, "-omegaFactor") == 0 || strcmp(type,"-omegaFac") == 0 || strcmp(type, "-OmegaFactor") == 0 || strcmp(type, "-omegafactor") == 0 || strcmp(type, "-OmegaFac") == 0 || strcmp(type, "-omegafac") == 0) {
			numdata = 1;
			if (OPS_GetDoubleInput(&numdata, &omegaFac) < 0) {
				opserr << "WARNING invalid double data for -omegaFactor\n";
				return 0;
			}
		}
		else if (strcmp(type, "-fractStrain") == 0 || strcmp(type, "-FractStrain") == 0 || strcmp(type, "-fractstrain") == 0) {
			numdata = 1;
			if (OPS_GetDoubleInput(&numdata, &efract) < 0) {
				opserr << "WARNING invalid double data for -fractStrain\n";
				return 0;
			}
		}
		else if (strcmp(type, "-bausch") == 0 || strcmp(type, "-Bausch") == 0) {
			numdata = 1;
			if (OPS_GetIntInput(&numdata, &bauschType) < 0) {
				opserr << "WARNING invalid int data for -bausch\n";
				return 0;
			}
		}
		else if (strcmp(type, "-stiffOutput")== 0 || strcmp(type, "-StiffOutput") == 0 || strcmp(type, "-stiffoutput") == 0) {
			numdata = 1;
			if (OPS_GetIntInput(&numdata, &stiffopt) < 0) {
				opserr << "WARNING invalid int data for -stiffOutput\n";
				return 0;
			}
		}
		else if (strcmp(type, "-viscousDamper") == 0 || strcmp(type, "-ViscousDamper") == 0 || strcmp(type, "-viscousdamper") == 0) {
			numdata = 2;
			if (OPS_GetDoubleInput(&numdata, temp1) < 0) {
				opserr << "WARNING invalid double data for -ViscousDamper\n";
				return 0;
			}
		}
		else if (strcmp(type, "-Dfu") == 0 || strcmp(type, "-dfu") == 0 || strcmp(type, "-DFu") == 0) {
			numdata = 1;
			if (OPS_GetDoubleInput(&numdata, &Dfu) < 0) {
				opserr << "WARNING invalid double data for -Dfu\n";
				return 0;
			}
		}
		else if (strcmp(type, "-lambda") == 0 || strcmp(type, "-Lambda") == 0) {
			numdata = 1;
			if (OPS_GetDoubleInput(&numdata, &lambda) < 0) {
				opserr << "WARNING invalid double data for -lambda\n";
				return 0;
			}
		}
		else if (strcmp(type, "-np") == 0 || strcmp(type, "-Np") == 0 || strcmp(type, "-NP") == 0) {
			numdata = 1;
			if (OPS_GetDoubleInput(&numdata, &np) < 0) {
				opserr << "WARNING invalid double data for -np\n";
				return 0;
			}
		}
		else if (strcmp(type, "-EuAsy") == 0 || strcmp(type, "-euAsy") == 0 || strcmp(type, "-euasy") == 0 || strcmp(type, "-EUASY") == 0) {
			numdata = 1;
			if (OPS_GetDoubleInput(&numdata, &EuAsy) < 0) {
				opserr << "WARNING invalid double data for -EuAsy\n";
				return 0;
			}
			if (EuAsy < 0.60 || EuAsy > 1.0) {
				opserr << "WARNING SteelDRCV: -EuAsy must be between 0.60 and 1.0, got " << EuAsy << "\n";
				return 0;
			}
		}
		else {
			opserr << "WARNING SteelDRCV: invalid material property \n";
			opserr << "Possible Optional Flags : ";
			opserr << "<-Psh?> <-shPoint> <-omegaFac?> <-fractStrain?> <-bausch?> <-stiffOutput?> <-ViscousDamper?> <-Dfu?> <-lambda?> <-np?> <-EuAsy?>\n";
			return 0;
		}
	}

	if (temp[0] != 0 && temp[1] != 0) {
		theMaterial = new SteelDRCV(tag, data[0], data[1], data[2], data[3], data[4],
			temp[0], temp[1], efract, omegaFac, bauschType, stiffopt,
			temp1[0], temp1[1], Dfu, lambda, np, EuAsy);
	}
	else {
		theMaterial = new SteelDRCV(tag, data[0], data[1], data[2], data[3], data[4],
			Psh, efract, omegaFac, bauschType, stiffopt,
			temp1[0], temp1[1], Dfu, lambda, np, EuAsy);
	}
	if (theMaterial == 0) {
		opserr << "WARNING could not create uniaxialMaterial of type SteelDRCV\n";
		return 0;
	}
	return theMaterial;
}

//xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx

SteelDRCV::SteelDRCV(int tag)
	:UniaxialMaterial(tag, MAT_TAG_SteelDRCV) {
	this->setDefaultParameters();
}

SteelDRCV::SteelDRCV()
	:UniaxialMaterial(0, MAT_TAG_SteelDRCV) {
	this->setDefaultParameters();
}

// Used by the default constructors (getCopy() and the FEM_ObjectBroker):
// gives every member a defined value. Backbone values are zero and the
// optional parameters take the same defaults as OPS_SteelDRCV; the actual
// values are then set by getCopy() or recvSelf().
void SteelDRCV::setDefaultParameters(void)
{
	E = 0.0;
	fyEng = 0.0;  eshEng = 0.0;  fuEng = 0.0;
	fyN = 0.0;  eyN = 0.0;  euN = 0.0;  fuN = 0.0;  eshN = 0.0;
	Psh = 3.0;
	eftN = -1.0;
	omegaF = 1.0;
	bauschFlag = 1;
	Etflag = 0;
	kf = 125.0;
	np_visc = 0.75;
	Dfu = 1.0;
	lambda = 1.5;
	np = 2.0;
	EuAsy = 0.80;

	this->revertToStart();
}

SteelDRCV::SteelDRCV(int tag, double Es, double fy, double eu, double fu, double esh,
    double esh1, double fsh1, double eft, double omegaFac, int bauschType,
    int stiffoption, double kf0, double np_visc0, double Dfu, double lambda0, double np0,
    double EuAsy0)
    : UniaxialMaterial(tag, MAT_TAG_SteelDRCV),
      E(Es), fyEng(fy), eshEng(esh), fuEng(fu), omegaF(omegaFac),
      bauschFlag(bauschType), Etflag(stiffoption), kf(kf0),
      np_visc(np_visc0), Dfu(Dfu), lambda(lambda0), np(np0), EuAsy(EuAsy0)
{	
	fQ = 10;
    Qa = "I";
    Ca = "Loading-T";

    bf1 = 1.0;
    bf2 = 1.0;
    bfc = 0.0;

    brb = 1.0;
    erb = 0.0;
    frb = 0.0;

    bra = 1.0;
    era = 0.0;
    fra = 0.0;

    e0 = 0.0;
    e1 = 0.0;
    ed = 0.0;

    bf[0] = 1.0;
    bf[1] = 1.0;

    bfd[0] = 0.0;
    bfd[1] = 0.0;

	CfQ  = 10;   CQa  = "I";   CCa  = "Loading-T";
	Cbf1 = 1.0;  Cbf2 = 1.0;  Cbfc = 0.0;
	Cbrb = 1.0;  Cerb = 0.0;  Cfrb = 0.0;
	Cbra = 1.0;  Cera = 0.0;  Cfra = 0.0;
	Ce0p = 0.0;  Ce1  = 0.0;  Ced  = 0.0;
	Cbf[0]  = 1.0;  Cbf[1]  = 1.0;
	Cbfd[0] = 0.0;  Cbfd[1] = 0.0;

	double aux0[3] = { fy / E, fy,0.0 };
	eng2natural(aux0, 2);
	eyN = aux0[0];
	fyN = aux0[1];
	aux0[0] = eu;
	aux0[1] = fu;
	eng2natural(aux0, 2);
	euN = aux0[0];
	fuN = aux0[1];
	aux0[0] = esh;
	eng2natural(aux0);
	eshN = aux0[0];
	aux0[0] = esh1;
	aux0[1] = fsh1;
	eng2natural(aux0, 2);
	double fshN = fy*exp(eshN);
	double c1 = fshN + fuN*(euN - eshN) - fuN;
	Psh = log((aux0[1] + fuN*(euN - aux0[0]) - fuN) / c1) / log((euN - aux0[0]) / (euN - eshN));
	if (eft == -1) {
		eftN = -1;
	}
	else {
		aux0[0] = eft;
		eng2natural(aux0);
		eftN = aux0[0];
	}
	
	this->revertToStart();
}

SteelDRCV::SteelDRCV(int tag, double Es, double fy, double eu, double fu, double esh,
    double Psh0, double eft, double omegaFac, int bauschType, int stiffoption,
    double kf0, double np_visc0, double Dfu, double lambda0, double np0, double EuAsy0)
    : UniaxialMaterial(tag, MAT_TAG_SteelDRCV), E(Es), fyEng(fy), eshEng(esh), fuEng(fu),
      Psh(Psh0), omegaF(omegaFac), bauschFlag(bauschType), Etflag(stiffoption),
      kf(kf0), np_visc(np_visc0), Dfu(Dfu), lambda(lambda0), np(np0), EuAsy(EuAsy0)
{
	fQ     = 10;
	Qa     = "I";
	Ca     = "Loading-T";
	bf1 = 1.0;  bf2 = 1.0;  bfc = 0.0;
	brb = 1.0;  erb = 0.0;  frb = 0.0;
	bra = 1.0;  era = 0.0;  fra = 0.0;
	e0 = 0.0;   e1 = 0.0;   ed = 0.0;
	bf[0] = 1.0;  bf[1] = 1.0;
	bfd[0] = 0.0; bfd[1] = 0.0;
	CfQ  = 10;   CQa  = "I";   CCa  = "Loading-T";
	Cbf1 = 1.0;  Cbf2 = 1.0;  Cbfc = 0.0;
	Cbrb = 1.0;  Cerb = 0.0;  Cfrb = 0.0;
	Cbra = 1.0;  Cera = 0.0;  Cfra = 0.0;
	Ce0p = 0.0;  Ce1  = 0.0;  Ced  = 0.0;
	Cbf[0]  = 1.0;  Cbf[1]  = 1.0;
	Cbfd[0] = 0.0;  Cbfd[1] = 0.0;
	double aux0[3] = { fy / E, fy, 0.0 };
	eng2natural(aux0, 2);
	eyN = aux0[0];
	fyN = aux0[1];
	aux0[0] = eu;
	aux0[1] = fu;
	eng2natural(aux0, 2);
	euN = aux0[0];
	fuN = aux0[1];
	aux0[0] = esh;
	eng2natural(aux0);
	eshN = aux0[0];
	aux0[0] = eft;
	if (eft == -1) {
		eftN = -1;
	}
	else {
		eng2natural(aux0);
		eftN = aux0[0];
	}
	this->revertToStart();
}

SteelDRCV::~SteelDRCV()
{
}

// ===================================================================================
// FUNCIÓN: Cuadrante
// ===================================================================================
void Cuadrante(double d, double f, double d2, double f2,
			   std::string &Q, std::string &C, const std::string &Cprev)
{
	double dd = d2 - d;
	double df = f2 - f;

	const double ddTol = 1e-9;
	bool ddSignificativo = std::fabs(dd) > ddTol;
	bool prevWasNeg = (Cprev == "Unloading-T" || Cprev == "Loading-C");
	bool ddNeg = ddSignificativo ? (dd < 0) : prevWasNeg;
	bool ddPos = ddSignificativo ? (dd > 0) : !prevWasNeg;
	bool dfNeg = df < 0;
	bool dfPos = df > 0;

	if (f2 >= 0 && d2 >= 0) {
		Q = "I";
		C = (ddNeg && dfNeg) ? "Unloading-T" : "Loading-T";
	}
	else if (f2 <= 0 && d2 >= 0) {
		Q = "II";
		C = (ddPos && dfPos) ? "Unloading-C" : "Loading-C";
	}
	else if (f2 <= 0 && d2 <= 0) {
		Q = "III";
		C = (ddPos && dfPos) ? "Unloading-C" : "Loading-C";
	}
	else if (f2 >= 0 && d2 <= 0) {
		Q = "IV";
		C = (ddNeg && dfNeg) ? "Unloading-T" : "Loading-T";
	}
}

// ===================================================================================
// FUNCIÓN: betaF1
// ===================================================================================
void betaF1(double es2, double e0, double e1, double np,
            double &bf1, double &bfc)
{
	const double PI = 3.14159265358979323846;

	const double windowTol = 1.0e-5;
	if (fabs(e1 - e0) < windowTol) {
		bf1 = 1.0;
		bfc = 0.0;
		return;
	}

	double q = 90.0 * (es2 - e0) / (e1 - e0);

	bool clamped = false;
	if (q < 0.0)  { q = 0.0;  clamped = true; }
	if (q > 90.0) { q = 90.0; clamped = true; }

    double qr = q * PI / 180.0;
	double s = std::sin(qr);
    double c = std::cos(qr);

	// Piso SUAVE: bf1 = piso + (1-piso)*sin^np(q). Vale exactamente el piso
	// en el cruce por cero (q=0) y 1.0 al cerrar la ventana (q=90), con
	// derivada continua en todo el rango (el piso duro anterior introducia
	// una discontinuidad de derivada donde sin^np cruzaba 0.10)
	const double bf1_floor = 0.10;
	double sn = std::pow(s, np);
	bf1 = bf1_floor + (1.0 - bf1_floor) * sn;

	if (clamped) {
		// Fuera de la ventana el factor es constante (0.10 o 1.0)
		bfc = 0.0;
		return;
	}

	double bfc_raw = (1.0 - bf1_floor) * np * std::pow(s, np - 1.0) * c * (PI / 2.0) / (e1 - e0);

	const double bfc_max = 2000.0;
	bfc = std::max(std::min(bfc_raw, bfc_max), -bfc_max);
	if (bfc != bfc_raw)
		SteelDRCV_capWarning(SteelDRCV_CapBetaDeriv, -1, es2,
		                     "pinching derivative dbeta/deps", bfc_raw, bfc);
}

double betaF2(double brb, double, double, double)
{
	return std::max(brb, 0.10);
}

// ===================================================================================

int SteelDRCV::setTrialStrain(double strain, double strainRate)
{
	revertToLastCommit();

	// Strain unchanged: the mechanical and pinching response stay at their
	// committed values, but the viscous overstress must still be recomputed for
	// the current strain rate (zero in transient analysis, where the rate comes
	// from the strain change; otherwise the rate passed in). Returning the
	// committed stress here would keep the overstress of the previous step.
	if (fabs(trialStrain - strain) < DBL_EPSILON) {
		trialStrainRate = (ops_Dt > 0.0) ? 0.0 : strainRate;
		return this->addViscousStress(trialStressRI, trialTangentRI);
	}

	trialStrain = strain;
	// Velocidad de deformacion para el amortiguador viscoso (Voigt: kf*|rate|^np_visc).
	// La seccion de fibra (FiberSection3d) llama setTrial(strain) SIN pasar el rate,
	// por lo que aqui llega strainRate = 0. Se reconstruye con el paso de tiempo REAL
	// del integrador (ops_Dt), por diferencia hacia atras sobre el estado comprometido:
	//   - ESTATICO (pushover):  ops_Dt = 0  -> rate = 0  -> viscoso APAGADO
	//                           (cuasi-estatico; NO afecta la calibracion estatica).
	//   - TRANSIENT (dinamico): ops_Dt = dt -> rate = (eps - eps_commit)/dt.
	// Si algun elemento SI entrega un rate != 0 con ops_Dt = 0, se respeta ese valor.
	if (ops_Dt > 0.0)
		trialStrainRate = (trialStrain - commitStrain) / ops_Dt;
	else
		trialStrainRate = strainRate;

	double aux[3] = { strain, 0.0, 0.0 };
	eng2natural(aux);
	Teps = aux[0];

	int S,K,M;
	if ((Teps - Ceps) > 0)
	{
		S = M = 1;
		K = 0;
	}
	else	{
		S = -1;
		K = 1;
		M = 0;
	}
	int Klmr;
	switch (Tlmr) {
		case 1:	Klmr = 0;
				break;
		case -1:Klmr = 1;
				break; 
		default: Klmr = -1;
				 break;
	}
	double Eun = E*(EuAsy + (1 - EuAsy) * 5.55 / (5.55 + 1000 * fabs(Te0max)));
	if ((Ceps - Ter)*(Teps - Ceps) < 0)
		State_Reversal(S,K,M,Klmr,Eun);

	State_Determination(S, K, M, Klmr, Eun);
	aux[1] = Tsig;
	aux[2] = Ttan;
	natural2eng(aux, 3);

	// ============================================================
	// PINCHING
	// La fase del ciclo (fQ), la ventana (e0,e1) y los factores
	// congelados bf[] provienen SOLO del estado comprometido: durante
	// las iteraciones del elemento, sigma(eps) es una funcion bien
	// definida de la deformacion de prueba (sin reclasificar cuadrante
	// ni recalcular la ventana con la secante de prueba, que hacia la
	// respuesta discontinua entre iteraciones). La clasificacion de
	// cuadrantes y la actualizacion de la ventana ocurren unicamente
	// en commitState().
	// ============================================================
	trialStressMech = aux[1];
	if (lambda > 0.0) {
		double sig_mech = aux[1];
		double tan_mech = aux[2];

		double bf_applied = 1.0;
		double bfd_applied = 0.0;

		if (fQ >= 0 && fQ <= 3 && sig_mech <= 0.0) {
			// Ciclo lado compresion (transicion I->II ya comprometida),
			// activo mientras el esfuerzo mecanico sea de compresion
			if (fQ <= 1) {
				betaF1(trialStrain, e0, e1, np, bf_applied, bfd_applied);
			}
			else {
				// Descarga/recarga dentro de la ventana: factor congelado
				// en la reversa (constante durante el paso -> sin termino
				// de derivada)
				bf_applied = bf[0];
				bfd_applied = 0.0;
			}
		}
		else if (fQ >= 4 && fQ <= 7 && sig_mech >= 0.0) {
			// Ciclo lado tension (transicion III->IV ya comprometida)
			if (fQ <= 5) {
				betaF1(trialStrain, e0, e1, np, bf_applied, bfd_applied);
			}
			else {
				bf_applied = bf[1];
				bfd_applied = 0.0;
			}
		}

		double bf_min = 0.10;
		if (bf_applied < bf_min) {
			SteelDRCV_capWarning(SteelDRCV_CapBetaMin, this->getTag(), trialStrain,
			                     "pinching factor beta", bf_applied, bf_min);
			bf_applied = bf_min;
			bfd_applied = 0.0;
		}

		aux[2] = tan_mech * bf_applied + sig_mech * bfd_applied;
		aux[1] = sig_mech * bf_applied;
	}

	// rate-independent stress and tangent (mechanical with pinching), kept so
	// the viscous term can be recomputed when the strain does not change
	trialStressRI  = aux[1];
	trialTangentRI = aux[2];

	return this->addViscousStress(aux[1], aux[2]);
}

// Adds the viscous overstress for trialStrainRate to the rate-independent
// stress and tangent, then applies the NaN/Inf and tangent safeguards.
int SteelDRCV::addViscousStress(double sigRI, double tanRI)
{
	// Add viscous damper contribution
	// Formulacion Voigt SUAVIZADA (C-infinito):
	//   sigma_v = kf * rate * (rate^2 + rate0^2)^((np_visc-1)/2)
	// El |rate|^np con np<1 tiene pico (tangente infinito) y salto de signo en
	// rate=0; eso hace fallar la determinacion de estado del elemento force-based
	// para k_rate grande. Esta version es suave en rate=0 (lineal ahi) y para
	// |rate|>>rate0 recupera kf*sign*|rate|^np (la ley original). El rate se
	// reconstruye como (eps-eps_commit)/ops_Dt (ver setTrialStrain), asi que el
	// tangente lleva el factor 1/ops_Dt. Activa solo en TRANSIENT (ops_Dt>0).
	double rate  = trialStrainRate;
	double rate0 = 1.0e-3;              // regularizacion en rate->0 (1/s)
	if (kf != 0.0 && ops_Dt > 0.0) {
		double r2   = rate*rate + rate0*rate0;
		double base = pow(r2, 0.5*(np_visc - 1.0));                            // (rate^2+rate0^2)^((np-1)/2)
		double sigV = kf * rate * base;
		double dSigV_dRate = kf * base * ((np_visc - 1.0)*rate*rate/r2 + 1.0); // kf*(r2)^((np-3)/2)*(np*rate^2+rate0^2)
		tangVisc     = dSigV_dRate * (1.0 / ops_Dt);   // ver nota en SteelDRCV.h
		trialStress  = sigRI + sigV;
		trialTangent = tanRI + tangVisc;
	} else {
		tangVisc     = 0.0;
		trialStress  = sigRI;
		trialTangent = tanRI;
	}

	// ============================================================
	// PROTECCIÓN CONTRA NaN E INFINITOS
	// ============================================================
	if (std::isnan(trialStress) || std::isinf(trialStress)) {
		SteelDRCV_capWarning(SteelDRCV_CapStressNaN, this->getTag(), trialStrain,
		                     "non-finite stress", trialStress, commitStress);
		trialStress = commitStress;
	}
	if (std::isnan(trialTangent) || std::isinf(trialTangent)) {
		SteelDRCV_capWarning(SteelDRCV_CapTangentNaN, this->getTag(), trialStrain,
		                     "non-finite tangent", trialTangent, commitTangent);
		trialTangent = commitTangent;
	}
	if (std::isnan(trialTangent) || std::isinf(trialTangent) ||
	    trialTangent > 1e12 || trialTangent < -1e12) {
		SteelDRCV_capWarning(SteelDRCV_CapTangentNaN, this->getTag(), trialStrain,
		                     "non-finite or huge tangent", trialTangent, E);
		trialTangent = E;
	}
	// Limitar la tangente a un rango físico razonable. El termino |tangVisc|
	// deja pasar el aporte viscoso, que legitimamente puede superar 20*E con
	// np_visc bajo; en estatico tangVisc = 0 y el limite vuelve a ser 20*E.
	double tanAbsMax = 20.0 * E + fabs(tangVisc);
	if (fabs(trialTangent) > tanAbsMax) {
		double tanCapped = (trialTangent > 0.0) ? tanAbsMax : -tanAbsMax;
		SteelDRCV_capWarning(SteelDRCV_CapTangentMax, this->getTag(), trialStrain,
		                     "tangent", trialTangent, tanCapped);
		trialTangent = tanCapped;
	}
	// ============================================================

	return 0;
}

double SteelDRCV::getStrain(void)
{
	return trialStrain;
}

double SteelDRCV::getStrainRate(void)
{
	return trialStrainRate;
}

double SteelDRCV::getStress(void)
{
	return trialStress;
}

double SteelDRCV::getInitialTangent(void) 
{ 
	return E; 
}

double SteelDRCV::getTangent(void)
{
	// Tope superior: E en estatico (tangVisc = 0, comportamiento IDENTICO al
	// original) y E + |tangVisc| en dinamico. Topar en E cuando el amortiguador
	// viscoso aporta varias veces E dejaba al elemento force-based con un
	// jacobiano que subestimaba la rigidez real ~18x, y divergia en el 1er paso.
	double Emax = E + fabs(tangVisc);
	switch (Etflag) {
		case 0:
			return fmin(fmax(0.005*E,trialTangent),Emax);
			break;
		case 1:
			if (fabs(trialStrain - Ter) <= DBL_EPSILON)
				return fmin(fmax(0.005*E,trialTangent),Emax);
			else
				return fmin(fmax(fmax(trialTangent, (trialStress - Tsr) / (trialStrain - Ter)), 0.005*E), Emax);
			break;
		case 2:
			return E;
			break;
		default:
			opserr << "WARNING SteelDRCV invalid output stiffness option, tangent stiffness used";
			return trialTangent;
			break;
	}
}

double SteelDRCV::getDampTangent(void)
{
	return tangVisc;
}

int SteelDRCV::commitState(void)
{
	// Para la maquina de pinching se usa el esfuerzo MECANICO (sin pinching
	// ni componente viscosa), la misma base con que setTrialStrain evalua
	// la ventana: asi el cruce por cero e0 es consistente entre trial y commit
	double es1 = commitStrain;
	double ss1 = commitStressMech;

	Ceps = Teps;
	Csig = Tsig;
	Ctan = Ttan;

	Clmr = Tlmr;
	Ce0[0] = Te0[0];
	Ce0[1] = Te0[1];
	Ce0max = Te0max;
	Cer = Ter;
	Csr = Tsr;
	CEr = TEr;
	Cea[0] = Tea[0];
	Cea[1] = Tea[1];
	Csa[0] = Tsa[0];
	Csa[1] = Tsa[1];
	Cerejoin[0] = Terejoin[0];
	Cerejoin[1] = Terejoin[1];
	Csrejoin[0] = Tsrejoin[0];
	Csrejoin[1] = Tsrejoin[1];
	CErejoin[0] = TErejoin[0];
	CErejoin[1] = TErejoin[1];

	CerejoinL[0] = TerejoinL[0];
	CerejoinL[1] = TerejoinL[1];
	CsrejoinL[0] = TsrejoinL[0];
	CsrejoinL[1] = TsrejoinL[1];
	CErejoinL[0] = TErejoinL[0];
	CErejoinL[1] = TErejoinL[1];

	Cerm[0] = Term[0];
	Cerm[1] = Term[1];
	Csrm[0] = Tsrm[0];
	Csrm[1] = Tsrm[1];
	CErm[0] = TErm[0];
	CErm[1] = TErm[1];
	Cfrm[0] = Tfrm[0];
	Cfrm[1] = Tfrm[1];
	Ceam[0] = Team[0];
	Ceam[1] = Team[1];
	Csam[0] = Tsam[0];
	Csam[1] = Tsam[1];
	Cfract = Tfract;
	CshOnset = TshOnset;

	commitStrain = trialStrain;
	commitStrainRate = trialStrainRate;
	commitTangent = trialTangent;
	commitStress = trialStress;
	commitStressMech = trialStressMech;
	commitStressRI   = trialStressRI;
	commitTangentRI  = trialTangentRI;

	// ===================================================================================
	// PINCHING state machine
	// ===================================================================================
	if (lambda > 0.0) {

		double es2 = trialStrain;
		double ss2 = trialStressMech;

		std::string Q, C;
		Cuadrante(es1, ss1, es2, ss2, Q, C, Ca);

		double e0_loc = 0.0;
		double ed_loc = 0.0;
		double e1_loc = 0.0;

		if (Qa == "I" && Q == "II") {
			fQ = 0;
			double denom_0 = ss2 - ss1;
			if (fabs(denom_0) < DBL_EPSILON) {
				e0_loc = es1;
			}
			else {
				e0_loc = es1 + (0.0 - ss1) * (es2 - es1) / denom_0;
			}
			ed_loc = lambda * std::abs(e0_loc);
			e1_loc = e0_loc - ed_loc;
			e0 = e0_loc;  e1 = e1_loc;  ed = ed_loc;
		}
		else if (Qa == "III" && Q == "IV") {
			fQ = 4;
			double denom_4 = ss2 - ss1;
			if (fabs(denom_4) < DBL_EPSILON) {
				e0_loc = es1;
			}
			else {
				e0_loc = es1 + (0.0 - ss1) * (es2 - es1) / denom_4;
			}
			ed_loc = lambda * std::abs(e0_loc);
			e1_loc = e0_loc + ed_loc;
			e0 = e0_loc;  e1 = e1_loc;  ed = ed_loc;
		}
		else {
			e0_loc = e0;  e1_loc = e1;  ed_loc = ed;
		}

		if (fQ == 0) {
			if (C == "Loading-C") {
				betaF1(es2, e0_loc, e1_loc, np, bf1, bfc);
				if (e1_loc > es2 || fabs(e1_loc - e0_loc) < 1.0e-5) { bf1 = 1.0; bfc = 0.0; }
				bf[0] = bf1;
				bfd[0] = bfc;
				fQ = 1;
			}
		}
		else if (fQ == 1) {
			if (C == "Loading-C") {
				betaF1(es2, e0_loc, e1_loc, np, bf1, bfc);
				if (e1_loc > es2) { bf1 = 1.0; bfc = 0.0; }
				bf[0] = bf1;
				bfd[0] = bfc;
			} else if (C == "Unloading-C") {
				brb = bf1;
				erb = es1;
				frb = ss1;
				bf2 = betaF2(brb, erb, frb, ss2);
				bf[0] = bf2;
				bfd[0] = 0.0;
				fQ = 2;
			}
		}
		else if (fQ == 2) {
			if (C == "Unloading-C") {
				bf2 = betaF2(brb, erb, frb, ss2);
				bf[0] = bf2;
				bfd[0] = 0.0;
			} else if (C == "Loading-C") {
				era = es1;  fra = ss1;  bra = bf2;
				bf2 = betaF2(brb, erb, frb, ss2);
				bf[0] = bf2;
				bfd[0] = 0.0;
				fQ = 3;
			} else if (C == "Loading-T") {
				fQ = 10;
			}
		}
		else if (fQ == 3) {
			if (C == "Unloading-C") {
				bf2 = betaF2(brb, erb, frb, ss2);
				bf[0] = bf2;
				bfd[0] = 0.0;
			} else if (C == "Loading-C") {
				if (es2 >= erb) {
					bf2 = betaF2(brb, erb, frb, ss2);
					bf[0] = bf2;
					bfd[0] = 0.0;
				} else {
					betaF1(es2, e0_loc, e1_loc, np, bf1, bfc);
					if (e1_loc > es2) { bf1 = 1.0; bfc = 0.0; }
					bf[0] = bf1;
					bfd[0] = bfc;
					fQ = 1;
				}
			} else if (C == "Loading-T") {
				fQ = 10;
			}
			else if (C == "Unloading-T") {
				fQ = 10;
			}
		}
		else if (fQ == 4) {
			if (C == "Loading-T") {
				betaF1(es2, e0_loc, e1_loc, np, bf1, bfc);
				if (e1_loc < es2 || fabs(e1_loc - e0_loc) < 1.0e-5) { bf1 = 1.0; bfc = 0.0; }
				bf[1] = bf1;
				bfd[1] = bfc;
				fQ = 5;
			}
		}
		else if (fQ == 5) {
			if (C == "Loading-T") {
				betaF1(es2, e0_loc, e1_loc, np, bf1, bfc);
				if (e1_loc < es2) { bf1 = 1.0; bfc = 0.0; }
				bf[1] = bf1;
				bfd[1] = bfc;
			} else if (C == "Unloading-T") {
				brb = bf1;
				erb = es1;
				frb = ss1;
				bf2 = betaF2(brb, erb, frb, ss2);
				bf[1] = bf2;
				bfd[1] = 0.0;
				fQ = 6;
			}
		}
		else if (fQ == 6) {
			if (C == "Unloading-T") {
				bf2 = betaF2(brb, erb, frb, ss2);
				bf[1] = bf2;
				bfd[1] = 0.0;
			} else if (C == "Loading-T") {
				era = es1;  fra = ss1;  bra = bf2;
				bf2 = betaF2(brb, erb, frb, ss2);
				bf[1] = bf2;
				bfd[1] = 0.0;
				fQ = 7;
			} else if (C == "Loading-C") {
				fQ = 10;
			}
		}
		else if (fQ == 7) {
			if (C == "Unloading-T") {
				bf2 = betaF2(brb, erb, frb, ss2);
				bf[1] = bf2;
				bfd[1] = 0.0;
			} else if (C == "Loading-T") {
				if (es2 <= erb) {
					bf2 = betaF2(brb, erb, frb, ss2);
					bf[1] = bf2;
					bfd[1] = 0.0;
				} else {
					betaF1(es2, e0_loc, e1_loc, np, bf1, bfc);
					if (e1_loc < es2) { bf1 = 1.0; bfc = 0.0; }
					bf[1] = bf1;
					bfd[1] = bfc;
					fQ = 5;
				}
			} else if (C == "Loading-C") {
				fQ = 10;
			}
		}

		Qa = Q;
		Ca = C;   // antes no se actualizaba y Cuadrante() desempataba siempre
		          // con el valor inicial "Loading-T"

		CfQ  = fQ;   CQa  = Qa;   CCa  = Ca;
		Cbf1 = bf1;  Cbf2 = bf2;  Cbfc = bfc;
		Cbrb = brb;  Cerb = erb;  Cfrb = frb;
		Cbra = bra;  Cera = era;  Cfra = fra;
		Ce0p = e0;   Ce1  = e1;   Ced  = ed;
		Cbf[0]  = bf[0];   Cbf[1]  = bf[1];
		Cbfd[0] = bfd[0];  Cbfd[1] = bfd[1];

	}

	return 0;
}

int SteelDRCV::revertToLastCommit(void)
{
	trialStrain = commitStrain;
	trialStrainRate = commitStrainRate;
	trialTangent = commitTangent;
	trialStress = commitStress;
	trialStressMech = commitStressMech;
	trialStressRI   = commitStressRI;
	trialTangentRI  = commitTangentRI;

	Teps = Ceps; 
	Tsig = Csig;
	Ttan = Ctan;

	Tlmr = Clmr;
	Te0[0] = Ce0[0];
	Te0[1] = Ce0[1];
	Te0max = Ce0max; 
	Ter = Cer;
	Tsr = Csr;    
	TEr = CEr;
	Tea[0] = Cea[0];
	Tea[1] = Cea[1];
	Tsa[0] = Csa[0];
	Tsa[1] = Csa[1];
	Terejoin[0] = Cerejoin[0]; 
	Terejoin[1] = Cerejoin[1];
	Tsrejoin[0] = Csrejoin[0];
	Tsrejoin[1] = Csrejoin[1];
	TErejoin[0] = CErejoin[0];
	TErejoin[1] = CErejoin[1];

	TerejoinL[0] = CerejoinL[0];
	TerejoinL[1] = CerejoinL[1];
	TsrejoinL[0] = CsrejoinL[0];
	TsrejoinL[1] = CsrejoinL[1];
	TErejoinL[0] = CErejoinL[0];
	TErejoinL[1] = CErejoinL[1];

	Term[0] = Cerm[0];
	Term[1] = Cerm[1];
	Tsrm[0] = Csrm[0];
	Tsrm[1] = Csrm[1];
	TErm[0] = CErm[0];
	TErm[1] = CErm[1];
	Tfrm[0] = Cfrm[0];
	Tfrm[1] = Cfrm[1];
	Team[0] = Ceam[0];
	Team[1] = Ceam[1];
	Tsam[0] = Csam[0];
	Tsam[1] = Csam[1];
	Tfract = Cfract;
	TshOnset = CshOnset;

	fQ   = CfQ;   Qa   = CQa;   Ca   = CCa;
	bf1  = Cbf1;  bf2  = Cbf2;  bfc  = Cbfc;
	brb  = Cbrb;  erb  = Cerb;  frb  = Cfrb;
	bra  = Cbra;  era  = Cera;  fra  = Cfra;
	e0   = Ce0p;  e1   = Ce1;   ed   = Ced;
	bf[0]  = Cbf[0];   bf[1]  = Cbf[1];
	bfd[0] = Cbfd[0];  bfd[1] = Cbfd[1];

	return 0;
}

int SteelDRCV::revertToStart(void)
{
	trialStrain = commitStrain = 0.0;
	trialStrainRate = commitStrainRate = 0.0;
	trialTangent = commitTangent = E;
	tangVisc = 0.0;
	trialStress = commitStress = 0.0;
	trialStressMech = commitStressMech = 0.0;
	trialStressRI = commitStressRI = 0.0;
	trialTangentRI = commitTangentRI = E;

	Teps = Ceps=0;
	Tsig = Csig=0;
	Ttan = Ctan=E;
	Tlmr = Clmr=0;
	Te0[0] = Ce0[0]=0;
	Te0[1] = Ce0[1]=0;

	Te0max = Ce0max=0;
	Ter = Cer=0;
	Tsr = Csr=0;
	TEr = CEr=0;
	Tea[0] = Cea[0]=0;
	Tea[1] = Cea[1]=0;
	Tsa[0] = Csa[0]=0;
	Tsa[1] = Csa[1]=0;
	Terejoin[0] = Cerejoin[0]=0;
	Terejoin[1] = Cerejoin[1]=0;
	Tsrejoin[0] = Csrejoin[0]=0;
	Tsrejoin[1] = Csrejoin[1]=0;
	TErejoin[0] = CErejoin[0]=0;
	TErejoin[1] = CErejoin[1]=0;

	TerejoinL[0] = CerejoinL[0] = euN;
	TerejoinL[1] = CerejoinL[1] = -euN;
	TsrejoinL[0] = CsrejoinL[0] = fuN;
	TsrejoinL[1] = CsrejoinL[1] = -fuN;
	TErejoinL[0] = CErejoinL[0] = fuN;
	TErejoinL[1] = CErejoinL[1] = fuN;

	Term[0] = Cerm[0]=0;
	Term[1] = Cerm[1]=0;
	Tsrm[0] = Csrm[0]=0;
	Tsrm[1] = Csrm[1]=0;
	TErm[0] = CErm[0]=0;
	TErm[1] = CErm[1]=0;
	Tfrm[0] = Cfrm[0]=0;
	Tfrm[1] = Cfrm[1]=0;
	Team[0] = Ceam[0]=0;
	Team[1] = Ceam[1]=0;
	Tsam[0] = Csam[0]=0;
	Tsam[1] = Csam[1]=0;
	Tfract = Cfract=0;
	TshOnset = CshOnset = 0;

	fQ  = 10;
	Qa  = "I";
	Ca  = "Loading-T";
	bf1 = 1.0;  bf2 = 1.0;  bfc = 0.0;
	brb = 1.0;  erb = 0.0;  frb = 0.0;
	bra = 1.0;  era = 0.0;  fra = 0.0;
	e0  = 0.0;  e1  = 0.0;  ed  = 0.0;
	bf[0]  = 1.0;  bf[1]  = 1.0;
	bfd[0] = 0.0;  bfd[1] = 0.0;
	p   = 0;
	CfQ  = 10;   CQa  = "I";   CCa  = "Loading-T";
	Cbf1 = 1.0;  Cbf2 = 1.0;  Cbfc = 0.0;
	Cbrb = 1.0;  Cerb = 0.0;  Cfrb = 0.0;
	Cbra = 1.0;  Cera = 0.0;  Cfra = 0.0;
	Ce0p = 0.0;  Ce1  = 0.0;  Ced  = 0.0;
	Cbf[0]  = 1.0;  Cbf[1]  = 1.0;
	Cbfd[0] = 0.0;  Cbfd[1] = 0.0;

	return 0;
}

UniaxialMaterial*SteelDRCV::getCopy(void)
{
	SteelDRCV *theCopy =  new SteelDRCV(this->getTag());

	theCopy->fyEng = fyEng;
	theCopy->fuEng = fuEng;
	theCopy->E = E;
	theCopy->omegaF = omegaF;
	theCopy->bauschFlag = bauschFlag;
	theCopy->Etflag = Etflag;
	theCopy->eyN = eyN;
	theCopy->fyN = fyN;
	theCopy->euN = euN;
	theCopy->fuN = fuN;
	theCopy->eshN = eshN;
	theCopy->Psh = Psh;
	theCopy->eftN = eftN;
	theCopy->eshEng  = eshEng;
	theCopy->kf      = kf;
	theCopy->np_visc = np_visc;
	theCopy->Dfu     = Dfu;
	theCopy->EuAsy   = EuAsy;
	theCopy->lambda  = lambda;
	theCopy->np      = np;
	theCopy->p       = p;
	theCopy->fQ      = fQ;
	theCopy->Qa      = Qa;
	theCopy->Ca      = Ca;
	theCopy->bf1     = bf1;
	theCopy->bf2     = bf2;
	theCopy->bfc     = bfc;
	theCopy->brb     = brb;
	theCopy->erb     = erb;
	theCopy->frb     = frb;
	theCopy->bra     = bra;
	theCopy->era     = era;
	theCopy->fra     = fra;
	theCopy->e0      = e0;
	theCopy->e1      = e1;
	theCopy->ed      = ed;
	theCopy->bf[0]   = bf[0];
	theCopy->bf[1]   = bf[1];
	theCopy->bfd[0]  = bfd[0];
	theCopy->bfd[1]  = bfd[1];
	theCopy->CfQ     = CfQ;
	theCopy->CQa     = CQa;
	theCopy->CCa     = CCa;
	theCopy->Cbf1    = Cbf1;
	theCopy->Cbf2    = Cbf2;
	theCopy->Cbfc    = Cbfc;
	theCopy->Cbrb    = Cbrb;
	theCopy->Cerb    = Cerb;
	theCopy->Cfrb    = Cfrb;
	theCopy->Cbra    = Cbra;
	theCopy->Cera    = Cera;
	theCopy->Cfra    = Cfra;
	theCopy->Ce0p    = Ce0p;
	theCopy->Ce1     = Ce1;
	theCopy->Ced     = Ced;
	theCopy->Cbf[0]  = Cbf[0];
	theCopy->Cbf[1]  = Cbf[1];
	theCopy->Cbfd[0] = Cbfd[0];
	theCopy->Cbfd[1] = Cbfd[1];

	theCopy->Teps = Teps;
	theCopy->Tsig = Tsig;
	theCopy->Ttan = Ttan;
	theCopy->Tlmr = Tlmr;
	theCopy->Te0[0] = Te0[0];
	theCopy->Te0[1] = Te0[1];
	theCopy->Te0max = Te0max;
	theCopy->Ter = Ter;
	theCopy->Tsr = Tsr;
	theCopy->TEr = TEr;
	theCopy->Tea[0] = Tea[0];
	theCopy->Tea[1] = Tea[1];
	theCopy->Tsa[0] = Tsa[0];
	theCopy->Tsa[1] = Tsa[1];
	theCopy->Terejoin[0] = Terejoin[0];
	theCopy->Terejoin[1] = Terejoin[1];
	theCopy->Tsrejoin[0] = Tsrejoin[0];
	theCopy->Tsrejoin[1] = Tsrejoin[1];
	theCopy->TErejoin[0] = TErejoin[0];
	theCopy->TErejoin[1] = TErejoin[1];

	theCopy->TerejoinL[0] = TerejoinL[0];
	theCopy->TerejoinL[1] = TerejoinL[1];
	theCopy->TsrejoinL[0] = TsrejoinL[0];
	theCopy->TsrejoinL[1] = TsrejoinL[1];
	theCopy->TErejoinL[0] = TErejoinL[0];
	theCopy->TErejoinL[1] = TErejoinL[1];

	theCopy->Term[0] = Term[0];
	theCopy->Term[1] = Term[1];
	theCopy->Tsrm[0] = Tsrm[0];
	theCopy->Tsrm[1] = Tsrm[1];
	theCopy->TErm[0] = TErm[0];
	theCopy->TErm[1] = TErm[1];
	theCopy->Tfrm[0] = Tfrm[0];
	theCopy->Tfrm[1] = Tfrm[1];
	theCopy->Team[0] = Team[0];
	theCopy->Team[1] = Team[1];
	theCopy->Tsam[0] = Tsam[0];
	theCopy->Tsam[1] = Tsam[1];
	theCopy->Tfract = Tfract;
	theCopy->TshOnset = TshOnset;

	theCopy->trialStrain = trialStrain;
	theCopy->trialStrainRate = trialStrainRate;
	theCopy->trialStress = trialStress;
	theCopy->trialTangent = trialTangent;
	theCopy->tangVisc = tangVisc;

	theCopy->Ceps = Ceps;
	theCopy->Csig = Csig;
	theCopy->Ctan = Ctan;
	theCopy->Clmr = Clmr;
	theCopy->Ce0[0] = Ce0[0];
	theCopy->Ce0[1] = Ce0[1];
	theCopy->Ce0max = Ce0max;
	theCopy->Cer = Cer;
	theCopy->Csr = Csr;
	theCopy->CEr = CEr;
	theCopy->Cea[0] = Cea[0];
	theCopy->Cea[1] = Cea[1];
	theCopy->Csa[0] = Csa[0];
	theCopy->Csa[1] = Csa[1];
	theCopy->Cerejoin[0] = Cerejoin[0];
	theCopy->Cerejoin[1] = Cerejoin[1];
	theCopy->Csrejoin[0] = Csrejoin[0];
	theCopy->Csrejoin[1] = Csrejoin[1];
	theCopy->CErejoin[0] = CErejoin[0];
	theCopy->CErejoin[1] = CErejoin[1];

	theCopy->CerejoinL[0] = CerejoinL[0];
	theCopy->CerejoinL[1] = CerejoinL[1];
	theCopy->CsrejoinL[0] = CsrejoinL[0];
	theCopy->CsrejoinL[1] = CsrejoinL[1];
	theCopy->CErejoinL[0] = CErejoinL[0];
	theCopy->CErejoinL[1] = CErejoinL[1];

	theCopy->Cerm[0] = Cerm[0];
	theCopy->Cerm[1] = Cerm[1];
	theCopy->Csrm[0] = Csrm[0];
	theCopy->Csrm[1] = Csrm[1];
	theCopy->CErm[0] = CErm[0];
	theCopy->CErm[1] = CErm[1];
	theCopy->Cfrm[0] = Cfrm[0];
	theCopy->Cfrm[1] = Cfrm[1];
	theCopy->Ceam[0] = Ceam[0];
	theCopy->Ceam[1] = Ceam[1];
	theCopy->Csam[0] = Csam[0];
	theCopy->Csam[1] = Csam[1];
	theCopy->Cfract = Cfract;
	theCopy->CshOnset = CshOnset;

	theCopy->commitStrain = commitStrain;
	theCopy->commitStrainRate = commitStrainRate;
	theCopy->commitStress = commitStress;
	theCopy->commitTangent = commitTangent;
	theCopy->trialStressMech = trialStressMech;
	theCopy->commitStressMech = commitStressMech;
	theCopy->trialStressRI    = trialStressRI;
	theCopy->commitStressRI   = commitStressRI;
	theCopy->trialTangentRI   = trialTangentRI;
	theCopy->commitTangentRI  = commitTangentRI;

	return theCopy;
}

int SteelDRCV::sendSelf(int cTag, Channel &theChannel)
{
	int res = 0;
	int index = 0;
	static Vector data(147);

	data(index++) = this->getTag();
	data(index++) = Teps;
	data(index++) = Ceps;
	data(index++) = Tsig;
	data(index++) = Csig;
	data(index++) = Ttan;
	data(index++) = Ctan;
	data(index++) = Tlmr;
	data(index++) = Clmr;
	data(index++) = Te0[0];
	data(index++) = Ce0[0];
	data(index++) = Te0[1];
	data(index++) = Ce0[1];
	data(index++) = Te0max;
	data(index++) = Ce0max;
	data(index++) = Ter;
	data(index++) = Cer;
	data(index++) = Tsr;
	data(index++) = Csr;
	data(index++) = TEr;
	data(index++) = CEr;
	data(index++) = Tea[0];
	data(index++) = Cea[0];
	data(index++) = Tea[1];
	data(index++) = Cea[1];
	data(index++) = Tsa[0];
	data(index++) = Csa[0];
	data(index++) = Tsa[1];
	data(index++) = Csa[1];
	data(index++) = Terejoin[0];
	data(index++) = Cerejoin[0];
	data(index++) = Terejoin[1];
	data(index++) = Cerejoin[1];
	data(index++) = Tsrejoin[0];
	data(index++) = Csrejoin[0];
	data(index++) = Tsrejoin[1];
	data(index++) = Csrejoin[1];
	data(index++) = TErejoin[0];
	data(index++) = CErejoin[0];
	data(index++) = TErejoin[1];
	data(index++) = CErejoin[1];

	data(index++) = TerejoinL[0];
	data(index++) = CerejoinL[0];
	data(index++) = TerejoinL[1];
	data(index++) = CerejoinL[1];
	data(index++) = TsrejoinL[0];
	data(index++) = CsrejoinL[0];
	data(index++) = TsrejoinL[1];
	data(index++) = CsrejoinL[1];
	data(index++) = TErejoinL[0];
	data(index++) = CErejoinL[0];
	data(index++) = TErejoinL[1];
	data(index++) = CErejoinL[1];

	data(index++) = Term[0];
	data(index++) = Cerm[0];
	data(index++) = Term[1];
	data(index++) = Cerm[1];
	data(index++) = Tsrm[0];
	data(index++) = Csrm[0];
	data(index++) = Tsrm[1];
	data(index++) = Csrm[1];
	data(index++) = TErm[0];
	data(index++) = CErm[0];
	data(index++) = TErm[1];
	data(index++) = CErm[1];
	data(index++) = Tfrm[0];
	data(index++) = Cfrm[0];
	data(index++) = Tfrm[1];
	data(index++) = Cfrm[1];
	data(index++) = Team[0];
	data(index++) = Ceam[0];
	data(index++) = Team[1];
	data(index++) = Ceam[1];
	data(index++) = Tsam[0];
	data(index++) = Csam[0];
	data(index++) = Tsam[1];
	data(index++) = Csam[1];
	data(index++) = Tfract;
	data(index++) = Cfract;
	data(index++) = TshOnset;
	data(index++) = CshOnset;
	data(index++) = commitStrain;
	data(index++) = commitStrainRate;
	data(index++) = commitStress;
	data(index++) = commitTangent;
	data(index++) = kf;
	data(index++) = np_visc;
	data(index++) = fQ;
	if      (Qa == "I")   data(index++) = 1;
	else if (Qa == "II")  data(index++) = 2;
	else if (Qa == "III") data(index++) = 3;
	else                  data(index++) = 4;
	if      (Ca == "Loading-T")   data(index++) = 1;
	else if (Ca == "Loading-C")   data(index++) = 2;
	else if (Ca == "Unloading-T") data(index++) = 3;
	else                          data(index++) = 4;
	data(index++) = bf1;
	data(index++) = bf2;
	data(index++) = bfc;
	data(index++) = brb;
	data(index++) = erb;
	data(index++) = frb;
	data(index++) = bra;
	data(index++) = era;
	data(index++) = fra;
	data(index++) = e0;
	data(index++) = e1;
	data(index++) = ed;
	data(index++) = lambda;
	data(index++) = np;
	data(index++) = bf[0];
	data(index++) = bf[1];
	data(index++) = bfd[0];
	data(index++) = bfd[1];
	data(index++) = CfQ;
	if      (CQa == "I")   data(index++) = 1;
	else if (CQa == "II")  data(index++) = 2;
	else if (CQa == "III") data(index++) = 3;
	else                   data(index++) = 4;
	if      (CCa == "Loading-T")   data(index++) = 1;
	else if (CCa == "Loading-C")   data(index++) = 2;
	else if (CCa == "Unloading-T") data(index++) = 3;
	else                           data(index++) = 4;
	data(index++) = Cbf1;
	data(index++) = Cbf2;
	data(index++) = Cbfc;
	data(index++) = Cbrb;
	data(index++) = Cerb;
	data(index++) = Cfrb;
	data(index++) = Cbra;
	data(index++) = Cera;
	data(index++) = Cfra;
	data(index++) = Ce0p;
	data(index++) = Ce1;
	data(index++) = Ced;
	data(index++) = Cbf[0];
	data(index++) = Cbf[1];
	data(index++) = Cbfd[0];
	data(index++) = Cbfd[1];
	data(index++) = trialStressMech;
	data(index++) = commitStressMech;
	data(index++) = commitStressRI;
	data(index++) = commitTangentRI;
	data(index++) = EuAsy;

	// material parameters: needed because the receiving object is built
	// with the default constructor by the FEM_ObjectBroker
	data(index++) = E;
	data(index++) = fyEng;
	data(index++) = eshEng;
	data(index++) = fuEng;
	data(index++) = fyN;
	data(index++) = eyN;
	data(index++) = euN;
	data(index++) = fuN;
	data(index++) = eshN;
	data(index++) = Psh;
	data(index++) = eftN;
	data(index++) = omegaF;
	data(index++) = bauschFlag;
	data(index++) = Etflag;
	data(index++) = Dfu;

	res = theChannel.sendVector(this->getDbTag(), cTag, data);
	if (res < 0)
		opserr << "SteelDRCV::sendSelf() - failed to send data\n";

	return res;
}

int SteelDRCV::recvSelf(int cTag, Channel &theChannel,
FEM_ObjectBroker &theBroker)
{
	int res = 0;
	static Vector data(147);
	res = theChannel.recvVector(this->getDbTag(), cTag, data);
	if (res < 0)
		opserr << "SteelDRCV::recvSelf() - failed to recv data\n";
	else {
		int index = 0;
		this->setTag((int)data(index++));

		Teps = data(index++);
		Ceps = data(index++);
		Tsig = data(index++);
		Csig = data(index++);
		Ttan = data(index++);
		Ctan = data(index++);
		Tlmr = (int)data(index++);
		Clmr = (int)data(index++);
		Te0[0] = data(index++);
		Ce0[0] = data(index++);
		Te0[1] = data(index++);
		Ce0[1] = data(index++);
		Te0max = data(index++);
		Ce0max = data(index++);
		Ter = data(index++);
		Cer = data(index++);
		Tsr = data(index++);
		Csr = data(index++);
		TEr = data(index++);
		CEr = data(index++);
		Tea[0] = data(index++);
		Cea[0] = data(index++);
		Tea[1] = data(index++);
		Cea[1] = data(index++);
		Tsa[0] = data(index++);
		Csa[0] = data(index++);
		Tsa[1] = data(index++);
		Csa[1] = data(index++);
		Terejoin[0] = data(index++);
		Cerejoin[0] = data(index++);
		Terejoin[1] = data(index++);
		Cerejoin[1] = data(index++);
		Tsrejoin[0] = data(index++);
		Csrejoin[0] = data(index++);
		Tsrejoin[1] = data(index++);
		Csrejoin[1] = data(index++);
		TErejoin[0] = data(index++);
		CErejoin[0] = data(index++);
		TErejoin[1] = data(index++);
		CErejoin[1] = data(index++);

		TerejoinL[0] = data(index++);
		CerejoinL[0] = data(index++);
		TerejoinL[1] = data(index++);
		CerejoinL[1] = data(index++);
		TsrejoinL[0] = data(index++);
		CsrejoinL[0] = data(index++);
		TsrejoinL[1] = data(index++);
		CsrejoinL[1] = data(index++);
		TErejoinL[0] = data(index++);
		CErejoinL[0] = data(index++);
		TErejoinL[1] = data(index++);
		CErejoinL[1] = data(index++);

		Term[0] = data(index++);
		Cerm[0] = data(index++);
		Term[1] = data(index++);
		Cerm[1] = data(index++);
		Tsrm[0] = data(index++);
		Csrm[0] = data(index++);
		Tsrm[1] = data(index++);
		Csrm[1] = data(index++);
		TErm[0] = data(index++);
		CErm[0] = data(index++);
		TErm[1] = data(index++);
		CErm[1] = data(index++);
		Tfrm[0] = (int)data(index++);
		Cfrm[0] = (int)data(index++);
		Tfrm[1] = (int)data(index++);
		Cfrm[1] = (int)data(index++);
		Team[0] = data(index++);
		Ceam[0] = data(index++);
		Team[1] = data(index++);
		Ceam[1] = data(index++);
		Tsam[0] = data(index++);
		Csam[0] = data(index++);
		Tsam[1] = data(index++);
		Csam[1] = data(index++);
		Tfract = (int)data(index++);
		Cfract = (int)data(index++);
		TshOnset = (int)data(index++);
		CshOnset = (int)data(index++);
		commitStrain     = data(index++);
		commitStrainRate = data(index++);
		commitStress     = data(index++);
		commitTangent    = data(index++);
		kf      = data(index++);
		np_visc = data(index++);
		fQ = (int)data(index++);
		int qaCode = (int)data(index++);
		if      (qaCode == 1) Qa = "I";
		else if (qaCode == 2) Qa = "II";
		else if (qaCode == 3) Qa = "III";
		else                  Qa = "IV";
		int caCode = (int)data(index++);
		if      (caCode == 1) Ca = "Loading-T";
		else if (caCode == 2) Ca = "Loading-C";
		else if (caCode == 3) Ca = "Unloading-T";
		else                  Ca = "Unloading-C";
		bf1     = data(index++);
		bf2     = data(index++);
		bfc     = data(index++);
		brb     = data(index++);
		erb     = data(index++);
		frb     = data(index++);
		bra     = data(index++);
		era     = data(index++);
		fra     = data(index++);
		e0      = data(index++);
		e1      = data(index++);
		ed      = data(index++);
		lambda  = data(index++);
		np      = data(index++);
		bf[0]   = data(index++);
		bf[1]   = data(index++);
		bfd[0]  = data(index++);
		bfd[1]  = data(index++);
		CfQ = (int)data(index++);
		int cqaCode = (int)data(index++);
		if      (cqaCode == 1) CQa = "I";
		else if (cqaCode == 2) CQa = "II";
		else if (cqaCode == 3) CQa = "III";
		else                   CQa = "IV";
		int ccaCode = (int)data(index++);
		if      (ccaCode == 1) CCa = "Loading-T";
		else if (ccaCode == 2) CCa = "Loading-C";
		else if (ccaCode == 3) CCa = "Unloading-T";
		else                   CCa = "Unloading-C";
		Cbf1    = data(index++);
		Cbf2    = data(index++);
		Cbfc    = data(index++);
		Cbrb    = data(index++);
		Cerb    = data(index++);
		Cfrb    = data(index++);
		Cbra    = data(index++);
		Cera    = data(index++);
		Cfra    = data(index++);
		Ce0p    = data(index++);
		Ce1     = data(index++);
		Ced     = data(index++);
		Cbf[0]  = data(index++);
		Cbf[1]  = data(index++);
		Cbfd[0] = data(index++);
		Cbfd[1] = data(index++);
		trialStressMech  = data(index++);
		commitStressMech = data(index++);
		commitStressRI   = data(index++);
		commitTangentRI  = data(index++);
		EuAsy            = data(index++);

		E          = data(index++);
		fyEng      = data(index++);
		eshEng     = data(index++);
		fuEng      = data(index++);
		fyN        = data(index++);
		eyN        = data(index++);
		euN        = data(index++);
		fuN        = data(index++);
		eshN       = data(index++);
		Psh        = data(index++);
		eftN       = data(index++);
		omegaF     = data(index++);
		bauschFlag = (int)data(index++);
		Etflag     = (int)data(index++);
		Dfu        = data(index++);

		tangVisc        = 0.0;
		trialStrain     = commitStrain;
		trialStrainRate = commitStrainRate;
		trialTangent    = commitTangent;
		trialStress     = commitStress;
		trialStressMech = commitStressMech;
		trialStressRI   = commitStressRI;
		trialTangentRI  = commitTangentRI;
	}

	return res;
}

void SteelDRCV::Print(OPS_Stream &s, int flag)
{
	if (flag == OPS_PRINT_PRINTMODEL_JSON) {
 		double aux0[3] = {euN, fuN, fuN};
 		natural2eng(aux0,1);
 		s << "\t\t\t{";
 		s << "\"name\": \"" << this->getTag() << "\", ";
 		s << "\"type\": \"SteelDRCV\", ";
 		s << "\"E\": " << E << ", ";
 		s << "\"fy\": " << fyEng << ", ";
 		s << "\"eu\": " << aux0[0] << ", ";
 		s << "\"fu\": " << fuEng << ", ";
 		s << "\"esh\": " << eshEng << ", ";
 		s << "\"P\": " << Psh << ", ";
 		s << "\"omega\": " << omegaF << ", ";
 		s << "\"bausch\": " << bauschFlag << ", ";    
 		s << "\"stiffness\": " << Etflag << ",";
		s << "\"kf\": " << kf << ",";
		s << "\"np_visc\": " << np_visc << ",";
		s << "\"Dfu\": " << Dfu << ",";
		s << "\"EuAsy\": " << EuAsy << "}";
 	} else {
 		s << "SteelDRCV tag: " << this->getTag() << endln;
 		s << "  stress: " << trialStress << " tangent: " << trialTangent << endln;
 	}
}

void SteelDRCV::eng2natural(double *ptr1, int n) {
	if (ptr1[0] <= -1) {
		ptr1[0] = -DBL_MAX;
		return;
	}
	double aux;
	if (n==3)
	{
		aux = ptr1[2] * pow(ptr1[0] + 1, 2.0) + ptr1[1] * (ptr1[0] + 1);
		ptr1[2] = aux;
	}
	if (n > 1)
	{
		aux = ptr1[1] * (1 + ptr1[0]);
		ptr1[1] = aux;
	}
	aux = log(1+ptr1[0]);
	ptr1[0] = aux;
}

void SteelDRCV::natural2eng(double *ptr1, int n){
	double aux;
	if (n == 3)
	{
		aux = (ptr1[2] - ptr1[1])*exp(-2 * ptr1[0]);
		ptr1[2] = aux;
	}
	if (n > 1)
	{
		aux = ptr1[1] / exp(ptr1[0]);
		ptr1[1] = aux;
	}
	aux = exp(ptr1[0]) - 1;
	ptr1[0] = aux;
}

void SteelDRCV::skeleton(double eps_N,double &sig_N, double &tan_N){
	// Protección contra eps_N <= -1 (log indefinido)
	if (eps_N <= -1.0) {
		sig_N = 0.0;
		tan_N = 0.0;
		return;
	}

	double sign0;
	if (eps_N == 0)
		sign0 = 0;
	else
		sign0 = eps_N / fabs(eps_N);

	double s = sign0*eps_N;

	double wY = 0.02 * eyN;
	double aY = eyN - wY;
	double bY = eyN + wY;
	double xA = sign0*aY;
	double xB = sign0*bY;

	double w = 0.02 * (euN - eshN);
	double sA = eshN - w;
	double sB = eshN + w;

	if (s < aY) {
		sig_N = E*exp(eps_N)*(exp(eps_N) - 1);
		tan_N = E*exp(eps_N)*(2 * exp(eps_N) - 1);
	}
	else if (s <= bY) {
		// FIX (sign, jul 2026): esta ventana interpola la MAGNITUD del esfuerzo
		// (sigMag) y reaplica el signo con sig_N = sign0*sigMag. Por eso fA y fB
		// deben ser MAGNITUDES (>=0), igual que en la ventana de endurecimiento.
		// Antes fA y fB traian el signo (fA via xA<0, fB via sign0), y el
		// sign0*sigMag de abajo lo aplicaba una segunda vez -> en COMPRESION el
		// esfuerzo salia con signo invertido y creaba una discontinuidad en la
		// primera fluencia (fallo de compatibilidad del forceBeamColumn en
		// dinamico). En tension (sign0=+1) el resultado es identico al anterior.
		double fA  = sign0*E*exp(xA)*(exp(xA) - 1);   // magnitud (>=0)
		double fAp = E*exp(xA)*(2 * exp(xA) - 1);      // d|sig|/ds
		double fB  = fyEng*exp(bY);                    // magnitud (>=0)
		double fBp = fyEng*exp(bY);                    // d|sig|/ds

		double t = (s - aY) / (bY - aY);

		double h00 =  2*t*t*t - 3*t*t + 1;
		double h10 =    t*t*t - 2*t*t + t;
		double h01 = -2*t*t*t + 3*t*t;
		double h11 =    t*t*t -   t*t;

		double dh00 =  6*t*t - 6*t;
		double dh10 =  3*t*t - 4*t + 1;
		double dh01 = -6*t*t + 6*t;
		double dh11 =  3*t*t - 2*t;

		double sigMag      = h00*fA + h10*(bY - aY)*fAp + h01*fB + h11*(bY - aY)*fBp;
		double dSigMag_ds  = (dh00*fA + dh10*(bY - aY)*fAp + dh01*fB + dh11*(bY - aY)*fBp) / (bY - aY);

		sig_N = sign0*sigMag;
		tan_N = dSigMag_ds;
	}
	else if (s < sA) {
		sig_N = sign0*fyEng*exp(s);
		tan_N = fyEng*exp(s);
	}
	else if (s <= sB) {
		TshOnset = 1;
		double fA  = fyEng*exp(sA);
		double fAp = fyEng*exp(sA);

		double c1 = fyEng*exp(eshN) + fuN*(euN - eshN) - fuN;
		double fB  = c1*pow((euN - sB) / (euN - eshN), Psh) - fuN*(euN - sB) + fuN;
		double fBp = -Psh*c1 / (euN - eshN)*pow((euN - sB) / (euN - eshN), Psh - 1) + fuN;

		double t = (s - sA) / (sB - sA);

		double h00 =  2*t*t*t - 3*t*t + 1;
		double h10 =    t*t*t - 2*t*t + t;
		double h01 = -2*t*t*t + 3*t*t;
		double h11 =    t*t*t -   t*t;

		double dh00 =  6*t*t - 6*t;
		double dh10 =  3*t*t - 4*t + 1;
		double dh01 = -6*t*t + 6*t;
		double dh11 =  3*t*t - 2*t;

		double sigMag      = h00*fA + h10*(sB - sA)*fAp + h01*fB + h11*(sB - sA)*fBp;
		double dSigMag_ds  = (dh00*fA + dh10*(sB - sA)*fAp + dh01*fB + dh11*(sB - sA)*fBp) / (sB - sA);

		sig_N = sign0*sigMag;
		tan_N = dSigMag_ds;
	}
	else if (s <= euN) {
		TshOnset = 1;
		double c1 = fyEng*exp(eshN) + fuN*(euN - eshN) - fuN;
		sig_N = sign0*c1*pow((euN - s) / (euN - eshN), Psh) - sign0*fuN*(euN - s) + sign0*fuN;
		tan_N = -Psh*c1 / (euN - eshN)*pow((euN - s) / (euN - eshN), Psh - 1) + fuN;
	}
	else if (eps_N > euN) {
		TshOnset = 1;
		Tfract = 1;
		if (eftN == -1) {
			sig_N = fuEng*exp(eps_N);
			tan_N = fuEng*exp(eps_N);
		}
		else {
			double a = -fuN*(1 + eftN - euN) / pow(eftN - euN, 2.0);
			sig_N = fmax(a * (eps_N - eftN) * (eps_N + eftN - 2 * euN) - fuN * (eftN - euN), 0);
			tan_N = 2 * a * (eps_N - euN) + fuN;
			if (sig_N == 0) {
				Tfract = -1;
				tan_N = 0;
			}
		}
	}
	else {
		TshOnset = 1;
		Tfract = 2;
		sig_N = fuN*(eps_N + euN - 1.0);
		tan_N = fuN;
	}

	// Protección contra NaN
	if (std::isnan(sig_N) || std::isinf(sig_N)) {
		sig_N = 0.0;
	}
	if (std::isnan(tan_N) || std::isinf(tan_N)) {
		tan_N = E;
	}
}

double SteelDRCV::omegaFun(double eam, double sam, double e0, int S, int K) {
	double eush[2] = { euN + Te0[0], -euN + Te0[1] };
	double sigP = fuN*(S - eush[K] + eam) - sam;
	double sigT = fuN*(2 - eush[0] + eush[1]);
	double epsp = fabs(0.2*S + e0 - eam) / 0.2;
	double sigN = fabs(sigP / sigT);

	double omega = (0.001 + 0.00108 / (1.043 - epsp)) / 0.18*(sigN - 0.69) + 0.085;
	omega = fmin(fmax(omega, 0.05), 0.085);
	omega *= omegaF;
	return omega;
}

double SteelDRCV::PowerP(double eam,double sam,double e0,int S, int K) {
	double omega = omegaFun(eam, sam, e0, S, K);
	double Power = 56.689 * pow(omega - 0.077,2) - 4.921*(omega - 0.077) + 0.1;
	return Power;
}

double SteelDRCV::PowerP(double omega) {
	double Power = 56.689 * pow(omega - 0.077, 2) - 4.921*(omega - 0.077) + 0.1;
	return Power;
}

void SteelDRCV::bauschMinor(int flag, double *ptA, double *ptB, double omega,double eps_N,double &sig_N,double &tan_N) {
	double Pwr;
	double wcubic;
	double xi[2] = { 0.9,0.9 };
	double wcubicarray[4] = { 1.0, 1.3, 0.7, 0.0 };
	switch (flag) {
	case 0:
		Pwr = PowerP(omega);
		bausch1(eps_N, sig_N, tan_N, ptA, ptB, Pwr);
		break;
	case 1:
		wcubic = bezierWeightCubic(omega);
		wcubicarray[3] = wcubic;
		bauschBezierCubic(eps_N, sig_N, tan_N, ptA, ptB, xi, wcubicarray);
		break;
	case 2:
		bauschNURBS(eps_N, sig_N, tan_N, ptA, ptB, 0);
		break;
	}
}

void SteelDRCV::bauschMajor(int flag, double *ptA, double *ptB, double eam, double sam, double e0, int S, int K,double eps_N,double &sig_N,double &tan_N) {
	double Pwr;
	double wcubic;
	double omega;
	double xi[2] = { 0.9, 0.9 };
	double wcubicarray[4] = { 1.0, 1.3, 0.7, 0.0 };
	double b;
	switch (flag) {
	case 0:
		Pwr = PowerP(eam, sam, e0, S, K);
		bausch1(eps_N, sig_N, tan_N, ptA, ptB, Pwr);
		break;
	case 1:
		omega = omegaFun(eam, sam, e0, S, K);
		wcubic = bezierWeightCubic(omega);
		wcubicarray[3] = wcubic;
		bauschBezierCubic(eps_N, sig_N, tan_N, ptA, ptB, xi, wcubicarray);
		break;
	case 2:
		omega = omegaFun(eam, sam, e0, S, K);	
		b = factorb(omega);
		bauschNURBS(eps_N, sig_N, tan_N, ptA, ptB, b);
	}
}

void SteelDRCV::bausch1(double eps_N, double &sig_N,double &tan_N, double *pointA, double *pointB, double Pwr) {
	// Protección contra punteros nulos
	if (pointA == 0 || pointB == 0) {
		sig_N = 0.0;
		tan_N = E;
		return;
	}

	// Protección contra división por cero
	double denom = pointB[1] - pointA[1] - pointB[2] * (pointB[0] - pointA[0]);
	if (fabs(denom) < DBL_EPSILON) {
		sig_N = pointA[1] + pointA[2] * (eps_N - pointA[0]);
		tan_N = pointA[2];
		return;
	}
	double C1 = (pointB[1] - pointA[1] - pointA[2] * (pointB[0] - pointA[0])) / denom;

	double itNR1 = 20;
	double tolNR1 = 10 * DBL_EPSILON;
	double itNR2 = 20;
	double tolNR2 = 10 * DBL_EPSILON;
	double epsNlim = 0.2;

	if ((eps_N > fmax(pointA[0], pointB[0])) || (eps_N < fmin(pointA[0], pointB[0])))
	{
		sig_N = NAN;
		tan_N = NAN;
	}
	else if (fabs(eps_N - pointA[0]) < DBL_EPSILON){
		sig_N = pointA[1];
		tan_N = pointA[2];
	}
	else if (fabs(eps_N - pointB[0]) < DBL_EPSILON) {
		sig_N = pointB[1];
		tan_N = pointB[2];
	}
	else {
		double C2 = ((pointA[2] - pointB[2])*(eps_N - pointA[0])) / 
			(pointB[1] - pointA[1] - pointB[2] * (pointB[0] - pointA[0]));
		double epsNold, epsNnew, epsNorm;
		epsNold = epsNnew = epsNorm = (eps_N - pointA[0]) / (pointB[0] - pointA[0]);
		int j = 1;
		double FepsN = pow(1 - pow(1 - epsNorm, 2), Pwr) - C1*epsNorm - C2;

		while (fabs(FepsN) > tolNR1 && j <= itNR1){
			double denomNR = 2 * Pwr*pow(1 - pow(1 - epsNold, 2), Pwr - 1)*(1 - epsNold) - C1;
			if (fabs(denomNR) < DBL_EPSILON) break;
			epsNnew = epsNold - (pow(1 - pow(1 - epsNold, 2), Pwr) - C1*epsNold - C2) / denomNR;
			if (epsNnew < epsNlim)
				break;
			if (epsNnew > 1.0)
				epsNnew = epsNlim;
			epsNold = epsNorm = epsNnew;
			FepsN = pow(1 - pow(1 - epsNorm, 2), Pwr) - C1*epsNorm - C2;
			j++;
		}
		
		if (epsNnew < epsNlim) {
			double sigNold, sigNorm, sigNnew, FsigN;
			j = 1;
			sigNold = 0.5*(C2 / (1 - C1) + 1);
			sigNorm = sigNold;

			double auxroot = sqrt(1 - pow(sigNorm, 1 / Pwr));
			FsigN = sigNorm - C1*(1 - auxroot) - C2;

			while (fabs(FsigN) > tolNR2 && j <= itNR2){
				double denomNR2 = 2 * Pwr*auxroot - C1*pow(sigNold, 1 / Pwr - 1);
				if (fabs(denomNR2) < DBL_EPSILON) break;
				sigNnew = sigNold - 2 * Pwr*auxroot*(sigNold - C1*(1 - auxroot) - C2) / denomNR2;

				sigNorm = sigNold = fmin(sigNnew, 1 - 1E-5);
				
				auxroot = sqrt(1 - pow(sigNorm, 1 / Pwr));

				FsigN = sigNorm - C1*(1 - auxroot) - C2;

				j++;
			}
			epsNorm = fmax(1 / C1 * (sigNorm - C2), 0);
		}
		sig_N = epsNorm*((pointB[1] - pointA[1]) - pointA[2] * (pointB[0] - pointA[0])) + 
				pointA[2] * (eps_N - pointA[0]) + pointA[1];

		double tanNorm = 2 * Pwr*pow(1 - pow(1 - epsNorm, 2), Pwr - 1)*(1 - epsNorm);
		
		if (tanNorm > DBL_MAX)
			tan_N = pointA[2];
		else {
			double tanT = tanNorm*(((pointB[1] - pointA[1]) - pointB[2] * (pointB[0] - pointA[0]))*(pointA[2] - pointB[2])) /
				(pointA[2] * (pointB[0] - pointA[0]) - (pointB[1] - pointA[1]));
			tan_N = tanT*(pointA[2] - pointB[2]) / (pointA[2] - pointB[2] + tanT) + pointB[2];
		}
	}

	// Protección contra NaN
	if (std::isnan(sig_N) || std::isinf(sig_N)) {
		sig_N = pointA[1] + pointA[2] * (eps_N - pointA[0]);
	}
	if (std::isnan(tan_N) || std::isinf(tan_N)) {
		tan_N = pointA[2];
	}
}

void SteelDRCV::bauschNURBS(double eps_N, double &sig_N, double &tan_N, double *pointA, double *pointB, double b) {
	if (pointA == 0 || pointB == 0) {
		sig_N = 0.0;
		tan_N = E;
		return;
	}

	double ea = pointA[0];
	double fa = pointA[1];
	double Ea = pointA[2];
	double eb = pointB[0];
	double fb = pointB[1];
	double Eb = pointB[2];

	// Protección contra división por cero
	if (fabs(eb - ea) < DBL_EPSILON) {
		sig_N = fa;
		tan_N = Ea;
		return;
	}

	if (fabs(Ea - Eb) < DBL_EPSILON) {
		sig_N = Ea * (eps_N - ea) + fa;
		tan_N = Ea;
		return;
	}
	if (b == 0) {
		nurbs(eps_N, sig_N, tan_N, pointA, pointB);
		return;
	}
	else {
		double echar = (fb - fa + Ea * ea - Eb * eb) / (Ea - Eb);
		double e1pp = b * (2.0 - b)*(echar - ea) / (eb - ea);
		double e2pp = fmin(1.0 - e1pp, 0.5);
		double e1 = e1pp * (eb - ea) + ea;
		double e2 = e2pp * (eb - ea) + ea;
		double f1 = fa + Ea * (e1 - ea);
		double f2 = fb + Eb * (e2 - eb);
		double point1[3] = { e1,f1,Ea };
		double point2[3] = { e2,f2,Eb };
		double fchar;
		double Echar;
		nurbs(echar, fchar, Echar, point1, point2);

		double pointChar[3] = { echar,fchar,Echar };

		double signLoad = (eb >= ea) ? 1.0 : -1.0;

		if (signLoad*eps_N <= signLoad * echar) {
			nurbs(eps_N, sig_N, tan_N, pointA, pointChar);
		}
		else {
			nurbs(eps_N, sig_N, tan_N, pointChar, pointB);
		}
	}
}

void SteelDRCV::bauschBezierCubic(double eps_N, double &sig_N, double &tan_N, double *pointA, double *pointB, double *xi, double *wcubic){
	if (pointA == 0 || pointB == 0) {
		sig_N = 0.0;
		tan_N = E;
		return;
	}

	double ea = pointA[0];
	double fa = pointA[1];
	double Ea = pointA[2];
	double eb = pointB[0];
	double fb = pointB[1];
	double Eb = pointB[2];

	if (fabs(eb - ea) < DBL_EPSILON) {
		sig_N = fa;
		tan_N = Ea;
		return;
	}

	double e1 = ea + xi[0] * (fb - fa - Eb*(eb - ea)) / (Ea - Eb);
	double f1 = fa + xi[0] * (Ea*Eb*(ea - eb) + Ea*(fb - fa)) / (Ea - Eb);
	double e2 = eb + xi[1] * (fb - fa - Ea*(eb - ea)) / (Ea - Eb);
	double f2 = fb + xi[1] * (Ea*Eb*(ea - eb) + Eb*(fb - fa)) / (Ea - Eb);

	if (fabs(Ea - Eb) < DBL_EPSILON) {
		sig_N = Ea * (eps_N - ea) + fa;
		tan_N = Ea;
		return;
	}
	if (fabs(eps_N - ea) < DBL_EPSILON){
		sig_N = fa;
		tan_N = Ea;
		return;
	}
	else if (fabs(eps_N - eb) < DBL_EPSILON){
		sig_N = fb;
		tan_N = Eb;
		return;
	}
	double a3 = -wcubic[0] * (ea - eps_N) + 3 * wcubic[1] * (e1 - eps_N) - 3 * wcubic[2] * (e2 - eps_N) + wcubic[3] * (eb - eps_N);
	double a2 = 3 * wcubic[0] * (ea - eps_N) - 6 * wcubic[1] * (e1 - eps_N) + 3 * wcubic[2] * (e2 - eps_N);
	double a1 = -3 * wcubic[0] * (ea - eps_N) + 3 * wcubic[1] * (e1 - eps_N);
	double a0 = wcubic[0] * (ea - eps_N);

	double t;
	if (fabs(a3) < fabs(a2)*1E-6) {
		double disc = pow(a1, 2.0) - 4.0 * a2 * a0;
		if (disc < 0) {
			sig_N = fa + Ea * (eps_N - ea);
			tan_N = Ea;
			return;
		}
		double t1 = (-a1 + sqrt(disc)) / (2.0 * a2);
		double t2 = (-a1 - sqrt(disc)) / (2.0 * a2);
		if (0 <= t1 && t1 <= 1.0) 	t = t1;
		else if (0 <= t2 && t2 <= 1.0) 	t = t2;
		else t = NAN;
	}
	else {
		double p = -a2 / (3 * a3);
		double q = a1 / (3 * a3) - pow(p, 2.0);
		double r = pow(p, 3.0) + (a1*a2 - 3 * a0*a3) / (6 * pow(a3, 2.0));
		double disc = pow(q, 3.0) + pow(r, 2.0);

		double sign_r;
		if (fabs(r) < DBL_EPSILON) 	sign_r = 0.0;
		else if (r > 0) sign_r = 1.0;
		else sign_r = -1.0;

		if (fabs(disc) < DBL_EPSILON) {
			double t1 = p + 2 * sign_r*pow(sign_r*r, 1.0 / 3.0);
			double t2 = p - sign_r * pow(sign_r*r, 1.0 / 3.0);
			if (0.0 <= t1 && t1 <= 1.0) t = t1;
			else if (0.0 <= t2 && t2 <= 1.0) t = t2;
			else t = NAN;
		}
		else if (disc > 0) {
			double sign1 = (r + sqrt(disc) >= 0.0) ? 1.0 : -1.0;
			double sign2 = (r - sqrt(disc) >= 0.0) ? 1.0 : -1.0;
			t = p + sign1 * pow(sign1*(r + sqrt(disc)), 1.0 / 3.0) + sign2 * pow(sign2*(r - sqrt(disc)), 1.0 / 3.0);
		}
		else {
			double theta = acos(r / sqrt(-pow(q, 3.0)));
			double t1 = 2 * sqrt(-q)*cos(theta / 3.0) + p;
			double t2 = 2 * sqrt(-q)*cos((theta + 2 * atan(1) * 4) / 3.0) + p;
			double t3 = 2 * sqrt(-q)*cos((theta + 4 * atan(1) * 4) / 3.0) + p;
			if (0.0 <= t1 && t1 <= 1.0) t = t1;
			else if (0.0 <= t2 && t2 <= 1.0) t = t2;
			else if (0.0 <= t3 && t3 <= 1.0) t = t3;
			else t = NAN;
		}
	}

	if (std::isnan(t)) {
		sig_N = fa + Ea * (eps_N - ea);
		tan_N = Ea;
		return;
	}

	double b0[4] = { pow(1 - t,3.0),3 * t*pow(1 - t,2.0),3 * pow(t,2.0)*(1 - t),pow(t,3.0) };
	double b1[4] = { -3 * pow(1 - t,2.0),-6 * t*(1 - t) + 3 * pow(1 - t,2.0),-3 * pow(t,2.0) + 6 * t*(1 - t),3 * pow(t,2.0) };
	double ep[4] = { ea,e1,e2,eb };
	double fp[4] = { fa,f1,f2,fb };

	double sig_N_num = 0;
	double sig_N_den = 0;

	for (int n = 0; n < 4; n++) {
		sig_N_num += b0[n] * fp[n] * wcubic[n];
		sig_N_den += b0[n] * wcubic[n];
	}
	if (fabs(sig_N_den) < DBL_EPSILON) {
		sig_N = fa + Ea * (eps_N - ea);
		tan_N = Ea;
		return;
	}
	sig_N = sig_N_num / sig_N_den;

	double tan_N_num1 = 0;
	double tan_N_num2 = 0;

	for (int n = 0; n < 4; n++) {
		tan_N_num1 += b1[n] * fp[n] * wcubic[n];
		tan_N_num2 += b1[n] * wcubic[n];
	}
	double tan_N_num = tan_N_num1 * sig_N_den - sig_N_num * tan_N_num2;

	double tan_N_den1 = 0;
	double tan_N_den2 = 0;

	for (int n = 0; n < 4; n++) {
		tan_N_den1 += b1[n] * ep[n] * wcubic[n];
		tan_N_den2 += b0[n] * ep[n] * wcubic[n];
	}
	double tan_N_den = tan_N_den1 * sig_N_den - tan_N_den2 * tan_N_num2;

	if (fabs(tan_N_den) < DBL_EPSILON) {
		tan_N = Ea;
	} else {
		tan_N = tan_N_num / tan_N_den;
	}

	// Protección contra NaN
	if (std::isnan(sig_N) || std::isinf(sig_N)) {
		sig_N = fa + Ea * (eps_N - ea);
	}
	if (std::isnan(tan_N) || std::isinf(tan_N)) {
		tan_N = Ea;
	}
}

void SteelDRCV::nurbs(double eps_N, double &sig_N, double &tan_N, double *pointA, double *pointB) {
	if (pointA == 0 || pointB == 0) {
		sig_N = 0.0;
		tan_N = E;
		return;
	}

	double ea = pointA[0];
	double fa = pointA[1];
	double Ea = pointA[2];
	double eb = pointB[0];
	double fb = pointB[1];
	double Eb = pointB[2];

	if (fabs(eb - ea) < DBL_EPSILON) {
		sig_N = fa;
		tan_N = Ea;
		return;
	}

	double epp = (eps_N - ea) / (eb - ea);
	double eipp = (fb - fa - Eb * (eb - ea)) / ((Ea - Eb)*(eb - ea));

	// Protección contra raíz cuadrada de número negativo
	double radicando = pow(eipp, 2.0) + (1 - 2 * eipp) * epp;
	if (radicando < 0) {
		sig_N = fa + Ea * (eps_N - ea);
		tan_N = Ea;
		return;
	}

	double denomU = 1 - 2 * eipp;
	if (fabs(denomU) < DBL_EPSILON) {
		sig_N = fa + Ea * (eps_N - ea);
		tan_N = Ea;
		return;
	}

	double u = (-eipp + sqrt(radicando)) / denomU;
	double fipp = eipp * Ea*(eb - ea) / (fb - fa);
	double fpp = 2 * u*(1 - u)*fipp + pow(u, 2.0);
	sig_N = fpp*(fb- fa) + fa;
	double dfpp = ((1 - 2 * u)*fipp + u) / sqrt(radicando);
	tan_N = (fb - fa) / (eb - ea)*dfpp;

	// Protección contra NaN
	if (std::isnan(sig_N) || std::isinf(sig_N)) {
		sig_N = fa + Ea * (eps_N - ea);
	}
	if (std::isnan(tan_N) || std::isinf(tan_N)) {
		tan_N = Ea;
	}
}

double SteelDRCV::bezierWeightCubic(double omega){
	double wcubic;
	wcubic = 643.4*exp(-100 * omega);
	return wcubic;
}

double SteelDRCV::factorb(double omega) {
	double eyEng = fyEng / E;
	double fshN = fyEng*exp(eshN);

	double omega0 = 0.04;
	double omega1 = 0.069*(fuEng - fyEng) / fuEng + 0.0555;
	double omega3 = 0.0753*(fuEng - fyEng) / fuEng + 0.0691;
	double md = 17034 * eyEng - 85.66;
	double omegaj = (0.404- omega3*md) / (10.1 - md);
	double omega2 = (omega3 - omegaj)*(Psh - 1) / (84. + Psh) *omega1 / omegaj + omegaj;
	double b1 = 10.1*(omega1 - omega0);
	double b2 = 10.1*(omegaj - omega0);
	double b3 = md*(omega2 - omega3);

	if (omega <= omega0 || omega >= omega3) 
		return 0.0;
	if (omega > omega0 && omega <= omega1)
			return (10.1*(omega - omega0));
	if (omega > omega1 && omega <= omega2) {
		double u = (2 * (omega1 - omegaj) + sqrt(pow(2*(omegaj - omega1), 2.0) - 4.0*(omega2 - 2 * omegaj + omega1)*(omega1 - omega))) /
					(2 * (omega2 - 2 * omegaj + omega1));
		return (pow(1 - u, 2.0)*b1 + 2 * u*(1 - u)*b2 + pow(u, 2.0)*b3);
	}
	return (md*(omega - omega3));
}

void SteelDRCV::State_Determination(int S, int K, int M, int Klmr, double Eun)
{
	double ptA[3];
	double ptB[3];
	if (Tfract == -1) {
		Tsig = 0;
		Ttan = 0;
		return;
	}
	if (0 == Te0[0] && 0 == Te0[1]) {
		skeleton(Teps, Tsig, Ttan);
		return;
	}
	if (Tlmr * Ter < Tlmr * Teps && Tlmr * Teps < Tlmr * Tea[Klmr])
	{
		Tsig = Eun * (Teps - Ter) + Tsr;
		Ttan = Eun;
		return;
	}
	if ((!std::isnan(Terejoin[K]) && (S * Teps > S * Terejoin[K])) || (!std::isnan(TerejoinL[K]) && (S * Teps > S * TerejoinL[K]))) {
		skeleton(Teps - Te0[K], Tsig, Ttan);
		return;
	}	
	if ((((S * (Tsa[K] + TErm[K]*(Term[K]-Tea[K]))) > S * Tsrm[K]) ||  ((S * (Tsa[K] + Eun * (Term[K] - Tea[K]))) < S * Tsrm[K])) && (TshOnset == 1)) {
		ptA[0] = Tea[K];
		ptA[1] = Tsa[K];
		ptA[2] = Eun;

		ptB[0] = TerejoinL[K];
		ptB[1] = TsrejoinL[K];
		ptB[2] = TErejoinL[K];

		bauschMajor(bauschFlag, ptA, ptB, Team[K], Tsam[K], Te0[K], S, K,Teps,Tsig,Ttan);

		return;
	}
	if ((S*Teps > S*Term[K] || Tfrm[K] == 1) && std::isnan(Terejoin[K]))
	{
		ptA[0] = Team[K];
		ptA[1] = Tsam[K];
		ptA[2] = Eun;
		ptB[0] = TerejoinL[K];
		ptB[1] = TsrejoinL[K];
		ptB[2] = TErejoinL[K];
		bauschMajor(bauschFlag, ptA, ptB, Team[K], Tsam[K], Te0[K], S, K, Teps, Tsig, Ttan);
		return;
	}
	if (!std::isnan(Terejoin[K])) {
		ptA[0] = Tea[K];
		ptA[1] = Tsa[K];
		ptA[2] = Eun;
		ptB[0] = Terejoin[K];
		ptB[1] = Tsrejoin[K];
		ptB[2] = TErejoin[K];
		bauschMinor(bauschFlag, ptA, ptB,0.04,Teps,Tsig,Ttan);
		return;
	}
	ptA[0] = Tea[K];
	ptA[1] = Tsa[K];
	ptA[2] = Eun;
	ptB[0] = Term[K];
	ptB[1] = Tsrm[K];
	ptB[2] = TErm[K];
	bauschMinor(bauschFlag, ptA, ptB,0.04,Teps,Tsig,Ttan);
	return;
}

void SteelDRCV::State_Reversal(int S,int K, int M, int &Klmr, double &Eun) {
	if ((Te0[0] == 0 && Te0[1] == 0) && (Ceps <= eyN && Ceps >= -eyN)) 
		return;
	if ((Tlmr*Ter < Tlmr*Ceps) && (Tlmr*Ceps < Tlmr*Tea[Klmr]))
		return;

	Ter = Ceps;
	Tsr = Csig;
	TEr = Ctan;
	Tlmr = S;
	Klmr = K;
	Tsa[K] = Tsr + S * Dfu * fyEng;
	
	if (S*(Tsr / Eun - Ter)>Te0max) {
		Te0max = S*(Tsr / Eun - Ter);
		Eun = E*(EuAsy + (1 - EuAsy) * 5.55 / (5.55 + 1000 * fabs(Te0max)));
	}
	Tea[K] = Ter + S*Dfu * fyEng / Eun;
	
	if (TshOnset == 0 && !std::isnan(Terejoin[M]) && S*Ter > S*Terejoin[M])
		return;
	
	if (!std::isnan(Terejoin[M]) && S * Ter <= S * Terejoin[M] && TshOnset == 0) {
		Terejoin[M] = Ter;
		Tsrejoin[M] = Tsr;
		TErejoin[M] = TEr;
		Te0[K] = Ter - Tsr / Eun;
		Terejoin[K] = Te0[K] + Te0[M] - Ter;

		TerejoinL[K] = S * euN + Te0[K];
		skeleton(TerejoinL[K] - Te0[K], TsrejoinL[K], TErejoinL[K]);
		TshOnset = 0;

		skeleton(Terejoin[K] - Te0[K], Tsrejoin[K], TErejoin[K]);
		return;
	}

	if (!std::isnan(Terejoin[M]) && TshOnset == 1) {
		int Tfract0;
		Terejoin[M] = Ter;
		Terejoin[K] = NAN;

		Te0[K] = Ter - Tsr / Eun;

		if (-S * (Ter-Te0[M]) > euN) {
			TerejoinL[M] = Ter;
			TsrejoinL[M] = Tsr;
			TErejoinL[M] = fmax(TEr,0.0);
		}

		double e_amp = -S * (TerejoinL[M]-Te0[M]);
		TerejoinL[K] = Te0[K] + S * e_amp;
		Tfract0 = Tfract;
		skeleton(TerejoinL[K] - Te0[K], TsrejoinL[K], TErejoinL[K]);
		Tfract = Tfract0;
		if (TErejoinL[K] < 0)
			TErejoinL[K] = 0;

		double eam_min = Te0[M];
		double eam_max = Te0[M] - S * fuN / Eun;
		double eam0 = 0.5 * (eam_min + eam_max);
		double sam0 = Eun * (eam0 - Te0[M]);
		double aux[3] = { Ter,Tsr,Eun };
		
		double ptA[3] = { eam0, sam0, Eun };
		double ptB[3] = { TerejoinL[M], TsrejoinL[M], TErejoinL[M] };

		bauschMajor(bauschFlag, ptA, ptB, eam0, sam0, Te0[M], -S, M, Ter, aux[1], aux[2]);

		double diff = -S * (Tsr - aux[1]);
		double delta = fabs((Tsr - aux[1])/Tsr);
		double tol0 = 1E-8;

		if (fabs(Tsr) > DBL_EPSILON) {
			while (delta > tol0 && fabs(eam_max-eam_min) > tol0) {
				if (diff > 0){
					eam_min = eam0;
					eam0 = 0.5 * (eam0 + eam_max);
				}
				else {
					eam_max = eam0;
					eam0 = 0.5 * (eam_min + eam0);
				}
					
				sam0 = Eun * (eam0 - Te0[M]);
				ptA[0] = eam0;
				ptA[1] = sam0;
				bauschMajor(bauschFlag, ptA, ptB, eam0, sam0, Te0[M], -S, M, Ter, aux[1], aux[2]);
				diff = -S * (Tsr - aux[1]);
				delta = fabs((Tsr - aux[1]) / Tsr);
			}
		}

		Team[M] = eam0;
		Tsam[M] = sam0;

		ptA[0] = Team[M];
		ptA[1] = Tsam[M];

		Term[M] = Ter;
		bauschMajor(bauschFlag, ptA, ptB, Team[M], Tsam[M], Te0[M], -S, M, Ter, Tsrm[M], TErm[M]);

		Team[K] = Tea[K];
		Tsam[K] = Tsa[K];
		Tfrm[K] = 1;
		Tfrm[M] = -1;
		return;
	}

	if (S * (Ter - Tsr / Eun) < S * Te0[K] || S * (Tsrm[K] - Tsr) > 2 * Dfu* fyEng || (S * Ter < S * Term[M] && Tfrm[M] == -1)) {
		int Tfract0;
		
		Terejoin[K] = NAN;
		Terejoin[M] = NAN;

		if (-S*Ter > -S*TerejoinL[M]) {
			TerejoinL[M] = Ter;
			TsrejoinL[M] = Tsr;
			TErejoinL[M] = fmax(TEr,0.0);
		}
		if (S * (Ter - Tsr / Eun) < S * Te0[K])
			Te0[K] = Ter - Tsr / Eun;
		Term[M] = Ter;
		Tsrm[M] = Tsr;
		TErm[M] = TEr;
		Team[K] = Tea[K];
		Tsam[K] = Tsa[K];

		if (-S * (TerejoinL[M] - Te0[M]) > (S * (TerejoinL[K] - Te0[K]))) {
			TerejoinL[K] = Te0[K] + Te0[M] - TerejoinL[M];
			Tfract0 = Tfract;
			skeleton(TerejoinL[K] - Te0[K], TsrejoinL[K], TErejoinL[K]);
			Tfract = Tfract0;
			if (TErejoinL[K] < 0.0)
				TErejoinL[K] = 0;
		}
		Tfrm[K] = 1;
		Tfrm[M] = -1;
		return;
	}
	if (Tfrm[M] == 1 || S*Ter < S*Term[M]){
		Terejoin[K] = NAN;
		Terejoin[M] = NAN;
		Term[M] = Ter;
		Tsrm[M] = Tsr;
		TErm[M] = TEr;
		Tfrm[M] = 0;
		return;
	}
}