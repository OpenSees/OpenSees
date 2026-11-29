/* ****************************************************************** **
**    Opensees - Open System for Earthquake Engineering Simulation    **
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
                                                                        
// $Revision: 1.7 $
// $Date: 2007-08-07 16:40:53 $
// $Source: /usr/local/cvs/OpenSees/SRC/coordTransformation/TclGeomTransfCommand.cpp,v $
#include <string.h>
#include <TclModelBuilder.h>

#include <LinearCrdTransf2d.h>
#include <LinearCrdTransf2dInt.h>
#include <LinearCrdTransf3d.h>
#include <PDeltaCrdTransf2d.h>
#include <PDeltaCrdTransf3d.h>
#include <CorotCrdTransf2d.h>
#include <CorotCrdTransf3d.h>
#include <Corot3DBattini.h>
#include <XaraWrapperCrdTransf.h>
#include <CorotCrdTransfWarping2d.h>

static Domain *theTclModelBuilderDomain = 0;
static TclModelBuilder *theTclModelBuilder = 0;

// 
// to create a coordinate transformation 
//
int
TclCommand_addGeomTransf(ClientData clientData, Tcl_Interp *interp,
			 int argc, TCL_Char **argv,
			 Domain *theDomain,
			 TclModelBuilder *theBuilder)
  
{
  // Make sure there is a minimum number of arguments
  if (argc < 2) {
    opserr << "WARNING insufficient number of geomTransf arguments\n";
    opserr << "Want: geomTransf type? tag? <specific transf args>" << endln;
    return TCL_ERROR;
  }   
  
  theTclModelBuilderDomain = theDomain;
  theTclModelBuilder = theBuilder;
  
  int NDM, NDF;
     
  NDM = theTclModelBuilder->getNDM();   // dimension of the structure (1d, 2d, or 3d)
  NDF = theTclModelBuilder->getNDF();   // number of degrees of freedom per node
  
  // create 2d coordinate transformation
  if ((NDM == 2 && NDF == 3) || (NDM == 2 && NDF == 4)) {
    
    int crdTransfTag;
    Vector jntOffsetI(2), jntOffsetJ(2);
    
    if (argc < 3) {
      opserr << "WARNING insufficient arguments - want: geomTransf type? tag? <-jntOffset dXi? dYi? dXj? dYj?>\n"; 
      return TCL_ERROR;
    }
	    
    int argi = 2;  
    if (Tcl_GetInt(interp, argv[argi++], &crdTransfTag) != TCL_OK) {	
      opserr << "WARNING invalid tag - want: geomTransf type? tag? <-jntOffset dXi? dYi? dXj? dYj?>\n";
      return  TCL_ERROR;
    }

    // allow additional options at end of command
    int i;
    bool consistent = false;  // -consistent (PDelta only)
    
    while (argi != argc) {
      if (strcmp(argv[argi],"-consistent") == 0) {
	consistent = true;
	argi++;
      }
      else if (strcmp(argv[argi],"-jntOffset") == 0) {
	argi++;
	for (i = 0; i < 2; i++) {
	  if (argi == argc || Tcl_GetDouble(interp, argv[argi++], &jntOffsetI(i)) != TCL_OK) {
	    opserr << "WARNING invalid jntOffset value - want: geomTransf type? tag? <-jntOffset dXi? dYi? dXj? dYj?>\n";
	    return TCL_ERROR;
	  }
	}
 
	for (i = 0; i < 2; i++) {
	  if (argi == argc || Tcl_GetDouble(interp, argv[argi++], &jntOffsetJ(i)) != TCL_OK) {
	    opserr << "WARNING invalid jntOffset value - want: geomTransf type? tag? <-jntOffset dXi? dYi? dXj? dYj?>\n";
	    return TCL_ERROR;
	  }
	}
      }
      
      else {
	opserr << "WARNING bad command - want: geomTransf type? tag? <-jntOffset dXi? dYi? dXj? dYj?>\n";
	opserr << "invalid: " << argv[argi] << endln;
	return TCL_ERROR;
      }
    }

    // construct the transformation object
    
    CrdTransf *crdTransf2d =0;
    
    if (strcmp(argv[1],"Linear") == 0)
      crdTransf2d = new LinearCrdTransf2d(crdTransfTag, jntOffsetI, jntOffsetJ);

    else if (strcmp(argv[1],"LinearInt") ==0)
      //      crdTransf2d = new LinearCrdTransf2dInt(crdTransfTag, jntOffsetI, jntOffsetJ);
      crdTransf2d = new LinearCrdTransf2dInt(crdTransfTag, jntOffsetI, jntOffsetJ);
    
    else if (strcmp(argv[1],"PDelta") == 0 || strcmp(argv[1],"LinearWithPDelta") == 0)
      crdTransf2d = new PDeltaCrdTransf2d(crdTransfTag, jntOffsetI, jntOffsetJ, consistent);

    else if (strcmp(argv[1],"Corotational") == 0 && NDF == 3)
      crdTransf2d = new CorotCrdTransf2d(crdTransfTag, jntOffsetI, jntOffsetJ);

    else if (strcmp(argv[1],"Corotational") == 0 && NDF == 4)
      crdTransf2d = new CorotCrdTransfWarping2d(crdTransfTag, jntOffsetI, jntOffsetJ);

    else {
      opserr << "WARNING TclElmtBuilder - addGeomTransf - invalid Type\n";
      opserr << argv[1] << endln;
      return TCL_ERROR;
    }
    
    if (crdTransf2d == 0) {
      opserr << "WARNING TclElmtBuilder - addGeomTransf - ran out of memory to create geometric transformation object\n";
      return TCL_ERROR;
    }

    if (consistent && strcmp(argv[1],"PDelta") != 0 && strcmp(argv[1],"LinearWithPDelta") != 0)
      opserr << "WARNING geomTransf " << argv[1] << " - option -consistent is only used by PDelta; ignored\n";
    
    // add the transformation to the modelBuilder
    if (OPS_addCrdTransf(crdTransf2d) != true) {
      opserr << "WARNING TclElmtBuilder - addGeomTransf  - could not add geometric transformation to model Builder\n";
      return TCL_ERROR;
    }
  }

  else if  (NDM == 3 && NDF == 6) {
    int crdTransfTag;
    Vector vecxzPlane(3);                  // vector that defines local xz plane
    Vector jntOffsetI(3), jntOffsetJ(3);   // joint offsets in global coordinates
    
    if (argc < 6) {
      opserr << "WARNING insufficient arguments - want: geomTransf type? tag? vecxzPlaneX? vecxzPlaneY? vecxzPlaneZ?  <-jntOffset dXi? dYi? dZi? dXj? dYj? dZj? >\n";
      return TCL_ERROR;
    }
    
    int argi = 2;  
    if (Tcl_GetInt(interp, argv[argi++], &crdTransfTag) != TCL_OK) {	
      opserr << "WARNING invalid tag - want: geomTransf type? tag? vecxzPlaneX? vecxzPlaneY? vecxzPlaneZ?  <-jntOffset dXi? dYi? dZi? dXj? dYj? dZj? >\n";
      return  TCL_ERROR;
    }
    
    if (Tcl_GetDouble(interp, argv[argi++], &vecxzPlane(0)) != TCL_OK) {
      opserr << "WARNING invalid vecxzPlaneX - want: geomTransf type? tag? vecxzPlaneX? vecxzPlaneY? vecxzPlaneZ?  <-jntOffset dXi? dYi? dZi? dXj? dYj? dZj? >\n";
      return TCL_ERROR;
    }
    
    if (Tcl_GetDouble(interp, argv[argi++], &vecxzPlane(1)) != TCL_OK) {
      opserr << "WARNING invalid vecxzPlaneY - want: geomTransf type? tag? vecxzPlaneX? vecxzPlaneY? vecxzPlaneZ?  <-jntOffset dXi? dYi? dZi? dXj? dYj? dZj? >\n";
      return TCL_ERROR;
    }
    
    if (Tcl_GetDouble(interp, argv[argi++], &vecxzPlane(2)) != TCL_OK) {
      opserr << "WARNING invalid vecxzPlaneZ - want: geomTransf type? tag? vecxzPlaneX? vecxzPlaneY? vecxzPlaneZ?  <-jntOffset dXi? dYi? dZi? dXj? dYj? dZj? >\n";
      return TCL_ERROR;
    }
    
    // allow additional options at end of command
    int i;
    bool symmetric = false;   // -symmetric (CorotationalBattini only)
    bool consistent = false;  // -consistent (PDelta only)
    int xaraMethod = XaraWrapperCrdTransf::Rankin;  // -method (Xara only)
    bool xaraMethodGiven = false;
    
    while (argi != argc) {
      if (strcmp(argv[argi],"-method") == 0) {
	argi++;
	if (argi == argc || XaraWrapperCrdTransf::getMethod(argv[argi], xaraMethod) != 0) {
	  opserr << "WARNING geomTransf " << argv[1] << " - invalid -method";
	  if (argi != argc) opserr << " " << argv[argi];
	  opserr << " - want Linear, LinearIsometric, PDelta, Souza, Rankin, Battini, Crisfield, CrisfieldNonOrth, Spherical or Identity\n";
	  return TCL_ERROR;
	}
	xaraMethodGiven = true;
	argi++;
      }
      else if (strcmp(argv[argi],"-symmetric") == 0) {
	symmetric = true;
	argi++;
      }
      else if (strcmp(argv[argi],"-consistent") == 0) {
	consistent = true;
	argi++;
      }
      else if (strcmp(argv[argi],"-jntOffset") == 0) {
	argi++;
	for (i = 0; i < 3; i++) {
	  if (argi == argc || Tcl_GetDouble(interp, argv[argi++], &jntOffsetI(i)) != TCL_OK) {
	    opserr << "WARNING invalid jntOffset value - want: geomTransf type? tag? vecxzPlaneX? vecxzPlaneY? vecxzPlaneZ?  <-jntOffset dXi? dYi? dZi? dXj? dYj? dZj? >\n"; 
	    return TCL_ERROR;
	  }
	}
	
	for (i = 0; i < 3; i++) {
	  if (argi == argc || Tcl_GetDouble(interp, argv[argi++], &jntOffsetJ(i)) != TCL_OK) {
	    opserr << "WARNING invalid jntOffset value - want: geomTransf type? tag? vecxzPlaneX? vecxzPlaneY? vecxzPlaneZ?  <-jntOffset dXi? dYi? dZi? dXj? dYj? dZj? >\n";  
	    return TCL_ERROR;
	  }
	}
      }
      else {
	opserr << "WARNING bad command - want: geomTransf type? tag? vecxzPlaneX? vecxzPlaneY? vecxzPlaneZ?  <-jntOffset dXi? dYi? dZi? dXj? dYj? dZj? > "; 
	opserr << "invalid: " << argv[argi] << endln;
	return TCL_ERROR;
      }
    }
    
    // construct the transformation object
    
    CrdTransf *crdTransf3d;
    
    if (strcmp(argv[1],"Linear") == 0)
      crdTransf3d = new LinearCrdTransf3d(crdTransfTag, vecxzPlane, jntOffsetI, jntOffsetJ);
    
    else if (strcmp(argv[1],"PDelta") == 0 || strcmp(argv[1],"LinearWithPDelta") == 0)
      crdTransf3d = new PDeltaCrdTransf3d(crdTransfTag, vecxzPlane, jntOffsetI, jntOffsetJ, consistent);
    
    else if (strcmp(argv[1],"Corotational") == 0)
      crdTransf3d = new CorotCrdTransf3d(crdTransfTag, vecxzPlane, jntOffsetI, jntOffsetJ);

    else if (strcmp(argv[1],"CorotationalBattini") == 0)
      crdTransf3d = new Corot3DBattini(crdTransfTag, vecxzPlane, jntOffsetI, jntOffsetJ, symmetric);

    else if (strcmp(argv[1],"Xara") == 0)
      crdTransf3d = new XaraWrapperCrdTransf(crdTransfTag, vecxzPlane, jntOffsetI, jntOffsetJ, xaraMethod);
    
    else {
      opserr << "WARNING TclElmtBuilder - addGeomTransf - invalid Type\n";
      return TCL_ERROR;
    }
    
    if (crdTransf3d == 0) {
      opserr << "WARNING TclElmtBuilder - addGeomTransf - ran out of memory to create geometric transformation object\n";
      return TCL_ERROR;
    }

    if (symmetric && strcmp(argv[1],"CorotationalBattini") != 0 && strcmp(argv[1],"Corotational03") != 0)
      opserr << "WARNING geomTransf " << argv[1] << " - option -symmetric is only used by CorotationalBattini; ignored\n";

    if (xaraMethodGiven && strcmp(argv[1],"Xara") != 0)
      opserr << "WARNING geomTransf " << argv[1] << " - option -method is only used by Xara; ignored\n";

    if (consistent && strcmp(argv[1],"PDelta") != 0 && strcmp(argv[1],"LinearWithPDelta") != 0)
      opserr << "WARNING geomTransf " << argv[1] << " - option -consistent is only used by PDelta; ignored\n";
    
    // add the transformation to the modelBuilder
    if (OPS_addCrdTransf(crdTransf3d) != true) {
      opserr << "WARNING TclElmtBuilder - addGeomTransf  - could not add geometric transformation to model Builder\n";
      return TCL_ERROR;
    }
  }
  else {
    opserr << "WARNING NDM = " << NDM << " and NDF = " << NDF << "is incompatible with available frame elements\n";
    return TCL_ERROR;
  }
  
  //  Tcl_Free ((char *)argv);
  
  // if get here we have successfully created the element and added it to the domain
  
  return TCL_OK;
}
