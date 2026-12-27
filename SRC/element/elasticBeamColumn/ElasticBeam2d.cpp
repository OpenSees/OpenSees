/* ****************************************************************** **
**    Openers - Open System for Earthquake Engineering Simulation    **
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
                                                                        
// $Revision: 6715 $
// $Date: 2018-05-03 06:39:06 -0700 (Thu, 03 May 2018) $
// $URL: svn://peera.berkeley.edu/usr/local/svn/OpenSees/trunk/SRC/element/elasticBeamColumn/ElasticBeam2d.cpp $
                                                                        
                                                                        
// File: ~/model/ElasticBeam2d.C
//
// Written: fmk 11/95
// Revised:
//
// Purpose: This file contains the class definition for ElasticBeam2d.
// ElasticBeam2d is a 3d beam element. As such it can only
// connect to a node with 6-dof. 

#include <ElasticBeam2d.h>
#include <ElasticBeamCommon.h>
#include <ElementalLoad.h>

#include <Domain.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>

#include <CrdTransf.h>
#include <Damping.h>
#include <SectionForceDeformation.h>
#include <Information.h>
#include <Parameter.h>
#include <ElementResponse.h>
#include <Renderer.h>

#include <math.h>
#include <stdlib.h>
#include <elementAPI.h>
#include <string>
#include <ElementIter.h>

#include <map>

Matrix ElasticBeam2d::K(6,6);
Vector ElasticBeam2d::P(6);
Matrix ElasticBeam2d::kb(3,3);

void *OPS_ElasticBeam2d(const ID &info) {
    /*!
## OPS_ElasticBeam2D(const ID& info)

1. data needed for creating the element
     */
    int iData[3];
    bool section = false;
    int sectionTag = -1;
    double data[5]; data[3] = -1.0; data[4] = -1.0;
    int transfTag;
    double mass = 0.0, alpha = 0.0, depth = 0.0;
    int dampingTag = 0;
    Damping *theDamping = 0;
    int cMass = 0;
    int release = 0;
    int numData = 0;

    int ndm = OPS_GetNDM();
    int ndf = OPS_GetNDF();
    if (ndm != 2 || ndf != 3) {
        opserr << "ndm must be 2 and ndf must be 3\n";
        return 0;
    }

    // Read optional arguments first
    int numOptionalArgs = 0;
    int numArgs = OPS_GetNumRemainingInputArgs();
    while (OPS_GetNumRemainingInputArgs() > 0) {
      std::string type = OPS_GetString();
      if (type == "-alpha") {
	numOptionalArgs++;
	if (OPS_GetNumRemainingInputArgs() > 0) {
	  numData = 1;	  
	  if (OPS_GetDoubleInput(&numData, &alpha) < 0) {
	    opserr << "WARNING: failed to get alpha" << endln;
	    return 0;
	  }
	  numOptionalArgs++;
	}
      }
      else if (type == "-depth") {
	numOptionalArgs++;	
	if (OPS_GetNumRemainingInputArgs() > 0) {
	  numData = 1;
	  if (OPS_GetDoubleInput(&numData, &depth) < 0) {
	    opserr << "WARNING: failed to get depth" << endln;
	    return 0;
	  }
	  numOptionalArgs++;	  
	}
      }
      else if (type == "-release" || type == "-releasez") {
	numOptionalArgs++;	
	if (OPS_GetNumRemainingInputArgs() > 0) {
	  numData = 1;	  
	  if (OPS_GetIntInput(&numData, &release) < 0) {
	    opserr << "WARNING: failed to get release" << endln;
	    return 0;
	  }
	  numOptionalArgs++;	  
	}
      }
      else if (type == "-mass") {
	numOptionalArgs++;	
	if (OPS_GetNumRemainingInputArgs() > 0) {
	  numData = 1;	  
	  if (OPS_GetDoubleInput(&numData, &mass) < 0) {
	    opserr << "WARNING: failed to get mass" << endln;
	    return 0;
	  }
	  numOptionalArgs++;	  	  
	}
      }
      else if (type == "-cMass" || type == "cMass") {
	numOptionalArgs++;	
	cMass = 1;
      }
      else if (type == "-lMass" || type == "lMass") {
	numOptionalArgs++;	
	cMass = 0;
      }
      else if (type == "-damp") {
	numOptionalArgs++;	
	if(OPS_GetNumRemainingInputArgs() > 0) {
	  numData = 1;	  
	  if (OPS_GetIntInput(&numData,&dampingTag) < 0)
	    return 0;
	  numOptionalArgs++;	  
	  theDamping = OPS_getDamping(dampingTag);
	  if(theDamping == 0) {
	    opserr << "ElasticBeam2d - damping not found" << endln;
	    return 0;
	  }
	}
      }      
    }

    if (numArgs > 0) {
      OPS_ResetCurrentInputArg(-numArgs);
    }
    numArgs = numArgs - numOptionalArgs;

    /*!
2. for regular elements, which are not in a mesh,
to get element tag and node tags
    */
    if (info.Size() == 0) {
        if (numArgs < 5) {
            opserr << "insufficient "
                      "arguments:eleTag,iNode,jNode,<A,E,Iz>or<"
                      "sectionTag>,transfTag\n";
            return 0;
        }

        // inputs:
        int numData = 3;
        if (OPS_GetIntInput(&numData, &iData[0]) < 0) {
            opserr << "WARNING failed to read integers\n";
            return 0;
        }
	numArgs -= numData;
    }
    /*!
3. for regular elements and those in a mesh
to get element data
    */
    if (info.Size() == 0 || info(0) == 1) {
        if (numArgs == 4) {
            // Read A, E, Iz (and transf)
            numData = 3;
            if (OPS_GetDoubleInput(&numData, &data[0]) < 0) {
                opserr << "WARNING failed to read doubles\n";
                return 0;
            }
        }
	else if (numArgs == 6) {
            // Read A, E, Iz, G, Av (and transf)
            numData = 5;
            if (OPS_GetDoubleInput(&numData, &data[0]) < 0) {
                opserr << "WARNING failed to read doubles\n";
                return 0;
            }
        }
	else if (numArgs == 2) {
            // Read a section tag (and transf)
            numData = 1;
            if (OPS_GetIntInput(&numData, &sectionTag) < 0) {
                opserr << "WARNING sectionTag is not integer\n";
                return 0;
            }
            section = true;
        }
	else {
            opserr << "WARNING ElasticBeam2d: " << numArgs
                   << " arguments after the nodes (not counting options); expected"
                   << " <A E Iz transfTag>, <A E Iz G Av transfTag> or <secTag transfTag>\n";
            return 0;
        }

	numArgs -= numData;

        if (numArgs < 1) {
          opserr << "WARNING: transfTag is needed\n";
          return 0;
        }
        numData = 1;
        if (OPS_GetIntInput(&numData, &transfTag) < 0) {
            opserr << "WARNING transfTag is not integer\n";
            return 0;
        }
    }

    /*!
4. store data for a mesh
    */
    static std::map<int, Vector> meshdata;
    if (info.Size() > 0 && info(0) == 1) {
        if (info.Size() < 2) {
            opserr << "WARNING: need info -- inmesh, meshtag\n";
        }

        Vector &mdata = meshdata[info(1)];
        mdata.resize(13);
        mdata(0) = section;
        mdata(1) = sectionTag;
        mdata(2) = data[0];
        mdata(3) = data[1];
        mdata(4) = data[2];
        mdata(5) = transfTag;
        mdata(6) = mass;
        mdata(7) = alpha;
        mdata(8) = depth;
        mdata(9) = cMass;
        mdata(10) = release;
	mdata(11) = data[3];
	mdata(12) = data[4];	
        return &meshdata;

    } else if (info.Size() > 0 && info(0) == 2) {
        /*!
5. load data for a mesh
        */
        if (info.Size() < 5) {
            opserr << "WARNING: need info -- inmesh, meshtag, "
                      "eleTag, nd1, nd2\n";
            return 0;
        }

        Vector &mdata = meshdata[info(1)];
        mdata.resize(13);
        section = (bool) mdata(0);
        sectionTag = (int) mdata(1);
        data[0] = mdata(2);
        data[1] = mdata(3);
        data[2] = mdata(4);
	data[3] = mdata(11);
	data[4] = mdata(12);	
        transfTag = (int) mdata(5);
        mass = mdata(6);
        alpha = mdata(7);
        depth = mdata(8);
        cMass = (int) mdata(9);
        release = (int) mdata(10);

        iData[0] = info(2);
        iData[1] = info(3);
        iData[2] = info(4);
    }

    // check transf
    CrdTransf *theTransf = OPS_getCrdTransf(transfTag);
    if (theTransf == 0) {
        opserr << "coord transfomration not found\n";
        return 0;
    }

    if (section) {
        SectionForceDeformation *theSection =
            OPS_getSectionForceDeformation(sectionTag);
        if (theSection == 0) {
            opserr << "section not found\n";
            return 0;
        }
        return new ElasticBeam2d(iData[0], iData[1], iData[2],
                                 *theSection, *theTransf, alpha,
                                 depth, mass, cMass, release, theDamping);
    } else {
      return new ElasticBeam2d(iData[0], data[0], data[1], data[2], data[3], data[4],
                                 iData[1], iData[2], *theTransf,
                                 alpha, depth, mass, cMass, release, theDamping);
    }
}

int OPS_ElasticBeam2d(Domain& theDomain, const ID& elenodes, ID& eletags)
{
    if(OPS_GetNumRemainingInputArgs() < 4) {
	opserr<<"insufficient arguments:A,E,Iz,transfTag\n";
	return -1;
    }

    // inputs: 
    double data[3];
    int numData = 3;
    if(OPS_GetDoubleInput(&numData,&data[0]) < 0) return -1;

    numData = 1;
    int transfTag;
    if(OPS_GetIntInput(&numData,&transfTag) < 0) return -1;
    
    // options
    double mass = 0.0, alpha=0.0, depth=0.0;
    int dampingTag = 0;
    Damping *theDamping = 0;
    int cMass = 0;
    int release = 0;
    while(OPS_GetNumRemainingInputArgs() > 0) {
	std::string type = OPS_GetString();
	if(type == "-alpha") {
	    if(OPS_GetNumRemainingInputArgs() > 0) {
		if(OPS_GetDoubleInput(&numData,&alpha) < 0) return -1;
	    }
	} else if(type == "-depth") {
	    if(OPS_GetNumRemainingInputArgs() > 0) {
		if(OPS_GetDoubleInput(&numData,&depth) < 0) return -1;
	    }
	} else if(type == "-release" || type == "-releasez") {
	    if(OPS_GetNumRemainingInputArgs() > 0) {
		if(OPS_GetIntInput(&numData,&release) < 0) return -1;
	    }	    

	} else if(type == "-mass") {
	    if(OPS_GetNumRemainingInputArgs() > 0) {
		if(OPS_GetDoubleInput(&numData,&mass) < 0) return -1;
	    }
	} else if(type == "-cMass") {
	    cMass = 1;
	} else if(type == "-damp"){
	    if(OPS_GetNumRemainingInputArgs() > 0) {
        if(OPS_GetIntInput(&numData,&dampingTag) < 0) return 0;
		    theDamping = OPS_getDamping(dampingTag);
        if(theDamping == 0) {
	        opserr<<"damping not found\n";
	        return 0;
        }
	    }
	  }
    }

    // check transf
    CrdTransf* theTransf = OPS_getCrdTransf(transfTag);
    if(theTransf == 0) {
	opserr<<"coord transfomration not found\n";
	return -1;
    }

    // create elements
    ElementIter& theEles = theDomain.getElements();
    Element* theEle = theEles();
    int currTag = 0;
    if (theEle != 0) {
	currTag = theEle->getTag();
    }
    eletags.resize(elenodes.Size()/2);
    for (int i=0; i<elenodes.Size()/2; i++) {
	theEle = new ElasticBeam2d(--currTag,data[0],data[1],data[2],elenodes(2*i),elenodes(2*i+1),
				   *theTransf,alpha,depth,mass,cMass,release,theDamping);
	if (theEle == 0) {
	    opserr<<"WARNING: run out of memory for creating element\n";
	    return -1;
	}
	if (theDomain.addElement(theEle) == false) {
	    opserr<<"WARNING: failed to add element to domain\n";
	    delete theEle;
	    return -1;
	}
	eletags(i) = currTag;
    }

    return 0;
}

ElasticBeam2d::ElasticBeam2d()
  :Element(0,ELE_TAG_ElasticBeam2d), 
   A(0.0), E(0.0), I(0.0), G(0.0), Av(0.0), alpha(0.0), d(0.0), rho(0.0), cMass(0), release(0),
  Q(6), q(3), connectedExternalNodes(2), theCoordTransf(0),
  theDamping(0)
{
  // does nothing
  q0[0] = 0.0;
  q0[1] = 0.0;
  q0[2] = 0.0;

  p0[0] = 0.0;
  p0[1] = 0.0;
  p0[2] = 0.0;

  // set node pointers to NULL
  for (int i=0; i<2; i++)
    theNodes[i] = 0;      
}

ElasticBeam2d::ElasticBeam2d(int tag, double a, double e, double i, 
			     int Nd1, int Nd2, CrdTransf &coordTransf,
			     double Alpha, double depth, double r, int cm,
			     int rel, Damping *damping)
  :Element(tag,ELE_TAG_ElasticBeam2d), 
   A(a), E(e), I(i), G(-1), Av(-1), alpha(Alpha), d(depth), rho(r), cMass(cm), release(rel),
  Q(6), q(3), connectedExternalNodes(2), theCoordTransf(0),
  theDamping(0)
{
  connectedExternalNodes(0) = Nd1;
  connectedExternalNodes(1) = Nd2;
    
  theCoordTransf = coordTransf.getCopy2d();
    
  if (!theCoordTransf) {
    opserr << "ElasticBeam2d::ElasticBeam2d -- failed to get copy of coordinate transformation\n";
    exit(-1);
  }

  // Make no release if input not 0, 1, 2, or 3
  if (release < 0 || release > 3)
    release = 0;
  
  if (damping)
  {
    theDamping =(*damping).getCopy();
    
    if (!theDamping) {
      opserr << "ElasticBeam2d::ElasticBeam2d -- failed to get copy of damping\n";
      //exit(-1); // this is not a fatal error...
      theDamping = 0;
    }
  }

  q0[0] = 0.0;
  q0[1] = 0.0;
  q0[2] = 0.0;

  p0[0] = 0.0;
  p0[1] = 0.0;
  p0[2] = 0.0;

  // set node pointers to NULL
  theNodes[0] = 0;
  theNodes[1] = 0;
}

ElasticBeam2d::ElasticBeam2d(int tag, double a, double e, double i,
			     double g, double av,
			     int Nd1, int Nd2, CrdTransf &coordTransf,
			     double Alpha, double depth, double r, int cm,
			     int rel, Damping *damping)
  :Element(tag,ELE_TAG_ElasticBeam2d), 
   A(a), E(e), I(i), G(g), Av(av), alpha(Alpha), d(depth), rho(r), cMass(cm), release(rel),
  Q(6), q(3), connectedExternalNodes(2), theCoordTransf(0),
  theDamping(0)
{
  connectedExternalNodes(0) = Nd1;
  connectedExternalNodes(1) = Nd2;
    
  theCoordTransf = coordTransf.getCopy2d();
    
  if (!theCoordTransf) {
    opserr << "ElasticBeam2d::ElasticBeam2d -- failed to get copy of coordinate transformation\n";
    exit(-1);
  }

  // Make no release if input not 0, 1, 2, or 3
  if (release < 0 || release > 3)
    release = 0;
  
  if (damping)
  {
    theDamping =(*damping).getCopy();
    
    if (!theDamping) {
      opserr << "ElasticBeam2d::ElasticBeam2d -- failed to get copy of damping\n";
      //exit(-1); // this is not a fatal error...
      theDamping = 0;
    }
  }

  q0[0] = 0.0;
  q0[1] = 0.0;
  q0[2] = 0.0;

  p0[0] = 0.0;
  p0[1] = 0.0;
  p0[2] = 0.0;

  // set node pointers to NULL
  theNodes[0] = 0;
  theNodes[1] = 0;
}

ElasticBeam2d::ElasticBeam2d(int tag, int Nd1, int Nd2, SectionForceDeformation &section,  
			     CrdTransf &coordTransf, double Alpha, double depth, double r, int cm, int rel,
                 Damping *damping)
  :Element(tag,ELE_TAG_ElasticBeam2d), A(0.0), E(1.0), I(0.0), G(-1.0), Av(-1.0),
   alpha(Alpha), d(depth), rho(r), cMass(cm), release(rel),
  Q(6), q(3), connectedExternalNodes(2), theCoordTransf(0),
  theDamping(0)
{
  // Try to find E in the section
  const char *argv[1] = {"E"};
  int argc = 1;
  Parameter param;
  int ok = section.setParameter(argv, argc, param);
  if (ok >= 0)
    E = param.getValue();

  if (E == 0.0) {
    opserr << "ElasticBeam2d::ElasticBeam2d - E from section is zero, using E = 1" << endln;
    E = 1.0;
  }

  // Try to find G in the section
  argv[0] = {"G"};
  argc = 1;
  ok = section.setParameter(argv, argc, param);
  if (ok >= 0)
    G = param.getValue();

  if (G <= 0.0) {
	// This output gets annoying bc it's always there when you just want E,A,I
    //opserr << "ElasticBeam2d::ElasticBeam2d - G from section is zero, using G = -1 (no shear)" << endln;
    G = -1.0;
  }  
  
  const Matrix &sectTangent = section.getInitialTangent();
  const ID &sectCode = section.getType();
  for (int i=0; i<sectCode.Size(); i++) {
    int code = sectCode(i);
    switch(code) {
    case SECTION_RESPONSE_P:
      A = sectTangent(i,i)/E;
      break;
    case SECTION_RESPONSE_MZ:
      I = sectTangent(i,i)/E;
      break;
    case SECTION_RESPONSE_VY:
      Av = sectTangent(i,i)/G;
      break;      
    default:
      break;
    }
  }
  
  connectedExternalNodes(0) = Nd1;
  connectedExternalNodes(1) = Nd2;
  
  theCoordTransf = coordTransf.getCopy2d();
  
  if (!theCoordTransf) {
    opserr << "ElasticBeam2d::ElasticBeam2d -- failed to get copy of coordinate transformation\n";
    exit(-1);
  }

  // Make no release if input not 0, 1, 2, or 3
  if (release < 0 || release > 3)
    release = 0;
  
  if (damping)
  {
    theDamping =(*damping).getCopy();
    
    if (!theDamping) {
      opserr << "ElasticBeam2d::ElasticBeam2d -- failed to get copy of damping\n";
      //exit(-1); // Not a fatal error...
      theDamping = 0;
    }
  }

  q0[0] = 0.0;
  q0[1] = 0.0;
  q0[2] = 0.0;

  p0[0] = 0.0;
  p0[1] = 0.0;
  p0[2] = 0.0;

  // set node pointers to NULL
  theNodes[0] = 0;
  theNodes[1] = 0;      
}

ElasticBeam2d::~ElasticBeam2d()
{
  if (theCoordTransf) delete theCoordTransf;
  if (theDamping) delete theDamping;
}

int
ElasticBeam2d::getNumExternalNodes(void) const
{
    return 2;
}

const ID &
ElasticBeam2d::getExternalNodes(void) 
{
    return connectedExternalNodes;
}

Node **
ElasticBeam2d::getNodePtrs(void) 
{
  return theNodes;
}

int
ElasticBeam2d::getNumDOF(void)
{
    return 6;
}

void
ElasticBeam2d::setDomain(Domain *theDomain)
{
  if (theDomain == 0) {
    opserr << "ElasticBeam2d::setDomain -- Domain is null\n";
    exit(-1);
  }
    
    theNodes[0] = theDomain->getNode(connectedExternalNodes(0));
    theNodes[1] = theDomain->getNode(connectedExternalNodes(1));    
    
    if (theNodes[0] == 0) {
      opserr << "ElasticBeam2d::setDomain -- Node 1: " << connectedExternalNodes(0) << " does not exist\n";
      exit(-1);
    }
			      
    if (theNodes[1] == 0) {
      opserr << "ElasticBeam2d::setDomain -- Node 2: " << connectedExternalNodes(1) << " does not exist\n";
      exit(-1);
    }

    int dofNd1 = theNodes[0]->getNumberDOF();
    int dofNd2 = theNodes[1]->getNumberDOF();    
    
    if (dofNd1 != 3) {
      opserr << "ElasticBeam2d::setDomain -- Node 1: " << connectedExternalNodes(0) 
	     << " has incorrect number of DOF\n";
      exit(-1);
    }
    
    if (dofNd2 != 3) {
      opserr << "ElasticBeam2d::setDomain -- Node 2: " << connectedExternalNodes(1) 
	     << " has incorrect number of DOF\n";
      exit(-1);
    }
	
    this->DomainComponent::setDomain(theDomain);
    
    if (theCoordTransf->initialize(theNodes[0], theNodes[1]) != 0) {
	opserr << "ElasticBeam2d::setDomain -- Error initializing coordinate transformation\n";
	exit(-1);
    }
    
    if (theDamping && theDamping->setDomain(theDomain, 3)) {
	opserr << "ElasticBeam2d::setDomain -- Error initializing damping\n";
	exit(-1);
    }

    double L = theCoordTransf->getInitialLength();

    if (L == 0.0) {
      opserr << "ElasticBeam2d::setDomain -- Element has zero length\n";
      exit(-1);
    }
}

int
ElasticBeam2d::setDamping(Domain *theDomain, Damping *damping)
{
  if (theDomain && damping)
  {
    if (theDamping) delete theDamping;

    theDamping =(*damping).getCopy();
    
    if (!theDamping) {
      opserr << "ElasticBeam2d::setDamping -- failed to get copy of damping\n";
      return -1;
    }
    if (theDamping->setDomain(theDomain, 3)) {
      opserr << "ElasticBeam2d::setDamping -- Error initializing damping\n";
      return -2;
    }
  }
  
  return 0;
}

int
ElasticBeam2d::commitState()
{
  int retVal = 0;
  // call element commitState to do any base class stuff
  if ((retVal = this->Element::commitState()) != 0) {
    opserr << "ElasticBeam2d::commitState () - failed in base class";
  }    
  retVal += theCoordTransf->commitState();
  if (theDamping) retVal += theDamping->commitState();
  return retVal;
}

int
ElasticBeam2d::revertToLastCommit()
{
  int retVal = 0;
  retVal += theCoordTransf->revertToLastCommit();
  if (theDamping) retVal += theDamping->revertToLastCommit();
  return retVal;
}

int
ElasticBeam2d::revertToStart()
{
  int retVal = 0;
  retVal += theCoordTransf->revertToStart();
  if (theDamping) retVal += theDamping->revertToStart();
  return retVal;
}

int
ElasticBeam2d::update(void)
{
  return theCoordTransf->update();
}

const Matrix &
ElasticBeam2d::getTangentStiff(void)
{
  const Vector &v = theCoordTransf->getBasicTrialDisp();
  
  double L = theCoordTransf->getInitialLength();

  double EoverL   = E/L;
  double EAoverL  = A*EoverL;			// EA/L

  // determine q = kv + q0
  q(0) = EAoverL*v(0);
  kb.Zero();
  kb(0,0) = EAoverL;  
  if (release == 0) {
    double EIoverL2 = 2.0*I*EoverL;		// 2EI/L
    double EIoverL4 = 2.0*EIoverL2;		// 4EI/L
    if (G > 0 && Av > 0.0) {
      double a = 1 + 3*E*I/(G*Av*L*L);
      double b = 1 - 6*E*I/(G*Av*L*L);
      double B = 3*a/(4*a*a-b*b);
      double C = 3*b/(4*a*a-b*b);
      EIoverL4 *= B;
      EIoverL2 *= C;
    }
    q(1) = EIoverL4*v(1) + EIoverL2*v(2);
    q(2) = EIoverL2*v(1) + EIoverL4*v(2);
    kb(1,1) = kb(2,2) = EIoverL4;
    kb(2,1) = kb(1,2) = EIoverL2;    
  }
  if (release == 1) { // release I
    q(1) = 0.0;
    double EIoverL3 = 3.0*I*EoverL;
    if (G > 0 && Av > 0) {
      double a = 1 + 3*E*I/(G*Av*L*L);
      EIoverL3 /= a;
    }
    q(2) = EIoverL3*v(2);
    kb(2,2) = EIoverL3;
  }
  if (release == 2) { // release J
    q(2) = 0.0;
    double EIoverL3 = 3.0*I*EoverL;
    if (G > 0 && Av > 0) {
      double a = 1 + 3*E*I/(G*Av*L*L);
      EIoverL3 /= a;
    }    
    q(1) = EIoverL3*v(1);
    kb(1,1) = EIoverL3;
  }
  if (release == 3) { // both I and J
    q(1) = 0.0;
    q(2) = 0.0;
  }
  q(0) += q0[0];
  q(1) += q0[1];
  q(2) += q0[2];
  
  if(theDamping) kb *= theDamping->getStiffnessMultiplier();  

  return theCoordTransf->getGlobalStiffMatrix(kb, q);
}

const Matrix &
ElasticBeam2d::getInitialStiff(void)
{
  double L = theCoordTransf->getInitialLength();

  double EoverL   = E/L;
  double EAoverL  = A*EoverL;			// EA/L

  kb.Zero();
  kb(0,0) = EAoverL;
  if (release == 0) {
    double EIoverL2 = 2.0*I*EoverL;		// 2EI/L
    double EIoverL4 = 2.0*EIoverL2;		// 4EI/L
    if (G > 0 && Av > 0.0) {
      double a = 1 + 3*E*I/(G*Av*L*L);
      double b = 1 - 6*E*I/(G*Av*L*L);
      double B = 3*a/(4*a*a-b*b);
      double C = 3*b/(4*a*a-b*b);
      EIoverL4 *= B;
      EIoverL2 *= C;
    }    
    kb(1,1) = kb(2,2) = EIoverL4;
    kb(2,1) = kb(1,2) = EIoverL2;
  }
  if (release == 1) { // release I
    kb(2,2) = 3.0*I*EoverL;
    if (G > 0 && Av > 0) {
      double a = 1 + 3*E*I/(G*Av*L*L);
      kb(2,2) /= a;
    }    
  }
  if (release == 2) { // release J
    kb(1,1) = 3.0*I*EoverL;
    if (G > 0 && Av > 0) {
      double a = 1 + 3*E*I/(G*Av*L*L);
      kb(1,1) /= a;
    }   
  }
  
  if(theDamping) kb *= theDamping->getStiffnessMultiplier();  

  return theCoordTransf->getInitialGlobalStiffMatrix(kb);
}

const Matrix &
ElasticBeam2d::getMass(void)
{ 
    K.Zero();
    
    if (rho > 0.0)  {
        // get initial element length
        double L = theCoordTransf->getInitialLength();
        if (cMass == 0)  {
            // lumped mass matrix
            double m = 0.5*rho*L;
            K(0,0) = K(1,1) = K(3,3) = K(4,4) = m;
        } else  {
            // consistent mass matrix
            static Matrix ml(6,6);
            double m = rho*L/420.0;
            ml(0,0) = ml(3,3) = m*140.0;
            ml(0,3) = ml(3,0) = m*70.0;

            ml(1,1) = ml(4,4) = m*156.0;
            ml(1,4) = ml(4,1) = m*54.0;
            ml(2,2) = ml(5,5) = m*4.0*L*L;
            ml(2,5) = ml(5,2) = -m*3.0*L*L;
            ml(1,2) = ml(2,1) = m*22.0*L;
            ml(4,5) = ml(5,4) = -ml(1,2);
            ml(1,5) = ml(5,1) = -m*13.0*L;
            ml(2,4) = ml(4,2) = -ml(1,5);
            
            // transform local mass matrix to global system
            K = theCoordTransf->getGlobalMatrixFromLocal(ml);
        }
    }
    
    return K;
}

void 
ElasticBeam2d::zeroLoad(void)
{
  Q.Zero();

  q0[0] = 0.0;
  q0[1] = 0.0;
  q0[2] = 0.0;

  p0[0] = 0.0;
  p0[1] = 0.0;
  p0[2] = 0.0;

  mEB[0] = mEB[1] = 0.0;
  mT[0] = mT[1] = 0.0;
  nT = 0.0;

  return;
}

int 
ElasticBeam2d::addLoad(ElementalLoad *theLoad, double loadFactor)
{
  int type;
  const Vector &data = theLoad->getData(type, loadFactor);
  double L = theCoordTransf->getInitialLength();

  if (type == LOAD_TAG_Beam2dUniformLoad) {
    double wt = data(0)*loadFactor;  // Transverse (+ve upward)
    double wa = data(1)*loadFactor;  // Axial (+ve from node I to J)

    double V = 0.5*wt*L;
    double P = wa*L;

    // Reactions in basic system
    p0[0] -= P;
    p0[1] -= V;
    p0[2] -= V;

    // Fixed end forces in basic system
    q0[0] -= 0.5*P;
    double M = V*L/6.0; // wt*L*L/12
    double MI = -M;
    double MJ = M;
    mEB[0] += MI;  // for the DDM sensitivity of q0
    mEB[1] += MJ;
    elasticBeamEndMoments(MI, MJ, elasticBeamShearFactor(E, I, G, Av, L), release);
    q0[1] += MI;
    q0[2] += MJ;
  }
  else if (type == LOAD_TAG_BeamUniformMoment) {
    double mz = data(2)*loadFactor;  // About z

    // Reactions in basic system
    p0[1] += mz;
    p0[2] -= mz;

    // Fixed end forces in basic system
    //q0[1] -= 0.0;
    //q0[2] += 0.0;
  }
  else if (type == LOAD_TAG_Beam2dPartialUniformLoad) {
	// These equations should works for partial trapezoidal load
    double waa = data(2)*loadFactor;  // Axial
    double wab = data(3)*loadFactor;  // Axial
    double wya = data(0)*loadFactor;  // Transverse
    double wyb = data(1)*loadFactor;  // Transverse
    double a = data(4)*L;
    double b = data(5)*L;

	// auxiliary values
    double ba = b-a;
    double ba2 = pow(b, 2.0) - pow(a, 2.0);
    double ba3 = pow(b, 3.0) - pow(a, 3.0);
    double ba4 = pow(b, 4.0) - pow(a, 4.0);
    double ba5 = pow(b, 5.0) - pow(a, 5.0);
    double z1 = wya + (wya*a)/ba - (wyb*a)/ba;
    double wybpa = wya+wyb;
    double wybma = wyb-wya;
    double L2 = pow(L, 2.0);

    // equivalent nodal forces
    double Fyt = 0.5*wybpa*ba;
    double V2 = (1.0/L)*(wya*ba*(a+0.5*ba)+0.5*wybma*ba*(a+(2.0/3.0)*ba));
    double V1 = Fyt-V2;
    double M1 = (0.5*z1*ba2) + (wybma*ba3/(3.0*ba)) - (z1*ba3*2.0/(3.0*L)) - (wybma*ba4/(2.0*L*ba)) + (z1*ba4/(4.0*L2)) + (wybma*ba5/(5.0*L2*ba));
    double M2 = (-1.0*z1*ba3/(3.0*L)) - (wybma*ba4/(4.0*L*ba)) + (z1*ba4/(4.0*L2)) + (wybma*ba5/(5.0*L2*ba));
    mEB[0] -= M1;  // for the DDM sensitivity of q0 (q0 -= M below)
    mEB[1] -= M2;
    elasticBeamEndMoments(M1, M2, elasticBeamShearFactor(E, I, G, Av, L), release);
    double P = waa*ba + 0.5*(wab-waa)*ba;
    double PJ = (1.0/L)*(waa*ba*(a+0.5*ba)+0.5*(wab-waa)*ba*(a+(2.0/3.0)*ba));

    // Reactions in basic system
    p0[0] -= P;
    p0[1] -= V1;
    p0[2] -= V2;

    // Fixed end forces in basic system
    q0[0] -= PJ;
    q0[1] -= M1;
    q0[2] -= M2;
}

  else if (type == LOAD_TAG_Beam2dPointLoad) {
    double P = data(0)*loadFactor;
    double N = data(1)*loadFactor;
    double aOverL = data(2);

    if (aOverL < 0.0 || aOverL > 1.0)
      return 0;

    double a = aOverL*L;
    double b = L-a;

    // Reactions in basic system
    p0[0] -= N;
    double V1 = P*(1.0-aOverL);
    double V2 = P*aOverL;
    p0[1] -= V1;
    p0[2] -= V2;

    double L2 = 1.0/(L*L);
    double a2 = a*a;
    double b2 = b*b;

    // Fixed end forces in basic system
    q0[0] -= N*aOverL;
    double M1 = -a * b2 * P * L2;
    double M2 = a2 * b * P * L2;
    mEB[0] += M1;  // for the DDM sensitivity of q0
    mEB[1] += M2;
    elasticBeamEndMoments(M1, M2, elasticBeamShearFactor(E, I, G, Av, L), release);
    q0[1] += M1;
    q0[2] += M2;
  }
  
  else if (type == LOAD_TAG_Beam2dTempLoad) {
    if (alpha == 0.0) return 0;
    
    double Ttop1 = data(0)* loadFactor;
    double Tbot1 = data(1)* loadFactor;
    double Ttop2 = data(2)* loadFactor;
    double Tbot2 = data(3)* loadFactor;
        
    // fixed end forces due to a linear thermal load
    double dT1 = Ttop1-Tbot1;
    double dT = (Ttop2-Tbot2)-(Ttop1-Tbot1);
    double M1 = 0.0; double M2 = 0.0;
    if (d > 0.0) {
      double a = alpha/d;  // constant based on temp difference at top and bottom, 
      // coefficient of thermal expansion and beam depth

      if (release == 0) {
		M1 = a*E*I*(-dT1+(4.0/3.0)*dT); //Fixed End Moment end 1
		M2 = a*E*I*(dT1+(5.0/3.0)*dT); //Fixed End Moment end 2
		mT[0] += a*(-dT1+(4.0/3.0)*dT);  // for the DDM sensitivity of q0, p0
		mT[1] += a*(dT1+(5.0/3.0)*dT);
		double M1M2divL =(M1+M2)/L; // Fixed End Shear
		
		// Reactions in basic system
		//p0[0] += 0;
		p0[1] += M1M2divL;
		p0[2] -= M1M2divL;
		
		// Fixed end forces in basic system
		q0[1] += M1;
		q0[2] += M2;
      }
      if (release == 1) {
		double K1 = a*(Tbot1-Ttop1);
		double K2 = a*(Tbot2-Ttop2);	
		
		double M2 = -E*I*(K1/2+K2);
		q0[2] += M2;
		mT[1] += -(K1/2+K2); // DDM sensitivity
		
		double V = M2/L;
		p0[1] += V;
		p0[2] -= V;
      }
      if (release == 2) {
		double K1 = a*(Tbot1-Ttop1);
		double K2 = a*(Tbot2-Ttop2);	
		
		double M1 = E*I*(K1+K2/2);
		q0[1] += M1;
		mT[0] += K1+K2/2; // DDM sensitivity
		
		double V = M1/L;
		p0[1] += V;
		p0[2] -= V;
      }      
	}
	  
	double F = alpha*(((Ttop2+Ttop1)/2+(Tbot2+Tbot1)/2)/2)*E*A; // Fixed End Axial Force
    nT -= alpha*(((Ttop2+Ttop1)/2+(Tbot2+Tbot1)/2)/2);  // for the DDM sensitivity of q0

    // Fixed end axial force in basic system
    q0[0] -= F;
  }
  else {
    opserr << "ElasticBeam2d::addLoad()  -- load type unknown for element with tag: " << this->getTag() << endln;
    return -1;
  }

  return 0;
}

int
ElasticBeam2d::addInertiaLoadToUnbalance(const Vector &accel)
{
  if (rho == 0.0)
    return 0;

  // get R * accel from the nodes
  const Vector &Raccel1 = theNodes[0]->getRV(accel);
  const Vector &Raccel2 = theNodes[1]->getRV(accel);
	
  if (3 != Raccel1.Size() || 3 != Raccel2.Size()) {
    opserr << "ElasticBeam2d::addInertiaLoadToUnbalance matrix and vector sizes are incompatible\n";
    return -1;
  }
    
  // want to add ( - fact * M R * accel ) to unbalance
  if (cMass == 0)  {
    // take advantage of lumped mass matrix
    double L = theCoordTransf->getInitialLength();
    double m = 0.5*rho*L;

    Q(0) -= m * Raccel1(0);
    Q(1) -= m * Raccel1(1);

    Q(3) -= m * Raccel2(0);
    Q(4) -= m * Raccel2(1);
  } else  {
    // use matrix vector multip. for consistent mass matrix
    static Vector Raccel(6);
    for (int i=0; i<3; i++)  {
      Raccel(i)   = Raccel1(i);
      Raccel(i+3) = Raccel2(i);
    }
    Q.addMatrixVector(1.0, this->getMass(), Raccel, -1.0);
  }
  
  return 0;
}

const Vector &
ElasticBeam2d::getResistingForceIncInertia()
{	
  P = this->getResistingForce();
  
  if (theDamping) P += this->getDampingForce();
  
  // subtract external load P = P - Q
  //P.addVector(1.0, Q, -1.0);
  
  // add the damping forces if rayleigh damping
  if (alphaM != 0.0 || betaK != 0.0 || betaK0 != 0.0 || betaKc != 0.0)
    P.addVector(1.0, this->getRayleighDampingForces(), 1.0);
    
  if (rho == 0.0)
    return P;

  // add inertia forces from element mass
  const Vector &accel1 = theNodes[0]->getTrialAccel();
  const Vector &accel2 = theNodes[1]->getTrialAccel();    
  
  if (cMass == 0)  {
    // take advantage of lumped mass matrix
    double L = theCoordTransf->getInitialLength();
    double m = 0.5*rho*L;

    P(0) += m * accel1(0);
    P(1) += m * accel1(1);

    P(3) += m * accel2(0);
    P(4) += m * accel2(1);
  } else  {
    // use matrix vector multip. for consistent mass matrix
    static Vector accel(6);
    for (int i=0; i<3; i++)  {
      accel(i)   = accel1(i);
      accel(i+3) = accel2(i);
    }
    P.addMatrixVector(1.0, this->getMass(), accel, 1.0);
  }
  
  return P;
}


const Vector &
ElasticBeam2d::getResistingForce()
{
  theCoordTransf->update();
  
  const Vector &v = theCoordTransf->getBasicTrialDisp();
  double L = theCoordTransf->getInitialLength();

  double EoverL   = E/L;
  double EAoverL  = A*EoverL;			// EA/L
  
  // determine q = kv + q0
  q(0) = EAoverL*v(0);
  if (release == 0) {
    double EIoverL2 = 2.0*I*EoverL;		// 2EI/L
    double EIoverL4 = 2.0*EIoverL2;		// 4EI/L
    if (G > 0 && Av > 0.0) {
      double a = 1 + 3*E*I/(G*Av*L*L);
      double b = 1 - 6*E*I/(G*Av*L*L);
      double B = 3*a/(4*a*a-b*b);
      double C = 3*b/(4*a*a-b*b);
      EIoverL4 *= B;
      EIoverL2 *= C;
    }    
    q(1) = EIoverL4*v(1) + EIoverL2*v(2);
    q(2) = EIoverL2*v(1) + EIoverL4*v(2);
  }
  if (release == 1) {
    q(1) = 0.0;
    double EIoverL3 = 3.0*I*EoverL;
    if (G > 0 && Av > 0) {
      double a = 1 + 3*E*I/(G*Av*L*L);
      EIoverL3 /= a;
    }        
    q(2) = EIoverL3*v(2);
  }
  if (release == 2) {
    double EIoverL3 = 3.0*I*EoverL;
    if (G > 0 && Av > 0) {
      double a = 1 + 3*E*I/(G*Av*L*L);
      EIoverL3 /= a;
    }            
    q(1) = EIoverL3*v(1);
    q(2) = 0.0;
  }
  if (release == 3) {
    q(1) = 0.0;
    q(2) = 0.0;
  }
  
  q(0) += q0[0];
  q(1) += q0[1];
  q(2) += q0[2];
  
  if (theDamping) theDamping->update(q);

  // Vector for reactions in basic system
  Vector p0Vec(p0, 3);
  
  P = theCoordTransf->getGlobalResistingForce(q, p0Vec);
  if (rho != 0)
    P.addVector(1.0, Q, -1.0);

  return P;
}

const Vector &
ElasticBeam2d::getDampingForce()
{
  theCoordTransf->update();
  
  return theCoordTransf->getGlobalResistingForce(theDamping->getDampingForce(), Vector(3));
}

int
ElasticBeam2d::sendSelf(int cTag, Channel &theChannel)
{
  int res = 0;

    static Vector data(21);
    
    data(0) = A;
    data(1) = E; 
    data(2) = I;
    data(19) = G;
    data(20) = Av;
    data(3) = rho;
    data(4) = cMass;
    data(5) = this->getTag();
    data(6) = connectedExternalNodes(0);
    data(7) = connectedExternalNodes(1);
    data(8) = theCoordTransf->getClassTag();
    	
    int dbTag = theCoordTransf->getDbTag();
    
    if (dbTag == 0) {
      dbTag = theChannel.getDbTag();
      if (dbTag != 0)
	theCoordTransf->setDbTag(dbTag);
    }

    data(9) = dbTag;
    data(10) = alpha;
    data(11) = d;

    data(12) = alphaM;
    data(13) = betaK;
    data(14) = betaK0;
    data(15) = betaKc;
    data(16) = release;
    
    data(17) = 0;
    data(18) = 0;
    if (theDamping) {
      data(17) = theDamping->getClassTag();
      int dbTag = theDamping->getDbTag();
      if (dbTag == 0) {
        dbTag = theChannel.getDbTag();
        if (dbTag != 0)
	        theDamping->setDbTag(dbTag);
	    }
      data(18) = dbTag;
    }

    // Send the data vector
    res += theChannel.sendVector(this->getDbTag(), cTag, data);
    if (res < 0) {
      opserr << "ElasticBeam2d::sendSelf -- could not send data Vector\n";
      return res;
    }

    // Ask the CoordTransf to send itself
    res += theCoordTransf->sendSelf(cTag, theChannel);
    if (res < 0) {
      opserr << "ElasticBeam2d::sendSelf -- could not send CoordTransf\n";
      return res;
    }
    
    // Ask the Damping to send itself
    if (theDamping) {
      res += theDamping->sendSelf(cTag, theChannel);
      if (res < 0) {
        opserr << "ElasticBeam2d::sendSelf -- could not send Damping\n";
        return res;
      }
    }

    return res;
}

int
ElasticBeam2d::recvSelf(int cTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
    int res = 0;
	
    static Vector data(21);

    res += theChannel.recvVector(this->getDbTag(), cTag, data);
    if (res < 0) {
      opserr << "ElasticBeam2d::recvSelf -- could not receive data Vector\n";
      return res;
    }

    A = data(0);
    E = data(1); 
    I = data(2);
    G = data(19);
    Av = data(20);
    alpha = data(10);
    d = data(11);

    alphaM = data(12);
    betaK  = data(13);
    betaK0 = data(14);
    betaKc = data(15);
    release = (int)data(16);
    
    rho = data(3);
    cMass = (int)data(4);
    this->setTag((int)data(5));
    connectedExternalNodes(0) = (int)data(6);
    connectedExternalNodes(1) = (int)data(7);

    // Check if the CoordTransf is null; if so, get a new one
    int crdTag = (int)data(8);
    if (theCoordTransf == 0) {
      theCoordTransf = theBroker.getNewCrdTransf(crdTag);
      if (theCoordTransf == 0) {
	opserr << "ElasticBeam2d::recvSelf -- could not get a CrdTransf2d\n";
	exit(-1);
      }
    }
    
    // Check that the CoordTransf is of the right type; if not, delete
    // the current one and get a new one of the right type
    if (theCoordTransf->getClassTag() != crdTag) {
      delete theCoordTransf;
      theCoordTransf = theBroker.getNewCrdTransf(crdTag);
      if (theCoordTransf == 0) {
	opserr << "ElasticBeam2d::recvSelf -- could not get a CrdTransf2d\n";
	exit(-1);
      }
    }
	
    // Now, receive the CoordTransf
    theCoordTransf->setDbTag((int)data(9));
    res += theCoordTransf->recvSelf(cTag, theChannel, theBroker);
    if (res < 0) {
      opserr << "ElasticBeam2d::recvSelf -- could not receive CoordTransf\n";
      return res;
    }

    // Check if the Damping is null; if so, get a new one
    int dmpTag = (int)data(17);
    if (dmpTag) {
      if (theDamping == 0) {
        theDamping = theBroker.getNewDamping(dmpTag);
        if (theDamping == 0) {
          opserr << "ElasticBeam2d::recvSelf -- could not get a Damping\n";
          exit(-1);
        }
      }
    
      // Check that the Damping is of the right type; if not, delete
      // the current one and get a new one of the right type
      if (theDamping->getClassTag() != dmpTag) {
        delete theDamping;
        theDamping = theBroker.getNewDamping(dmpTag);
        if (theDamping == 0) {
          opserr << "ElasticBeam2d::recvSelf -- could not get a Damping\n";
          exit(-1);
        }
      }
    
      // Now, receive the Damping
      theDamping->setDbTag((int)data(18));
      res += theDamping->recvSelf(cTag, theChannel, theBroker);
      if (res < 0) {
        opserr << "ElasticBeam2d::recvSelf -- could not receive Damping\n";
        return res;
      }
    }
    else {
      if (theDamping) {
        delete theDamping;
        theDamping = 0;
      }
    }
    
    return res;
}

void
ElasticBeam2d::Print(OPS_Stream &s, int flag)
{
  // to update forces!
  this->getResistingForce();

  if (flag == -1) {
    int eleTag = this->getTag();
    s << "EL_BEAM\t" << eleTag << "\t";
    s << 0 << "\t" << 0 << "\t" << connectedExternalNodes(0) << "\t" << connectedExternalNodes(1) ;
    s << "0\t0.0000000\n";
  }

  if (flag == OPS_PRINT_CURRENTSTATE) {
    this->getResistingForce();
    s << "\nElasticBeam2d: " << this->getTag() << endln;
    s << "\tConnected Nodes: " << connectedExternalNodes ;
    s << "\tCoordTransf: " << theCoordTransf->getTag() << endln;
    s << "\tmass density:  " << rho << ", cMass: " << cMass << endln;
    s << "\talpha:  " << alpha << ", depth: " << d << endln;    
    s << "\trelease code:  " << release << endln;
    double P  = q(0);
    double M1 = q(1);
    double M2 = q(2);
    double L = theCoordTransf->getInitialLength();
    double V = (M1+M2)/L;
    s << "\tEnd 1 Forces (P V M): " << -P+p0[0]
      << " " << V+p0[1] << " " << M1 << endln;
    s << "\tEnd 2 Forces (P V M): " << P
      << " " << -V+p0[2] << " " << M2 << endln;
  }

  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << "\t\t\t{";
	s << "\"name\": " << this->getTag() << ", ";
	s << "\"type\": \"ElasticBeam2d\", ";
    s << "\"nodes\": [" << connectedExternalNodes(0) << ", " << connectedExternalNodes(1) << "], ";
	s << "\"E\": " << E << ", ";
	s << "\"A\": "<< A << ", ";
    s << "\"Iz\": "<< I << ", ";
    s << "\"massperlength\": "<< rho << ", ";
    s << "\"release\": "<< release << ", ";
    s << "\"crdTransformation\": \"" << theCoordTransf->getTag() << "\"}";
  }
}

int
ElasticBeam2d::displaySelf(Renderer &theViewer, int displayMode, float fact, const char **modes, int numMode)
{
  static Vector v1(3);
  static Vector v2(3);
  static Vector vp(3);

  theNodes[0]->getDisplayCrds(v1, fact, displayMode);
  theNodes[1]->getDisplayCrds(v2, fact, displayMode);

  float d1 = 0.0;
  float d2 = 0.0;
  float d3 = 0.0;

  int res = 0;

  if (displayMode > 0 && numMode == 0)
      res += theViewer.drawLine(v1, v2, d1, d1, this->getTag(), 0);
  else if (displayMode < 0)
      return theViewer.drawLine(v1, v2, 0.0, 0.0, this->getTag(), 0);

  if (numMode > 0) {
    // calculate q for potential need below
    this->getResistingForce();
    vp = theCoordTransf->getBasicTrialDisp();
  }
  
  for (int i=0; i<numMode; i++) {

    const char *theMode = modes[i];
    if (strcmp(theMode, "axialForce") == 0) {
      d1 = q(0); 
      res +=theViewer.drawLine(v1, v2, d1, d1, this->getTag(), i);
      
    } else if (strcmp(theMode, "endMoments") == 0) {

      d1 = q(1);
      d2 = q(2);
      static Vector delta(3); delta = v2-v1; delta/=20.;
      res += theViewer.drawPoint(v1+delta, d1, this->getTag(), i);
      res += theViewer.drawPoint(v2-delta, d2, this->getTag(), i);

    } else if (strcmp(theMode, "localForces") == 0) {
      d1 = q(0);
      d2 = q(1);
      d3 = q(2);
      static Vector delta(3); delta = v2-v1; delta/=20;
      res += theViewer.drawPoint(v1+delta, d2, this->getTag(), i);
      res += theViewer.drawPoint(v2-delta, d3, this->getTag(), i);
      res +=theViewer.drawLine(v1, v2, d1, d1, this->getTag(), i);

    } else if (strcmp(theMode, "axialDeformation") == 0) {
      d1 = vp(0); 
      res +=theViewer.drawLine(v1, v2, d1, d1, this->getTag(), i);
      
    } else if (strcmp(theMode, "endRotations") == 0) {

      d1 = vp(1);
      d2 = vp(2);
      static Vector delta(3); delta = v2-v1; delta/=20.;
      res += theViewer.drawPoint(v1+delta, d1, this->getTag(), i);
      res += theViewer.drawPoint(v2-delta, d2, this->getTag(), i);

    } else if (strcmp(theMode, "localDeformations") == 0) {
      d1 = vp(0);
      d2 = vp(1);
      d3 = vp(2);
      static Vector delta(3); delta = v2-v1; delta/=20;
      res += theViewer.drawPoint(v1+delta, d2, this->getTag(), i);
      res += theViewer.drawPoint(v2-delta, d3, this->getTag(), i);
      res +=theViewer.drawLine(v1, v2, d1, d1, this->getTag(), i);

    } else if (strcmp(theMode, "plasticDeformations") == 0) {
      d1 = 0.;
      d2 = 0.;
      d3 = 0.;
      static Vector delta(3); delta = v2-v1; delta/=20;
      res += theViewer.drawPoint(v1+delta, d2, this->getTag(), i);
      res += theViewer.drawPoint(v2-delta, d3, this->getTag(), i);
      res +=theViewer.drawLine(v1, v2, d1, d1, this->getTag(), i);
    }

  }    

  return res;
}

Response*
ElasticBeam2d::setResponse(const char **argv, int argc, OPS_Stream &output)
{

  Response *theResponse = 0;

  output.tag("ElementOutput");
  output.attr("eleType","ElasticBeam2d");
  output.attr("eleTag",this->getTag());
  output.attr("node1",connectedExternalNodes[0]);
  output.attr("node2",connectedExternalNodes[1]);

    // global forces
  if (strcmp(argv[0],"force") == 0 || strcmp(argv[0],"forces") == 0 ||
      strcmp(argv[0],"globalForce") == 0 || strcmp(argv[0],"globalForces") == 0) {

    output.tag("ResponseType","Px_1");
    output.tag("ResponseType","Py_1");
    output.tag("ResponseType","Mz_1");
    output.tag("ResponseType","Px_2");
    output.tag("ResponseType","Py_2");
    output.tag("ResponseType","Mz_2");

    theResponse =  new ElementResponse(this, 2, P);
  
  // local forces
  }    else if (strcmp(argv[0],"localForce") == 0 || strcmp(argv[0],"localForces") == 0) {

    output.tag("ResponseType","N_1");
    output.tag("ResponseType","V_1");
    output.tag("ResponseType","M_1");
    output.tag("ResponseType","N_2");
    output.tag("ResponseType","V_2");
    output.tag("ResponseType","M_2");
    
    theResponse = new ElementResponse(this, 3, P);

  // basic forces
  }    else if (strcmp(argv[0],"basicForce") == 0 || strcmp(argv[0],"basicForces") == 0) {

    output.tag("ResponseType","N");
    output.tag("ResponseType","M_1");
    output.tag("ResponseType","M_2");
    
    theResponse = new ElementResponse(this, 4, Vector(3));

  }
  // basic stiffness -
  else if (strcmp(argv[0],"basicStiffness") == 0) {
    
    output.tag("ResponseType","N");
    output.tag("ResponseType","M1");
    output.tag("ResponseType","M2");
    
    theResponse =  new ElementResponse(this, 19, Matrix(3,3));
    
  // global damping forces
  }    else if (theDamping && (strcmp(argv[0],"globalDampingForce") == 0 || strcmp(argv[0],"globalDampingForces") == 0)) {

    output.tag("ResponseType","Px_1");
    output.tag("ResponseType","Py_1");
    output.tag("ResponseType","Mz_1");
    output.tag("ResponseType","Px_2");
    output.tag("ResponseType","Py_2");
    output.tag("ResponseType","Mz_2");
    
    theResponse = new ElementResponse(this, 21, P);

  // basic damping forces
  }    else if (theDamping && (strcmp(argv[0],"localDampingForce") == 0 || strcmp(argv[0],"localDampingForces") == 0)) {

    output.tag("ResponseType","N_1");
    output.tag("ResponseType","V_1");
    output.tag("ResponseType","M_1");
    output.tag("ResponseType","N_2");
    output.tag("ResponseType","V_2");
    output.tag("ResponseType","M_2");
    
    theResponse = new ElementResponse(this, 22, P);

  // basic damping forces
  }    else if (theDamping && (strcmp(argv[0],"basicDampingForce") == 0 || strcmp(argv[0],"basicDampingForces") == 0)) {

    output.tag("ResponseType","N");
    output.tag("ResponseType","M_1");
    output.tag("ResponseType","M_2");
    
    theResponse = new ElementResponse(this, 23, Vector(3));

  // rayleigh damping forces
  }    else if (strcmp(argv[0],"RayleighForces") == 0 || strcmp(argv[0],"rayleighForces") == 0) {

    output.tag("ResponseType","Px_1");
    output.tag("ResponseType","Py_1");
    output.tag("ResponseType","Mz_1");
    output.tag("ResponseType","Px_2");
    output.tag("ResponseType","Py_2");
    output.tag("ResponseType","Mz_2");

    theResponse =  new ElementResponse(this, 6, P);

    // deformations
  }  else if (strcmp(argv[0],"deformatons") == 0 || 
	      strcmp(argv[0],"basicDeformations") == 0 ||
	      strcmp(argv[0],"basicDeformation") == 0) {
    
    output.tag("ResponseType","eps");
    output.tag("ResponseType","theta1");
    output.tag("ResponseType","theta2");
    theResponse = new ElementResponse(this, 5, Vector(3));
  
  // chord rotation -
  } else if (strcmp(argv[0],"chordRotation") == 0 || strcmp(argv[0],"chordDeformation") == 0) {

    output.tag("ResponseType","eps");
    output.tag("ResponseType","theta1");
    output.tag("ResponseType","theta2");

    theResponse =  new ElementResponse(this, 5, Vector(3));
  }
  output.endTag(); // ElementOutput

  if (theResponse == 0)
    theResponse = theCoordTransf->setResponse(argv, argc, output);
  
  return theResponse;
}

int
ElasticBeam2d::getResponse (int responseID, Information &eleInfo)
{
  double N, M1, M2, V;
  double L = theCoordTransf->getInitialLength();
  static Vector Sd(3);
  static Matrix kb(3,3);
  
  this->getResistingForce();

  switch (responseID) {
  case 1: // stiffness
    return eleInfo.setMatrix(this->getTangentStiff());
    
  case 2: // global forces
    return eleInfo.setVector(this->getResistingForce());
    
  case 3: // local forces
    // Axial
    N = q(0);
    P(3) =  N;
    P(0) = -N+p0[0];
    // Moment
    M1 = q(1);
    M2 = q(2);
    P(2) = M1;
    P(5) = M2;
    // Shear
    V = (M1+M2)/L;
    P(1) =  V+p0[1];
    P(4) = -V+p0[2];
    return eleInfo.setVector(P);
    
  case 4: // basic forces
    return eleInfo.setVector(q);

  case 5:
    return eleInfo.setVector(theCoordTransf->getBasicTrialDisp());

  case 6: // global rayleigh damping forces
    return eleInfo.setVector(this->getRayleighDampingForces());

  case 19: // basic stiffness
    kb.Zero();
    kb(0,0) = E*A/L;
    if (release == 0) {
      kb(1,1) = kb(2,2) = 4*E*I/L;
      kb(1,2) = kb(2,1) = 2*E*I/L;
    }
    if (release == 1)
      kb(2,2) = 3*E*I/L;
    if (release == 2)
      kb(1,1) = 3*E*I/L;    
    return eleInfo.setMatrix(kb);
    
  case 21: // global damping forces
    return eleInfo.setVector(this->getDampingForce());

  case 22: // local damping forces
    
    Sd = theDamping->getDampingForce();

    // Axial
    N = Sd(0);
    P(3) =  N;
    P(0) = -N;
    // Moment
    M1 = Sd(1);
    M2 = Sd(2);
    P(2) = M1;
    P(5) = M2;
    // Shear
    V = (M1+M2)/L;
    P(1) =  V;
    P(4) = -V;
    return eleInfo.setVector(P);

  case 23: // basic damping forces
    
    return eleInfo.setVector(theDamping->getDampingForce());

  default:
    return -1;
  }
}

int
ElasticBeam2d::setParameter(const char **argv, int argc, Parameter &param)
{
  if (argc < 1)
    return -1;

  // E of the beam interior
  if (strcmp(argv[0],"E") == 0) {
    param.setValue(E);
    return param.addObject(1, this);
  }
  // A of the beam interior
  if (strcmp(argv[0],"A") == 0) {
    param.setValue(A);
    return param.addObject(2, this);
  }
  // I of the beam interior
  if (strcmp(argv[0],"I") == 0) {
    param.setValue(I);
    return param.addObject(3, this);
  }
  // G of the beam interior
  if (strcmp(argv[0],"G") == 0) {
    param.setValue(G);
    return param.addObject(6, this);
  }
  // Av of the beam interior
  if (strcmp(argv[0],"Av") == 0) {
    param.setValue(Av);
    return param.addObject(7, this);
  }  
  // mass per length
  if (strcmp(argv[0],"rho") == 0) {
    param.setValue(rho);
    return param.addObject(4, this);
  }
  // moment release
  if (strcmp(argv[0],"release") == 0) {
    param.setValue(release);
    return param.addObject(5, this);
  }  

  // damping
  if (strstr(argv[0], "damp") != 0) {

    if (argc < 2 || !theDamping)
      return -1;

    return theDamping->setParameter(&argv[1], argc-1, param);
  }
    
  return -1;
}

int
ElasticBeam2d::updateParameter (int parameterID, Information &info)
{
	switch (parameterID) {
	case -1:
		return -1;
	case 1:
		E = info.theDouble;
		return 0;
	case 2:
		A = info.theDouble;
		return 0;
	case 3:
		I = info.theDouble;
		return 0;
	case 6:
		G = info.theDouble;
		return 0;
	case 7:
		Av = info.theDouble;
		return 0;				
	case 4:
		rho = info.theDouble;
		return 0;
	case 5:
	  release = (int)info.theDouble;
	  if (release < 0 || release > 3)
	    release = 0;
		return 0;				
	default:
		return -1;
	}
}


// AddingSensitivity:BEGIN /////////////////////////////////////////////
//
// DDM sensitivity with respect to the element parameters set by
// setParameter(): E (id 1), A (2), I (3), rho (4), G (6) and Av (7).
// The element is linear elastic, so the conditional derivative of the basic
// forces is dq = dkb*v + dq0 and there is no history to commit.  The
// sensitivity of inertia loads from rho is added by EarthquakePattern.  Not
// included: sensitivity of node coordinates (shape sensitivity).

int
ElasticBeam2d::activateParameter(int passedParameterID)
{
  parameterID = passedParameterID;

  return 0;
}

static bool
isStiffnessParameter(int id)
{
  return id == 1 || id == 2 || id == 3 || id == 6 || id == 7;
}

bool
ElasticBeam2d::getBasicStiffSensitivity(Matrix &dkb)
{
  dkb.Zero();

  if (!isStiffnessParameter(parameterID))
    return false;

  double L = theCoordTransf->getInitialLength();

  // axial stiffness EA/L
  if (parameterID == 1)
    dkb(0,0) = A/L;
  else if (parameterID == 2)
    dkb(0,0) = E/L;

  // derivative of EI
  double EI = E*I;
  double dEI = 0.0;
  if (parameterID == 1)
    dEI = I;
  else if (parameterID == 3)
    dEI = E;

  // shear factor psi = 3EI/(G Av L^2), as in getInitialStiff(); a = 1 + psi
  bool shear = (G > 0 && Av > 0.0);
  double psi = 0.0, dpsi = 0.0;
  if (shear) {
    double GAvL2 = G*Av*L*L;
    psi = 3.0*EI/GAvL2;
    switch (parameterID) {
    case 1: dpsi = 3.0*I/GAvL2; break;
    case 3: dpsi = 3.0*E/GAvL2; break;
    case 6: dpsi = -psi/G; break;
    case 7: dpsi = -psi/Av; break;
    default: break;
    }
  }

  if (release == 0) {
    // k11 = 4EI/L*B, k12 = 2EI/L*C, B = 3a/(4a^2-b^2), C = 3b/(4a^2-b^2),
    // a = 1 + psi, b = 1 - 2psi (B = C = 1 without shear)
    double B = 1.0, C = 1.0, dB = 0.0, dC = 0.0;
    if (shear) {
      double a = 1.0 + psi;
      double b = 1.0 - 2.0*psi;
      double D = 4.0*a*a - b*b;
      double dD = 8.0*a + 4.0*b;  // d/dpsi, with da = 1, db = -2
      B = 3.0*a/D;
      C = 3.0*b/D;
      dB = (3.0*D - 3.0*a*dD)/(D*D)*dpsi;
      dC = (-6.0*D - 3.0*b*dD)/(D*D)*dpsi;
    }
    dkb(1,1) = dkb(2,2) = 4.0/L*(dEI*B + EI*dB);
    dkb(1,2) = dkb(2,1) = 2.0/L*(dEI*C + EI*dC);
  }
  else if (release == 1 || release == 2) {
    // k = 3EI/L/a
    double a = 1.0 + psi;
    double dk = 3.0/L*(dEI/a - EI*dpsi/(a*a));
    if (release == 1)
      dkb(2,2) = dk;
    else
      dkb(1,1) = dk;
  }

  return true;
}

void
ElasticBeam2d::getFixedEndForceSensitivity(Vector &dq0, Vector &dp0)
{
  dq0.Zero();
  dp0.Zero();

  if (!isStiffnessParameter(parameterID))
    return;

  double L = theCoordTransf->getInitialLength();

  // Transverse loads: q0 = map(mEB; phi, release), see elasticBeamEndMoments()
  // in ElasticBeamCommon.h, with phi = 12EI/(G Av L^2)
  double phi = elasticBeamShearFactor(E, I, G, Av, L);
  if (phi != 0.0 && (mEB[0] != 0.0 || mEB[1] != 0.0)) {
    double dphi = 0.0;
    double GAvL2 = G*Av*L*L;
    switch (parameterID) {
    case 1: dphi = 12.0*I/GAvL2; break;
    case 3: dphi = 12.0*E/GAvL2; break;
    case 6: dphi = -phi/G; break;
    case 7: dphi = -phi/Av; break;
    default: break;
    }

    double MIe = mEB[0], MJe = mEB[1];
    double MI = (MIe + 0.5*phi*(MIe - MJe))/(1.0 + phi);
    double MJ = (MJe + 0.5*phi*(MJe - MIe))/(1.0 + phi);
    double dMI = -0.5*(MIe + MJe)/((1.0 + phi)*(1.0 + phi));
    double dMJ = dMI;
    double c = (2.0 - phi)/(4.0 + phi);      // carry-over factor
    double dc = -6.0/((4.0 + phi)*(4.0 + phi));
    switch (release) {
    case 1:
      dMJ = dMJ - dc*MI - c*dMI;
      dMI = 0.0;
      break;
    case 2:
      dMI = dMI - dc*MJ - c*dMJ;
      dMJ = 0.0;
      break;
    case 3:
      dMI = dMJ = 0.0;
      break;
    default:
      break;
    }
    dq0(1) += dMI*dphi;
    dq0(2) += dMJ*dphi;
  }

  // Temperature loads: q0(1:2) += E*I*mT, p0 from (M1+M2)/L, q0(0) += E*A*nT
  double dEI = (parameterID == 1) ? I : (parameterID == 3) ? E : 0.0;
  double dEA = (parameterID == 1) ? A : (parameterID == 2) ? E : 0.0;
  if (dEI != 0.0) {
    double dM1 = dEI*mT[0];
    double dM2 = dEI*mT[1];
    dq0(1) += dM1;
    dq0(2) += dM2;
    dp0(1) += (dM1 + dM2)/L;
    dp0(2) -= (dM1 + dM2)/L;
  }
  dq0(0) += dEA*nT;
}

const Vector &
ElasticBeam2d::getResistingForceSensitivity(int gradNumber)
{
  static Matrix dkb(3,3);
  static Vector dq(3);
  static Vector dp0(3);

  P.Zero();
  if (!this->getBasicStiffSensitivity(dkb))
    return P;

  theCoordTransf->update();
  const Vector &v = theCoordTransf->getBasicTrialDisp();
  this->getFixedEndForceSensitivity(dq, dp0);
  dq.addMatrixVector(1.0, dkb, v, 1.0);

  P = theCoordTransf->getGlobalResistingForce(dq, dp0);

  return P;
}

const Matrix &
ElasticBeam2d::getTangentStiffSensitivity(int gradNumber)
{
  static Matrix dkb(3,3);
  static Vector dq(3);
  static Vector dp0(3);

  if (!this->getBasicStiffSensitivity(dkb)) {
    K.Zero();
    return K;
  }

  // the global stiffness is linear in (kb, q), so its derivative follows
  // from the derivatives of both
  const Vector &v = theCoordTransf->getBasicTrialDisp();
  this->getFixedEndForceSensitivity(dq, dp0);
  dq.addMatrixVector(1.0, dkb, v, 1.0);

  // as in getTangentStiff(), the damping multiplier scales kb but not q
  if (theDamping)
    dkb *= theDamping->getStiffnessMultiplier();

  return theCoordTransf->getGlobalStiffMatrix(dkb, dq);
}

const Matrix &
ElasticBeam2d::getInitialStiffSensitivity(int gradNumber)
{
  static Matrix dkb(3,3);

  if (!this->getBasicStiffSensitivity(dkb)) {
    K.Zero();
    return K;
  }

  if (theDamping)
    dkb *= theDamping->getStiffnessMultiplier();

  return theCoordTransf->getInitialGlobalStiffMatrix(dkb);
}

const Matrix &
ElasticBeam2d::getCommittedStiffSensitivity(int gradNumber)
{
  // sensitivities are computed for a converged (committed) state
  return this->getTangentStiffSensitivity(gradNumber);
}

const Matrix &
ElasticBeam2d::getMassSensitivity(int gradNumber)
{
  if (parameterID != 4) {
    K.Zero();
    return K;
  }

  // the mass matrix is linear in rho: dM/drho = M(rho = 1)
  double rhoCommitted = rho;
  rho = 1.0;
  const Matrix &dM = this->getMass();
  rho = rhoCommitted;

  return dM;
}

int
ElasticBeam2d::commitSensitivity(int gradNumber, int numGrads)
{
  // linear elastic element: no history variables
  return 0;
}
// AddingSensitivity:END ///////////////////////////////////////////////
