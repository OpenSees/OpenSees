/* ******************************************************************
***
**    OpenSees - Open System for Earthquake
*Engineering Simulation **
**          Pacific Earthquake Engineering
*Research Center **
** **
** **
** (C) Copyright 2001, The Regents of the
*University of California **
** All Rights Reserved. **
** **
** Commercial use of this program without express
*permission of the **
** University of California, Berkeley, is strictly
*prohibited.  See **
** file 'COPYRIGHT'  in main directory for
*information on usage and **
** redistribution,  and for a DISCLAIMER OF ALL
*WARRANTIES. **
** **
** Developed by: **
**   Frank McKenna (fmckenna@ce.berkeley.edu) **
**   Gregory L. Fenves (fenves@ce.berkeley.edu) **
**   Filip C. Filippou (filippou@ce.berkeley.edu)
***
** **
** Reliability module developed by: **
**   Terje Haukaas (haukaas@ce.berkeley.edu) **
**   Armen Der Kiureghian (adk@ce.berkeley.edu) **
** **
** ******************************************************************
*/

//
// Written by:
// Minjie Zhu (zhum@oregonstate.edu)
//

#include <Parameter.h>
#include <PythonEvaluator.h>
#include <RandomVariablePositionerIter.h>
#include <Vector.h>
#include <elementAPI.h>
#include <stdlib.h>
#include <string.h>

#include <string>

// Python stable ABI (abi3): PyRun_SimpleString/PyRun_String are not in the
// limited C API, so use equivalents built from Py_CompileString + PyEval_EvalCode.

// like PyRun_SimpleString: run in __main__, print any exception, 0 ok / -1 error
static int ops_PyRunSimpleString(const char *cmd)
{
    PyObject *py_main = PyImport_AddModule("__main__");   // borrowed
    if (py_main == NULL) {
        PyErr_Print();
        return -1;
    }
    PyObject *py_dict = PyModule_GetDict(py_main);       // borrowed
    PyObject *code = Py_CompileString(cmd, "<string>", Py_file_input);
    if (code == NULL) {
        PyErr_Print();
        return -1;
    }
    PyObject *res = PyEval_EvalCode(code, py_dict, py_dict);
    Py_DECREF(code);
    if (res == NULL) {
        PyErr_Print();
        return -1;
    }
    Py_DECREF(res);
    return 0;
}

// like PyRun_String: returns new reference, or NULL with exception set
static PyObject *ops_PyRunString(const char *str, int start, PyObject *globals, PyObject *locals)
{
    PyObject *code = Py_CompileString(str, "<string>", start);
    if (code == NULL)
        return NULL;
    PyObject *res = PyEval_EvalCode(code, globals, locals);
    Py_DECREF(code);
    return res;
}

PythonEvaluator::PythonEvaluator(
    ReliabilityDomain *passedReliabilityDomain,
    Domain *passedOpenSeesDomain, const char *passed_fileName)
    : FunctionEvaluator(),
      theReliabilityDomain(passedReliabilityDomain),
      theOpenSeesDomain(passedOpenSeesDomain),
      current_val(0),
      moduleName() {
    theExpression = 0;
    int exprLen = strlen(passed_fileName);
    fileName = new char[exprLen + 1];
    strcpy(fileName, passed_fileName);
}

PythonEvaluator::PythonEvaluator(
    ReliabilityDomain *passedReliabilityDomain,
    Domain *passedOpenSeesDomain)
    : FunctionEvaluator(),
      theReliabilityDomain(passedReliabilityDomain),
      theOpenSeesDomain(passedOpenSeesDomain),
      current_val(0),
      moduleName() {
    theExpression = 0;
    fileName = 0;
}

PythonEvaluator::~PythonEvaluator() {
    if (theExpression != 0) delete[] theExpression;
    if (fileName != 0) delete[] fileName;
}

int PythonEvaluator::setVariables() {
    // get module dict
    auto res = loadModuleDict();
    auto *pymodule = res[0];
    auto *moduleDict = res[1];
    if (moduleDict == NULL) {
        opserr << "WARNING: module opensees dict is "
                  "not available\n";
        return -1;
    }

    // get parameter variable
    PyObject *params =
        PyDict_GetItemString(moduleDict, "OpenSeesParameter");
    if (params == NULL) {
        opserr << "WARNING: variable OpenSeesParameter "
                  "is not defined in "
                  "module opensees\n ";
        return -1;
    }

    // clear parameter dict
    PyDict_Clear(params);

    // Set values of parameters in the Python
    // interpreter
    int nparam = theOpenSeesDomain->getNumParameters();
    for (int i = 0; i < nparam; i++) {
        Parameter *theParam = theOpenSeesDomain->getParameterFromIndex(i);
        int paramTag = theParam->getTag();

        // now get parameter values directly
        double xval = theParam->getValue();

        // put existing parameters
        PyObject *key = PyLong_FromLong(paramTag);
        if (key == NULL) {
            opserr << "WARNING: failed to create "
                      "parameter key\n";
            return -1;
        }
        PyObject *val = PyFloat_FromDouble(xval);
        if (val == NULL) {
            opserr << "WARNING: failed to create "
                      "parameter value\n";
            return -1;
        }
        if (PyDict_SetItem(params, key, val) < 0) {
            opserr << "WARNING: failed to set "
                      "parameter in Python\n";
            Py_DECREF(key);
            Py_DECREF(val);
            return -1;
        }
        Py_DECREF(key);
        Py_DECREF(val);
    }

    // clean up
    Py_DECREF(pymodule);

    return 0;
}

int PythonEvaluator::setExpression(const char *passedExpression) {
    if (theExpression != 0) delete[] theExpression;

    int exprLen = strlen(passedExpression);
    theExpression = new char[exprLen + 1];
    strcpy(theExpression, passedExpression);

    return 0;
}

int PythonEvaluator::addToExpression(const char *in) { return 0; }

double PythonEvaluator::evaluateExpression() {
    if (theExpression == 0) {
        opserr << "PythonEvaluator::evaluateExpression "
                  "-- must set the "
                  "expression before trying ";
        opserr << "to evaluate" << endln;
        return -1;
    }

    // add imports
    if (moduleName == "opensees") {
        ops_PyRunSimpleString("import opensees");
        ops_PyRunSimpleString("import opensees as ops");
    } else {
        ops_PyRunSimpleString("import openseespy.opensees as ops");
        ops_PyRunSimpleString("import openseespy.opensees as opensees");
    }
    ops_PyRunSimpleString("from math import *");
    ops_PyRunSimpleString("import math");
    ops_PyRunSimpleString("par = opensees.OpenSeesParameter");

    // run the string and get results
    PyObject *py_main, *py_dict;
    py_main = PyImport_AddModule("__main__");
    if (py_main == NULL) {
        opserr << "WARNING: cannot add module "
                  "__main__\n";
        return -1;
    }
    py_dict = PyModule_GetDict(py_main);
    if (py_main == NULL) {
        opserr << "WARNING: cannot get dict of "
                  "module __main__\n";
        return -1;
    }
    PyObject *PyRes =
        ops_PyRunString(theExpression, Py_eval_input, py_dict, py_dict);

    if (PyRes == NULL) {
        opserr << "WARNING: "
                  "PythonEvaluator::"
                  "evaluateExpression -- "
                  "expression \""
               << theExpression;
        opserr << "\" had some errors.\n";
        opserr << "Note: use par[paramTag] to access "
                  "to parameters\n";
        opserr << "Note: all math.* functions are "
                  "directly available "
                  "with or "
                  "without prefix math.\n";
        return -1;
    }

    // get results
    if (PyLong_Check(PyRes)) {
        current_val = PyLong_AsLong(PyRes);
    } else if (PyFloat_Check(PyRes)) {
        current_val = PyFloat_AsDouble(PyRes);
    } else {
        current_val = 0.0;
    }

    this->incrementEvaluations();
    return current_val;
}

int PythonEvaluator::runAnalysis() {
    // Let's just make a direct call since we have
    // the pointer to OpenSees domain This replaces
    // above call to Tcl command; however, in the
    // reset command revertToStart() is also called
    // on theTransientIntegrator -- MHS needs to
    // check
    if (theOpenSeesDomain->revertToStart() != 0) {
        opserr << "ERROR PythonEvaluator -- error in "
                  "resetting Domain"
               << endln;
        return -1;
    }

    // Source the code file that the user has
    // provided
    if (fileName == 0) {
        // no source file provided, this is akin to
        // the basic evaluator of days gone by

    } else {
        // parse the filename
        std::string parsedFileName(fileName);

        // add imports
        if (moduleName == "opensees") {
            ops_PyRunSimpleString("import opensees");
            ops_PyRunSimpleString("import opensees as ops");
        } else {
            ops_PyRunSimpleString("import openseespy.opensees as ops");
            ops_PyRunSimpleString("import openseespy.opensees as opensees");
        }
        ops_PyRunSimpleString("from math import *");
        ops_PyRunSimpleString("import math");
        ops_PyRunSimpleString("par = opensees.OpenSeesParameter");

        // add imports

        if (ops_PyRunSimpleString(fileName) < 0) {
            opserr << "WARNING: "
                      "PythonEvaluator::runAnalysis -- "
                      "fileName \""
                   << fileName;
            opserr << "\" had some errors.\n";
            opserr << "Note: use par[paramTag] to "
                      "access to parameters\n";
            opserr << "Note: all math.* functions are "
                      "directly available "
                      "with or "
                      "without prefix math.\n";
            return -1;
        }

        // Minjie -- no need to update parameters to previous values
        // either DDM or FDM

        // make sure the parameter variables in the
        // namespace update to reflect the results of
        // above analysis
        // Parameter *theParam;

        // Set values of parameters in the Tcl
        // interpreter
        // int nparam = theOpenSeesDomain->getNumParameters();

        // for (int i = 0; i < nparam; i++) {
        //     theParam = theOpenSeesDomain->getParameterFromIndex(i);
        //     if (theParam->isImplicit()) theParam->update(0.0);
        // }
        this->setVariables();
    }

    return 0;
}

int PythonEvaluator::setResponseVariable(const char *label, int lsfTag,
                                         int rvTag, double value) {
    // get module dict
    auto res = loadModuleDict();
    auto *pymodule = res[0];
    auto *moduleDict = res[1];
    if (moduleDict == NULL) {
        opserr << "WARNING: module opensees dict is "
                  "not available\n";
        Py_DECREF(pymodule);
        return -1;
    }

    // get response variable
    PyObject *resVar = PyDict_GetItemString(moduleDict, label);
    bool newDict = false;
    if (resVar == NULL) {
        // create a new dict
        resVar = PyDict_New();
        newDict = true;
        if (resVar == NULL) {
            opserr << "WARNING: failed to create response variable "
                   << label << "\n";
            Py_DECREF(pymodule);
            return -1;
        }
    }

    // create tuple key
    PyObject *key = PyTuple_New(2);
    if (key == NULL) {
        opserr << "WARNING: failed to create response variable key\n";
        Py_DECREF(pymodule);
        return -1;
    }

    PyTuple_SetItem(key, 0, PyLong_FromLong(lsfTag));
    PyTuple_SetItem(key, 1, PyLong_FromLong(rvTag));

    // create value
    PyObject *pyvalue = PyFloat_FromDouble(value);
    if (key == NULL) {
        opserr << "WARNING: failed to create response variable key\n";
        Py_DECREF(pymodule);
        Py_DECREF(key);
        return -1;
    }

    // set the key
    if (PyDict_SetItem(resVar, key, pyvalue) < 0) {
        opserr << "WARNING: failed to set response variable\n";
        Py_DECREF(pymodule);
        Py_DECREF(key);
        Py_DECREF(pyvalue);
        return -1;
    }

    // add dictionary to python
    if (newDict) {
        if (PyModule_AddObject(pymodule, label, resVar) < 0) {
            opserr << "WARNING: failed to add response variable\n";
            Py_DECREF(pymodule);
            Py_DECREF(key);
            Py_DECREF(pyvalue);
            return -1;
        }
    }

    // clean up
    Py_DECREF(key);
    Py_DECREF(pyvalue);
    Py_DECREF(pymodule);

    return 0;
}

int PythonEvaluator::setResponseVariable(const char *label, int lsfTag,
                                         double value) {
    auto res = loadModuleDict();
    auto *pymodule = res[0];
    auto *moduleDict = res[1];
    if (moduleDict == NULL) {
        opserr << "WARNING: module opensees dict is "
                  "not available\n";
        Py_DECREF(pymodule);
        return -1;
    }

    // get response variable
    PyObject *resVar = PyDict_GetItemString(moduleDict, label);
    bool newDict = false;
    if (resVar == NULL) {
        // create a new dict
        resVar = PyDict_New();
        newDict = true;
        if (resVar == NULL) {
            opserr << "WARNING: failed to create response variable "
                   << label << "\n";
            Py_DECREF(pymodule);
            return -1;
        }
    }

    // create tuple key
    PyObject *key = PyLong_FromLong(lsfTag);
    if (key == NULL) {
        opserr << "WARNING: failed to create response variable key\n";
        Py_DECREF(pymodule);
        return -1;
    }

    // create value
    PyObject *pyvalue = PyFloat_FromDouble(value);
    if (key == NULL) {
        opserr << "WARNING: failed to create response variable key\n";
        Py_DECREF(pymodule);
        Py_DECREF(key);
        return -1;
    }

    // set the key
    if (PyDict_SetItem(resVar, key, pyvalue) < 0) {
        opserr << "WARNING: failed to set response variable\n";
        Py_DECREF(pymodule);
        Py_DECREF(key);
        Py_DECREF(pyvalue);
        return -1;
    }

    // add dictionary to python
    if (newDict) {
        if (PyModule_AddObject(pymodule, label, resVar) < 0) {
            opserr << "WARNING: failed to add response variable\n";
            Py_DECREF(pymodule);
            Py_DECREF(key);
            Py_DECREF(pyvalue);
            return -1;
        }
    }

    // clean up
    Py_DECREF(key);
    Py_DECREF(pyvalue);
    Py_DECREF(pymodule);

    return 0;
}

double PythonEvaluator::getResponseVariable(const char *label, int lsfTag,
                                            int rvTag) {
    auto res = loadModuleDict();
    auto *pymodule = res[0];
    auto *moduleDict = res[1];
    if (moduleDict == NULL) {
        opserr << "WARNING: module opensees dict is "
                  "not available\n";
        Py_DECREF(pymodule);
        return -1;
    }

    // get response variable
    PyObject *resVar = PyDict_GetItemString(moduleDict, label);
    if (resVar == NULL) {
        opserr << "WARNING: variable  " << resVar
               << "is not defined in "
                  "module opensees\n ";
        Py_DECREF(pymodule);
        return -1;
    }

    // create tuple key
    PyObject *key = PyTuple_New(2);
    if (key == NULL) {
        opserr << "WARNING: failed to create response variable key\n";
        Py_DECREF(pymodule);
        return -1;
    }

    PyTuple_SetItem(key, 0, PyLong_FromLong(lsfTag));
    PyTuple_SetItem(key, 1, PyLong_FromLong(rvTag));

    // get value
    PyObject *value = PyDict_GetItem(resVar, key);
    if (value == NULL) {
        opserr << "WARNING: cannot find key " << lsfTag << "," << rvTag
               << " in variable " << label << "\n";
        Py_DECREF(pymodule);
        Py_DECREF(key);
        return -1;
    }

    double result = PyFloat_AsDouble(value);

    Py_DECREF(pymodule);
    Py_DECREF(key);

    return result;
}

double PythonEvaluator::getResponseVariable(const char *label,
                                            int lsfTag) {
    auto res = loadModuleDict();
    auto *pymodule = res[0];
    auto *moduleDict = res[1];
    if (moduleDict == NULL) {
        opserr << "WARNING: module opensees dict is "
                  "not available\n";
        Py_DECREF(pymodule);
        return -1;
    }

    // get response variable
    PyObject *resVar = PyDict_GetItemString(moduleDict, label);
    if (resVar == NULL) {
        opserr << "WARNING: variable  " << resVar
               << "is not defined in "
                  "module opensees\n ";
        Py_DECREF(pymodule);
        return -1;
    }

    // create tuple key
    PyObject *key = PyLong_FromLong(lsfTag);
    if (key == NULL) {
        opserr << "WARNING: failed to create response variable key\n";
        Py_DECREF(pymodule);
        return -1;
    }

    // get value
    PyObject *value = PyDict_GetItem(resVar, key);
    if (value == NULL) {
        opserr << "WARNING: cannot find key " << lsfTag << " in variable "
               << label << "\n";
        Py_DECREF(pymodule);
        Py_DECREF(key);
        return -1;
    }

    double result = PyFloat_AsDouble(value);

    Py_DECREF(pymodule);
    Py_DECREF(key);

    return result;
}

std::vector<PyObject *> PythonEvaluator::loadModuleDict() {
    std::vector<PyObject *> res(2, NULL);

    if (moduleName.empty()) {
        // get current dict
        auto *dict = PyImport_GetModuleDict();
        if (dict == NULL || !PyDict_Check(dict)) {
            return res;
        }

        // get all keys
        auto *keys = PyDict_Keys(dict);
        if (keys == NULL) {
            return res;
        }

        // loop over the keys
        auto keysize = PyList_Size(keys);
        for (decltype(keysize) i = 0; i < keysize; ++i) {
            auto *key = PyList_GetItem(keys, i);
            const char *s = PyUnicode_AsUTF8AndSize(key, NULL);
            if (strcmp(s, "opensees") == 0 ||
                strcmp(s, "openseespy.opensees") == 0) {
                moduleName = s;
                break;
            }
        }

        // clean up
        Py_DECREF(keys);

        // not found
        if (moduleName.empty()) {
            opserr << "WARNING: not found any opensees module\n";
            return res;
        }
    }

    // get module object
    PyObject *name = PyUnicode_FromString(moduleName.c_str());
    res[0] = PyImport_GetModule(name);

    if (res[0] == NULL) {
        opserr << "WARNING: opensees module is not found\n";
        return res;
    }

    // get module dict
    res[1] = PyModule_GetDict(res[0]);

    // clean up
    Py_DECREF(name);

    return res;
}