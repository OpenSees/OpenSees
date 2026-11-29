// OpenSees compat stub for xara's <Logging.h>, used by XaraWrapperCrdTransf.
//
// The xara frame transformations in ./Frame include <Logging.h> but only use
// opserr, which OpenSees provides in OPS_Globals.h. OpenSees's
// SRC/runtime/logging/Logging.h cannot be used: it declares
// OpenSees::opserrPtr (defined only in runtime/logging/logging.cpp, which is
// not built), and inside namespace OpenSees the opserr macro would then bind
// to that undefined symbol instead of the global ::opserrPtr. The CMake target
// for coordTransformation puts this directory ahead of the global include path.
#pragma once
#include <OPS_Globals.h>
