/*
 * common_carl_header.h
 *
 *  Created on: Oct 6, 2016
 *      Author: Thiago Milanetto Schlittler
 */

#ifndef CARL_HEADERS_H_
#define CARL_HEADERS_H_

// Uncomment the following line to print testing Matlab outputs
// Disabled: this dumps a MATLAB .m copy of every matrix AND of every vector
// written during the time loop.  The .m files are ~3x the size of the PETSc
// binaries (17 MB per matrix for the SSI case) and the vector dumps happen at
// every sub-step, so for 1e4 steps it is tens of GB of pure waste.
//#define PRINT_MATLAB_DEBUG
//#define OUTPUT_FREE_DEBUG//[DYN]
//#define OUTPUT_LINK_DEBUG//[DYN]
//#define OUTPUT_ACC_DEBUG//[DYN]
#define OUTPUT_SPEED_DEBUG//[DYN]  <- needed by geometry/energy_history.py:
                                 // without it CArl writes only displacements
                                 // and the GC-vs-PH energy test is impossible
#define TEST_COUPLING_RESULT//[DYN]
#define PRINT_CALCULATION_TIME//[DYN]

#include "common_header.h"
#include "common_enums.h"
#include "common_struct.h"
#include "common_header_libmesh.h"
#include "common_functions.h"
#include "CGAL_typedefs.h"

#endif /* CARL_HEADERS_H_ */
