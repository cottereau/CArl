/*
 * common_enums.h
 *
 *  Created on: Oct 6, 2016
 *      Author: Thiago Milanetto Schlittler
 */

#ifndef COMMON_ENUMS_H_
#define COMMON_ENUMS_H_

namespace carl
{

enum ClusterSchedulerType {
	LOCAL = 0, /*!< No scheduler present, will use carl::exec_command */
	PBS = 1, // PBS / Torque
	SLURM = 2, // SLURM
	NONE = 999 //No cluster need
};


// External solver types
enum ExtSolverType {
	LIBMESH_LINEAR = 0,
	DUMMY = 1,
	LIBMESH_DYNAMIC = 2,
	LIBMESH_NONLINGEOM = 3
};

// [DYN] Multi-time-step coupling scheme
//  GC : Gravouil & Combescure - continuity enforced at every fine sub-step,
//       interface problem solved m times per coarse step.  Dissipative when
//       dT_A != dt_B (Prakash & Hjelmstad 2004, section 6).
//  PH : Prakash & Hjelmstad, IJNME 61:2183-2204 (2004) - continuity enforced
//       only at the end of the coarse step, interface problem solved ONCE per
//       coarse step, subdomain B driven through the sub-steps by the
//       unbalanced free interface reaction S_j of subdomain A.  Energy
//       preserving for general multi-time-step ratios.
enum CouplingScheme {
	COUPLING_GC = 0,
	COUPLING_PH = 1
};

// [DYN-PH] How the subdomain-B block of the interface operator H is built
enum PHOperatorType {
	PH_OP_IMPULSE = 0, ///< closed form: gamma_B dt_B (m+1)/2 C_B Mtilde_B^-1 C_B^T
	PH_OP_EXACT   = 1  ///< m-step ramped propagation of B (needs K_B as a matrix)
};

// Mediator space type
enum MediatorType {
	USE_MACRO = 0,
	USE_MICRO = 1,
	USE_EXTERNAL = 2
};

// CG preconditioner type
enum BaseCGPrecondType {
	NO_PRECONDITIONER = 0, // Identity matrix
	COUPLING_OPERATOR = 1, // C_RR
	COUPLING_JACOBI = 2 // diagonal(C_RR)
};

enum IterationStatus {
	ITERATING = 0,
	DIVERGED = 1,
	CONVERGED = 2
};

enum IntersectionMeshingMethod {
	LIBMESH_TETGEN = 0, // libMesh Tetgen algorithm, problematic with
						// Intel compilers
	CGAL = 1 			// Intersection meshing algorithm using
						// CGAL's Triangulation_3
};

enum SearchMethod
{
	BRUTE = 0,
	FRONT = 1,
	BOTH = 2
};

enum RBModesSystem {
	MACRO = 0,
	MICRO = 1
};
// [DYN]
enum ForcePrepareMethod{
  MODAL_SINUS = 0,
  MODAL_CONSTANT = 1,
  MODAL_LINEAR = 2,
  MODAL_PRODUCT = 3,
  SPARSE_SERIES = 4,   // f_A(t) = S g(t), S.petscmat + series.bin (CArl_PH_persistent_mf only)
};
// [DYN]
enum ForceInterpolationMethod{
	OFF = 0,
	LINEAR = 1,
	NEAREST = 2,
};
}





#endif /* COMMON_ENUMS_H_ */
