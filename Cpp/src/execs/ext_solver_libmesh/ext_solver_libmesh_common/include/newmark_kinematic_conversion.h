#ifndef NEWMARK_KINEMATIC_CONVERSION_H_
#define NEWMARK_KINEMATIC_CONVERSION_H_

#include "common_header_ext_solver_libmesh.h"
#include "petscvec.h"

namespace carl
{
// NewmarkSystem uses alpha = beta and delta = gamma.
struct newmark_kinematic_parameters
{
    double delta_t;
    double alpha;
    double delta;
};

void read_newmark_kinematic_parameters(const std::string& time_mesh_file,
                                        const std::string& newmark_params_file,
                                        newmark_kinematic_parameters& params);

// The conversions act on the distributed PETSc vector, in place.
// FREE: old state is (disp, vel, acc) at the beginning of the time step.
void displacement_to_velocity(Vec sol, Vec disp, Vec vel, Vec acc,
                              const newmark_kinematic_parameters& params);

// COUPLED: the response to an interface force has zero initial state.
void displacement_to_velocity(Vec sol,
                              const newmark_kinematic_parameters& params);

// Recover the total displacement before NewmarkSystem::update_u_v_a().
void velocity_to_displacement(Vec sol, Vec disp, Vec vel, Vec acc,
                              const newmark_kinematic_parameters& params);
}

#endif /* NEWMARK_KINEMATIC_CONVERSION_H_ */
