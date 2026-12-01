#include "newmark_kinematic_conversion.h"
#include <cmath>
#include <fstream>

namespace carl
{
namespace
{
// v_(n+1) = d * (u_(n+1) - u_n) + c_v * v_n + c_a * a_n.
void get_newmark_velocity_coefficients(const newmark_kinematic_parameters& params,
                                      double& d, double& c_v, double& c_a)
{
    homemade_assert_msg(std::isfinite(params.delta_t) && params.delta_t > 0.,
                        "Invalid Newmark time step!");
    homemade_assert_msg(std::isfinite(params.alpha) && params.alpha > 0.,
                        "Invalid Newmark alpha!");
    homemade_assert_msg(std::isfinite(params.delta) && params.delta > 0.,
                        "Invalid Newmark delta for velocity coupling!");

    d = params.delta / (params.alpha * params.delta_t);
    c_v = 1. - params.delta / params.alpha;
    c_a = params.delta_t * (1. - params.delta / (2. * params.alpha));
    homemade_assert_msg(std::isfinite(d) && d > 0. &&
                        std::isfinite(c_v) && std::isfinite(c_a),
                        "Invalid Newmark velocity coefficients!");
}
}

void read_newmark_kinematic_parameters(const std::string& time_mesh_file,
                                        const std::string& newmark_params_file,
                                        newmark_kinematic_parameters& params)
{
    double init_time;
    std::ifstream file_time_steps(time_mesh_file);
    std::ifstream file_newmark(newmark_params_file);
    homemade_assert_msg(static_cast<bool>(file_time_steps >> init_time >> params.delta_t),
                        "Cannot read the Time Mesh file: " << time_mesh_file);
    homemade_assert_msg(static_cast<bool>(file_newmark >> params.alpha >> params.delta),
                        "Cannot read the Newmark parameters file: " << newmark_params_file);

    double d, c_v, c_a;
    get_newmark_velocity_coefficients(params, d, c_v, c_a);
}

void displacement_to_velocity(Vec sol, Vec disp, Vec vel, Vec acc,
                              const newmark_kinematic_parameters& params)
{
    double d, c_v, c_a;
    get_newmark_velocity_coefficients(params, d, c_v, c_a);
    MPI_Comm comm = PetscObjectComm((PetscObject)sol);

    CHKERRABORT(comm, VecAXPY(sol, -1., disp));
    CHKERRABORT(comm, VecScale(sol, d));
    CHKERRABORT(comm, VecAXPY(sol, c_v, vel));
    CHKERRABORT(comm, VecAXPY(sol, c_a, acc));
}

void displacement_to_velocity(Vec sol,
                              const newmark_kinematic_parameters& params)
{
    double d, c_v, c_a;
    get_newmark_velocity_coefficients(params, d, c_v, c_a);
    MPI_Comm comm = PetscObjectComm((PetscObject)sol);

    CHKERRABORT(comm, VecScale(sol, d));
}

void velocity_to_displacement(Vec sol, Vec disp, Vec vel, Vec acc,
                              const newmark_kinematic_parameters& params)
{
    double d, c_v, c_a;
    get_newmark_velocity_coefficients(params, d, c_v, c_a);
    MPI_Comm comm = PetscObjectComm((PetscObject)sol);

    CHKERRABORT(comm, VecAXPY(sol, -c_v, vel));
    CHKERRABORT(comm, VecAXPY(sol, -c_a, acc));
    CHKERRABORT(comm, VecScale(sol, 1. / d));
    CHKERRABORT(comm, VecAXPY(sol, 1., disp));
}
}
