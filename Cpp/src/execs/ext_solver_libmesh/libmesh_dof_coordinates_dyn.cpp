/*
 * libmesh_dof_coordinates_dyn.cpp
 *
 *  Writes, for the "Dynamic Elasticity" system of a dynamic assembler deck,
 *  one line per degree of freedom:
 *      global_dof  component(0=u,1=v,2=w)  x  y  z
 *  so that the PETSc vectors written by CArl (whose numbering depends on the
 *  mesh partition) can be post-processed by position: building top, band,...
 *
 *  The system is set up exactly as libmesh_assemble_lin_homogeneous__*_dyn
 *  does it (same mesh, same add_dynamic_elasticity, same init), so it MUST be
 *  run with the same number of MPI ranks as the assembly.
 *
 *  Usage: libmesh_dof_coordinates_dyn -i <02_assemble_X.txt> -o <output.txt>
 */
#include "libmesh_assemble_lin_homogeneous.h"

using namespace libMesh;

int main(int argc, char** argv)
{
  LibMeshInit init(argc, argv);
  Parallel::Communicator& WorldComm = init.comm();
  const int rank = WorldComm.rank();

  GetPot command_line(argc, argv);
  GetPot field_parser;
  std::string input_filename;
  if (command_line.search(2, "--inputfile", "-i")) {
    input_filename = command_line.next(input_filename);
    field_parser.parse_input_file(input_filename, "#", "\n", " \t\n");
  } else {
    homemade_error_msg("usage: libmesh_dof_coordinates_dyn -i <assembler deck> -o <output>");
  }
  std::string output = "dof_coordinates.txt";
  if (command_line.search(2, "--output", "-o"))
    output = command_line.next(output);

  libmesh_assemble_input_params input_params;
  get_input_params(field_parser, input_params);

  const unsigned int dim = 3;
  Mesh system_mesh(WorldComm, dim);
  system_mesh.read(input_params.mesh_file);
  system_mesh.prepare_for_use();
  if (input_params.element_order == 2)   // CArl-SSI: HEX8 -> HEX27, LAGRANGE SECOND
  {
    system_mesh.all_second_order(true);
    libMesh::out << "[CArl-SSI] second-order elements (HEX27, LAGRANGE SECOND)" << std::endl;
  }

  EquationSystems equation_systems(system_mesh);
  NewmarkSystem& elasticity_system = add_dynamic_elasticity(equation_systems,
    "Dynamic Elasticity", input_params.element_order == 2 ? libMesh::SECOND : libMesh::FIRST, libMesh::LAGRANGE);
  elasticity_system.set_newmark_parameters(input_params.Newmark.deltat,
      input_params.Newmark.beta, input_params.Newmark.gamma);
  equation_systems.init();

  const DofMap& dof_map = elasticity_system.get_dof_map();
  const unsigned int sys = elasticity_system.number();

  // every rank writes the nodes it owns, rank by rank
  for (int r = 0; r < (int) WorldComm.size(); ++r)
  {
    if (r == rank)
    {
      std::ofstream f(output, r == 0 ? std::ofstream::trunc : std::ofstream::app);
      f.precision(12);
      if (r == 0)
        f << "# dof comp x y z   (" << dof_map.n_dofs() << " dofs, "
          << WorldComm.size() << " ranks)" << std::endl;
      for (const auto& node : system_mesh.local_node_ptr_range())
        for (unsigned int c = 0; c < 3; ++c)
          if (node->n_comp(sys, c) > 0)
            f << node->dof_number(sys, c, 0) << " " << c << " "
              << (*node)(0) << " " << (*node)(1) << " " << (*node)(2) << "\n";
    }
    WorldComm.barrier();
  }
  if (rank == 0)
    std::cout << "[dof_coordinates] " << dof_map.n_dofs() << " dofs -> " << output << std::endl;
  return 0;
}
