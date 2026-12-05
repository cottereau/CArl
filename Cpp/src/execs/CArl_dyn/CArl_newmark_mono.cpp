/*
 *  CArl_newmark_mono.cpp
 *
 *  Single-domain (uncoupled) Newmark run on matrices written by a CArl
 *  dynamic assembler: the monolithic reference of the Time-PH SSI study.
 *
 *    Mtilde a_{n+1} = F(t_{n+1}) - K u_pred - D v_pred,
 *    F(t) = modal * series(t)   (linear interpolation of the series)
 *
 *  Mtilde = M + beta dt^2 K + gamma dt D is factorised ONCE (MUMPS Cholesky,
 *  prefix mono_, overridable).  Starts from rest with a_0 = 0, like the
 *  coupled runs.  Writes <out>/results/{disp,speed}_M_<n>.petscvec every
 *  -every steps (n = step index).
 *
 *  srun -n N CArl_newmark_mono -mt Mtilde.petscmat -k K.petscmat [-d D.petscmat]
 *       -modal F.petscvec -series ricker.txt -dt 5e-4 -beta 0.25 -gamma 0.5
 *       -steps 700 -every 10 -o <out dir>
 */
#include "CArl_loop_dyn.h"
#include <sys/stat.h>
#include <cerrno>
namespace {
// mkdir -p without fork(): std::system() is unreliable inside MPI ranks (Cray MPICH)
bool mkdir_p(const std::string& path)
{
  std::string cur;
  for (size_t i = 0; i <= path.size(); ++i)
  {
    if (i == path.size() || (path[i] == '/' && i > 0))
    {
      cur = path.substr(0, i);
      if (::mkdir(cur.c_str(), 0755) != 0 && errno != EEXIST) return false;
    }
  }
  struct stat st;
  return ::stat(path.c_str(), &st) == 0 && S_ISDIR(st.st_mode);
}
}
#include <petscksp.h>
#include <petsctime.h>

namespace
{
MPI_Comm g_comm;
int g_rank = 0;
void die(const std::string& m)
{
  if (g_rank == 0) std::cerr << "[mono] ERROR: " << m << std::endl;
  MPI_Abort(g_comm, 4);
}
Mat load_mat(const std::string& p) { Mat A; MatCreate(g_comm, &A); carl::read_PETSC_matrix(A, p, g_comm); return A; }
Vec load_vec(const std::string& p) { Vec v; VecCreate(g_comm, &v); carl::read_PETSC_vector(v, p, g_comm); return v; }
}

int main(int argc, char** argv)
{
  libMesh::LibMeshInit init(argc, argv);
  libMesh::Parallel::Communicator& WorldComm = init.comm();
  g_comm = WorldComm.get();
  g_rank = WorldComm.rank();

  GetPot cl(argc, argv);
  auto str = [&](const char* k) { if (!cl.search(k)) die(std::string("missing ") + k); return cl.next(std::string()); };
  const std::string pMt = str("-mt"), pK = str("-k"), pF = str("-modal"), pS = str("-series"), out = str("-o");
  std::string pD = cl.search("-d") ? cl.next(std::string()) : "";
  if (!cl.search("-dt")) die("missing -dt");
  const double dt = cl.next(0.0);
  const double beta = cl.search("-beta") ? cl.next(0.25) : 0.25;
  const double gamma = cl.search("-gamma") ? cl.next(0.5) : 0.5;
  if (!cl.search("-steps")) die("missing -steps");
  const int nsteps = cl.next(0);
  const int every = cl.search("-every") ? cl.next(1) : 1;

  std::vector<double> ts, vs;
  {
    std::ifstream f(pS);
    if (!f) die("cannot read " + pS);
    std::string line;
    double a, b;
    while (std::getline(f, line)) { std::istringstream ss(line); if (ss >> a >> b) { ts.push_back(a); vs.push_back(b); } }
    if (ts.size() < 2) die("series too short");
  }
  auto series = [&](double t) {
    const double eps = 1e-9 * (ts.back() - ts.front());
    if (t < ts.front() - eps || t > ts.back() + eps)
      die("load time " + std::to_string(t) + " outside " + pS);
    size_t i = std::lower_bound(ts.begin(), ts.end(), t - eps) - ts.begin();
    i = std::min(std::max<size_t>(i, 1), ts.size() - 1);
    const double w = (t - ts[i - 1]) / (ts[i] - ts[i - 1]);
    return (1 - w) * vs[i - 1] + w * vs[i];
  };

  if (g_rank == 0)
  {
    std::cout << "[mono] dt = " << dt << " beta = " << beta << " gamma = " << gamma
              << " steps = " << nsteps << " every = " << every << " -> " << out << std::endl;
    if (!mkdir_p(out + "/results")) die("cannot create " + out + "/results");
  }
  MPI_Barrier(g_comm);

  PetscLogDouble t0, t1;
  PetscTime(&t0);
  Mat Mt = load_mat(pMt), K = load_mat(pK), D = NULL;
  if (!pD.empty())
  {
    D = load_mat(pD);
    PetscReal nd;
    MatNorm(D, NORM_FROBENIUS, &nd);
    if (nd == 0) MatDestroy(&D);
  }
  Vec modal = load_vec(pF);

  KSP ksp;
  KSPCreate(g_comm, &ksp);
  KSPSetOptionsPrefix(ksp, "mono_");
  KSPSetOperators(ksp, Mt, Mt);
  KSPSetType(ksp, KSPPREONLY);
  {
    PC pc;
    KSPGetPC(ksp, &pc);
    PCSetType(pc, PCCHOLESKY);
    PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
  }
  KSPSetFromOptions(ksp);
  KSPSetUp(ksp);
  PetscTime(&t1);
  PetscInt n;
  VecGetSize(modal, &n);
  if (g_rank == 0) std::cout << "[mono] " << n << " dofs, factorised in " << t1 - t0 << " s" << std::endl;

  Vec u, v, a, up, vp, r, tmp;
  VecDuplicate(modal, &u);
  for (Vec* w : {&v, &a, &up, &vp, &r, &tmp}) VecDuplicate(u, w);
  for (Vec w : {u, v, a}) VecZeroEntries(w);
  auto write = [&](int k) {
    carl::write_PETSC_vector(u, out + "/results/disp_M_" + std::to_string(k) + ".petscvec", 0, g_comm, 1);
    carl::write_PETSC_vector(v, out + "/results/speed_M_" + std::to_string(k) + ".petscvec", 0, g_comm, 1);
  };
  write(0);

  for (int k = 1; k <= nsteps; ++k)
  {
    VecCopy(u, up); VecAXPY(up, dt, v); VecAXPY(up, (0.5 - beta) * dt * dt, a);
    VecCopy(v, vp); VecAXPY(vp, (1 - gamma) * dt, a);
    MatMult(K, up, r);
    VecScale(r, -1.0);
    if (D) { MatMult(D, vp, tmp); VecAXPY(r, -1.0, tmp); }
    VecAXPY(r, series(k * dt), modal);
    KSPSolve(ksp, r, a);
    VecWAXPY(u, beta * dt * dt, a, up);
    VecWAXPY(v, gamma * dt, a, vp);
    if (k % every == 0) write(k);
  }
  PetscTime(&t0);
  if (g_rank == 0) std::cout << "[mono] " << nsteps << " steps in " << t0 - t1 << " s" << std::endl;

  for (Vec* w : {&u, &v, &a, &up, &vp, &r, &tmp, &modal}) VecDestroy(w);
  KSPDestroy(&ksp);
  MatDestroy(&Mt); MatDestroy(&K); if (D) MatDestroy(&D);
  return 0;
}
