/*
 *  ph_explicit_model.h  -  case 14 (Stage R1) extensions of CArl_PH_persistent_mf
 *
 *  Header-only, and NOT a stand-alone unit: it is included by
 *  CArl_PH_persistent_mf.cpp after that file's anonymous-namespace helpers
 *  (g_comm, g_rank, die, load_mat, abs_copy, binarize, rel, BLocal), which it
 *  reuses.  It lives in a header because every *.cpp in CArl_dyn/ is built as
 *  its own executable (CMakeLists.txt globs them).
 *
 *  1. Explicit A with its own sub-cycle (-ph_A explicit -ph_mA mA)
 *     The implicit A of Time-PH is the mA = 1 member of the same family as B:
 *     the interface force on a sub-cycled model over a coarse step is
 *         -[(1 - j/mA) Lambda^0 + (j/mA) Lambda^m]  C_A^T,  j = 1..mA
 *     (s_A = -1), so FREE carries the Lambda^0 part, CORRECT adds the response
 *     to the ramp (j/mA) Lambda^m from rest, and
 *         R_A f = terminal velocity of mA explicit steps from rest under (j/mA) f
 *     computed on the exact mA-hop halo of A's band (BLocal, as for B).
 *     H_A = C_A R_A C_A^T is constant and SPD while A is linear on its halo.
 *
 *  2. ForcePrepareMethod SparseSeries:  f_A(t) = S g(t)  with g tabulated on
 *     a uniform grid (tools/kinematic_source.py: S.petscmat + series.bin).
 *     No interpolation: every evaluation time must be a grid point.
 *
 *  3. Dense H_A by blocked ramps (exact_p0 for an explicit A, -ph_dump_hf) and
 *     an HB_MAGIC writer, so H_F can be precomputed once and re-loaded with
 *     -ph_hf_file exactly like H_B (same loader, same live-APPLY check).
 */
#pragma once

namespace {

// ------------------------------------------------ hops-deep halo of C's columns
//  BFS of depth `hops` on |K| (+|D|) from the dofs touched by C (L x n).  With a
//  diagonal mass this is the exact domain of dependence of `hops` explicit steps.
IS ramp_halo(Mat C, Mat K, Mat D, int hops, const char* tag)
{
  Mat aC = abs_copy(C), aK = abs_copy(K), aD = D ? abs_copy(D) : NULL;
  Vec ones, s, t;
  MatCreateVecs(C, &s, &ones);
  VecSet(ones, 1.0);
  MatMultTranspose(aC, ones, s);
  binarize(s);
  VecDuplicate(s, &t);
  PetscReal n0, nh;
  PetscInt ntot;
  VecSum(s, &n0);
  VecGetSize(s, &ntot);
  for (int k = 0; k < hops; ++k)
  {
    MatMult(aK, s, t);
    if (aD) MatMultAdd(aD, s, t, t);
    VecAXPY(s, 1.0, t);
    binarize(s);
  }
  VecSum(s, &nh);
  const PetscScalar* a;
  PetscInt nl, lo;
  VecGetLocalSize(s, &nl);
  VecGetOwnershipRange(s, &lo, NULL);
  VecGetArrayRead(s, &a);
  std::vector<PetscInt> idx;
  for (PetscInt i = 0; i < nl; ++i) if (PetscRealPart(a[i]) > 0) idx.push_back(lo + i);
  VecRestoreArrayRead(s, &a);
  IS is;
  ISCreateGeneral(g_comm, (PetscInt) idx.size(), idx.data(), PETSC_COPY_VALUES, &is);
  if (g_rank == 0)
    std::cout << "  " << tag << " halo: " << (long) n0 << " band dofs -> " << (long) nh << " dofs after "
              << hops << " hops of |K|" << (aD ? "+|D|" : "") << "  (" << ntot << " in model, "
              << 100.0 * nh / ntot << " %)" << std::endl;
  MatDestroy(&aC); MatDestroy(&aK); if (aD) MatDestroy(&aD);
  VecDestroy(&ones); VecDestroy(&s); VecDestroy(&t);
  return is;
}

// ---------------------------------------------------- SparseSeries source
struct SparseSeries
{
  Mat S = NULL;
  Vec g = NULL, f = NULL;
  int nt = 0, nsub = 0;
  double dt = 0.0;
  PetscInt c0 = 0, c1 = 0;
  std::vector<double> loc;             // nt x (c1 - c0): this rank's columns of g

  void load(const std::string& smat, const std::string& sbin, double dt_, Mat layout_like)
  {
    dt = dt_;
    if (!(dt > 0)) die("SparseSeries: SourceDtA must be > 0");
    S = load_mat(smat);
    PetscInt nr, nc, na, a0, a1, f0, f1;
    MatGetSize(S, &nr, &nc);
    MatGetSize(layout_like, &na, NULL);
    if (nr != na) die("SparseSeries: S has " + std::to_string(nr) + " rows, model A has " + std::to_string(na) + " dofs");
    MatCreateVecs(S, &g, &f);
    VecGetOwnershipRange(f, &f0, &f1);
    MatGetOwnershipRange(layout_like, &a0, &a1);
    int bad = (f0 != a0 || f1 != a1), anybad = 0;
    MPI_Allreduce(&bad, &anybad, 1, MPI_INT, MPI_MAX, g_comm);
    if (anybad) die("SparseSeries: S row layout differs from model A's");
    VecGetOwnershipRange(g, &c0, &c1);
    std::FILE* fp = std::fopen(sbin.c_str(), "rb");
    if (!fp) die("SparseSeries: cannot open " + sbin);
    int32_t hdr[2] = {0, 0};
    if (std::fread(hdr, sizeof(int32_t), 2, fp) != 2) die("SparseSeries: truncated header " + sbin);
    nt = hdr[0]; nsub = hdr[1];
    if (nsub != nc) die("SparseSeries: series has " + std::to_string(nsub) + " columns, S has " + std::to_string(nc));
    const size_t nl = (size_t) (c1 - c0);
    loc.resize((size_t) nt * nl);
    std::vector<double> row((size_t) nsub);
    for (int n = 0; n < nt; ++n)
    {
      if (std::fread(row.data(), sizeof(double), (size_t) nsub, fp) != (size_t) nsub)
        die("SparseSeries: truncated data in " + sbin);
      std::copy(row.begin() + c0, row.begin() + c1, loc.begin() + (size_t) n * nl);
    }
    std::fclose(fp);
    MatInfo info;
    MatGetInfo(S, MAT_GLOBAL_SUM, &info);
    if (g_rank == 0)
      std::cout << "  [source] SparseSeries: S " << nr << " x " << nc << " (nnz " << (long) info.nz_used
                << "), g on " << nt << " samples of dt = " << dt << " s (t <= " << (nt - 1) * dt << " s)" << std::endl;
  }

  // out = S g(t); t must be a grid point (no interpolation)
  void eval(double t, Vec out)
  {
    const double x = t / dt;
    const long k = std::lround(x);
    if (std::abs(x - (double) k) > 1e-6)
      die("SparseSeries: t = " + std::to_string(t) + " s is not on the series grid (dt = " + std::to_string(dt) + ")");
    if (k < 0 || k >= nt)
      die("SparseSeries: t = " + std::to_string(t) + " s outside the series [0, " + std::to_string((nt - 1) * dt) + "] s");
    PetscScalar* a;
    VecGetArray(g, &a);
    const size_t nl = (size_t) (c1 - c0);
    for (size_t i = 0; i < nl; ++i) a[i] = loc[(size_t) k * nl + i];
    VecRestoreArray(g, &a);
    MatMult(S, g, out);
  }

  // number of S rows that are non-zero inside the index set `is` (envelope check)
  long rows_in(IS is)
  {
    Vec one, r, sub;
    VecDuplicate(g, &one); VecSet(one, 1.0);
    VecDuplicate(f, &r);
    Mat aS = abs_copy(S);
    MatMult(aS, one, r);
    MatDestroy(&aS);
    VecGetSubVector(r, is, &sub);
    const PetscScalar* a;
    PetscInt n;
    VecGetLocalSize(sub, &n);
    VecGetArrayRead(sub, &a);
    long c = 0;
    for (PetscInt i = 0; i < n; ++i) if (PetscRealPart(a[i]) != 0.0) ++c;
    VecRestoreArrayRead(sub, &a);
    VecRestoreSubVector(r, is, &sub);
    long tot = 0;
    MPI_Allreduce(&c, &tot, 1, MPI_LONG, MPI_SUM, g_comm);
    VecDestroy(&one); VecDestroy(&r);
    return tot;
  }

  void destroy()
  {
    if (S) MatDestroy(&S);
    if (g) VecDestroy(&g);
    if (f) VecDestroy(&f);
  }
};

// ------------------------------------------- dense H = C R C^T by blocked ramps
//  Exactly what H_mult applies for this model (BLocal::ramp_from_rest + C v),
//  for `blk` columns of the identity at a time: dense blocks on the halo,
//  sparse K x dense products.  Explicit models only (diagonal mass).
Mat ramp_dense_H(BLocal& R, Vec proto_L, PetscInt blk, const char* tag)
{
  if (R.ksp) die(std::string(tag) + ": dense ramp needs an explicit (diagonal-mass) model");
  PetscInt L, r0, r1;
  VecGetSize(proto_L, &L);
  VecGetOwnershipRange(proto_L, &r0, &r1);
  const PetscInt m_loc = r1 - r0;
  PetscMPIInt comm_size = 1;
  MPI_Comm_size(g_comm, &comm_size);

  Mat CT;
  MatTranspose(R.C, MAT_INITIAL_MATRIX, &CT);            // n_halo x L
  PetscInt a0, a1;
  MatGetOwnershipRange(CT, &a0, &a1);
  IS rows_is;
  ISCreateStride(g_comm, a1 - a0, a0, 1, &rows_is);

  Mat H;
  MatCreateDense(g_comm, m_loc, m_loc, L, L, NULL, &H);
  PetscScalar* h;
  PetscInt ldh = 0;
  MatDenseGetArrayWrite(H, &h);
  MatDenseGetLDA(H, &ldh);

  const double dt = R.dt, be = R.beta, ga = R.gamma;
  PetscLogDouble t0, t1;
  PetscTime(&t0);
  for (PetscInt j0 = 0; j0 < L; j0 += blk)
  {
    const PetscInt nb = std::min(blk, L - j0);
    const PetscInt base = nb / comm_size, rem = nb % comm_size;
    const PetscInt loc_n = base + (g_rank < rem ? 1 : 0);
    const PetscInt loc_first = j0 + g_rank * base + std::min<PetscInt>(g_rank, rem);
    IS cols_is;
    ISCreateStride(g_comm, loc_n, loc_first, 1, &cols_is);
    Mat Fs, F, U, V, A, Up, Vp, KU = NULL, DV = NULL, Y;
    MatCreateSubMatrix(CT, rows_is, cols_is, MAT_INITIAL_MATRIX, &Fs);
    MatConvert(Fs, MATMPIDENSE, MAT_INITIAL_MATRIX, &F);
    MatDestroy(&Fs);
    for (Mat* M : {&U, &V, &A, &Up, &Vp}) { MatDuplicate(F, MAT_DO_NOT_COPY_VALUES, M); MatZeroEntries(*M); }
    for (int j = 1; j <= R.m; ++j)
    {
      MatCopy(U, Up, SAME_NONZERO_PATTERN);
      MatAXPY(Up, dt, V, SAME_NONZERO_PATTERN);
      MatAXPY(Up, (0.5 - be) * dt * dt, A, SAME_NONZERO_PATTERN);
      MatCopy(V, Vp, SAME_NONZERO_PATTERN);
      MatAXPY(Vp, (1.0 - ga) * dt, A, SAME_NONZERO_PATTERN);
      MatMatMult(R.K, Up, KU ? MAT_REUSE_MATRIX : MAT_INITIAL_MATRIX, PETSC_DETERMINE, &KU);
      MatCopy(F, A, SAME_NONZERO_PATTERN);
      MatScale(A, (double) j / (double) R.m);
      MatAXPY(A, -1.0, KU, SAME_NONZERO_PATTERN);
      if (R.D)
      {
        MatMatMult(R.D, Vp, DV ? MAT_REUSE_MATRIX : MAT_INITIAL_MATRIX, PETSC_DETERMINE, &DV);
        MatAXPY(A, -1.0, DV, SAME_NONZERO_PATTERN);
      }
      MatDiagonalScale(A, R.dinv, NULL);
      MatCopy(Up, U, SAME_NONZERO_PATTERN);
      MatAXPY(U, be * dt * dt, A, SAME_NONZERO_PATTERN);
      MatCopy(Vp, V, SAME_NONZERO_PATTERN);
      MatAXPY(V, ga * dt, A, SAME_NONZERO_PATTERN);
    }
    MatMatMult(R.C, V, MAT_INITIAL_MATRIX, PETSC_DETERMINE, &Y);
    PetscInt y_mloc = 0, ldy = 0, yn = 0;
    MatGetLocalSize(Y, &y_mloc, NULL);
    MatGetSize(Y, NULL, &yn);
    if (y_mloc != m_loc || yn != nb) die(std::string(tag) + ": dense ramp block layout mismatch");
    const PetscScalar* y;
    MatDenseGetArrayRead(Y, &y);
    MatDenseGetLDA(Y, &ldy);
    for (PetscInt c = 0; c < nb; ++c)
      for (PetscInt i = 0; i < m_loc; ++i) h[(j0 + c) * ldh + i] = y[c * ldy + i];
    MatDenseRestoreArrayRead(Y, &y);
    for (Mat* M : {&F, &U, &V, &A, &Up, &Vp, &KU, &DV, &Y}) if (*M) MatDestroy(M);
    ISDestroy(&cols_is);
    if (g_rank == 0 && (((j0 / blk + 1) % 10 == 0) || j0 + nb == L))
    {
      PetscTime(&t1);
      std::cout << "  [" << tag << "] dense ramp progress: " << (j0 + nb) << "/" << L << " cols ("
                << (t1 - t0) << " s)" << std::endl;
    }
  }
  MatDenseRestoreArrayWrite(H, &h);
  MatAssemblyBegin(H, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(H, MAT_FINAL_ASSEMBLY);
  ISDestroy(&rows_is);
  MatDestroy(&CT);
  return H;
}

// ||H - H^T||_F / ||H||_F (printed, never silently symmetrised by the caller)
double asym_F(Mat H)
{
  Mat T;
  MatTranspose(H, MAT_INITIAL_MATRIX, &T);
  PetscReal nh, nd;
  MatNorm(H, NORM_FROBENIUS, &nh);
  MatAYPX(T, -1.0, H, SAME_NONZERO_PATTERN);
  MatNorm(T, NORM_FROBENIUS, &nd);
  MatDestroy(&T);
  return nd / std::max((double) nh, 1e-300);
}

// ---------------------------------------------- HB_MAGIC writer (dense, row-major)
//  Header (48 bytes, native endianness, read by load_hb_matrix):
//    int32 magic, L, m, ngll, nprocs, nband, c0 = 1, c1 = L;  double dt, chk
void dump_hb_magic(Mat H, const std::string& path, int m, int ngll, double dt, double chk)
{
  constexpr int32_t HB_MAGIC = 20260502;
  PetscInt L, r0, r1, ld;
  MatGetSize(H, &L, NULL);
  MatGetOwnershipRange(H, &r0, &r1);
  PetscMPIInt nprocs;
  MPI_Comm_size(g_comm, &nprocs);
  MPI_File fh;
  if (MPI_File_open(g_comm, path.c_str(), MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &fh) != MPI_SUCCESS)
    die("cannot open " + path + " for writing");
  MPI_File_set_size(fh, 0);
  if (g_rank == 0)
  {
    int32_t hi[8] = {HB_MAGIC, (int32_t) L, (int32_t) m, (int32_t) ngll, (int32_t) nprocs, 0, 1, (int32_t) L};
    double hd[2] = {dt, chk};
    MPI_File_write_at(fh, 0, hi, 8, MPI_INT, MPI_STATUS_IGNORE);
    MPI_File_write_at(fh, 32, hd, 2, MPI_DOUBLE, MPI_STATUS_IGNORE);
  }
  const PetscScalar* a;
  MatDenseGetArrayRead(H, &a);
  MatDenseGetLDA(H, &ld);
  std::vector<double> row((size_t) L);
  for (PetscInt i = r0; i < r1; ++i)
  {
    for (PetscInt j = 0; j < L; ++j) row[(size_t) j] = PetscRealPart(a[j * ld + (i - r0)]);
    const MPI_Offset off = 48 + (MPI_Offset) i * (MPI_Offset) L * (MPI_Offset) sizeof(double);
    MPI_File_write_at(fh, off, row.data(), (int) L, MPI_DOUBLE, MPI_STATUS_IGNORE);
  }
  MatDenseRestoreArrayRead(H, &a);
  MPI_File_close(&fh);
  if (g_rank == 0)
    std::cout << "  wrote HB_MAGIC dense " << L << " x " << L << " (m " << m << ", dt " << dt << ") -> " << path << std::endl;
}

} // namespace
