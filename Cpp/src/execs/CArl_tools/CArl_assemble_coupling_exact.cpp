/**
 * \file CArl_assemble_coupling_exact.cpp
 *
 * CArl-SSI: Arlequin coupling matrices C_A, C_B, C_M with EXACT shape
 * functions on CArl's intersection meshes, for an A model (libMesh finite
 * elements, LAGRANGE on the mesh's own elements: HEX8/HEX27/TET4/TET10...)
 * and a B model + mediator given as spectral elements: a geometric HEX8 or
 * HEX27 mesh whose GLL nodes of order p are placed at run time through the
 * element's geometric map (SEM3D's hypo/sub-parametric elements).
 *
 * Differences with CArl_assemble_coupling:
 *  - shape functions are evaluated at each physical quadrature point by
 *    inverse-mapping it into the parent element of A, B and the mediator
 *    (CArl uses the P1 interpolation of the parent shapes on each tet);
 *  - B / mediator basis = tensor GLL Lagrange of order p (any p), not the
 *    libMesh Lagrange basis of the B mesh;
 *  - C_B and C_M are integrals over whole mediator elements (the mediator is
 *    B restricted to the band, so every B / mediator element pair is the same
 *    element): tensor Gauss rule on the hex, no intersection needed;
 *  - C_A uses CArl's tetrahedral intersections (CArl_build_intersections,
 *    MediatorMesh UseRestricted_B) with a total-degree Gauss rule on each tet.
 *
 * Weak form (identical to CArl's weak_formulations / Romain's box assembler):
 *   C(i c, j d) = int  l2 phi_i phi_j delta_cd
 *                    + h1 ( dphi_i/dx_d dphi_j/dx_c + delta_cd grad phi_i . grad phi_j ),
 *   l2 = kappa / e^2, h1 = kappa.
 *
 * Dofs are numbered by node coordinates (compact ids, written to
 * table_{A,B,M}.txt as "id comp x y z"), so the matrices map to any global
 * numbering (libMesh dof map, SEM3D GLL nodes) by coordinates.
 *
 * Input (GetPot, -i file):
 *   MeshA  <gmsh>          OrderA 1|2       (2: all_second_order -> HEX27)
 *   MeshB  <gmsh>          GeometryB 1|2    (2: HEX8 -> HEX27 geometry)
 *   OrderB <p>             OrderMediator <p> (default OrderB)
 *   InterBase <CArl intersection output base>  InterFiles <n files>
 *   CouplingWidth <e>      CouplingRigidity <kappa>
 *   QuadratureExtra <k>    (default 0: rule degree = exact degree + k)
 *   OutputFolder <dir>
 *
 * Checks printed: covered volume per mediator element (= element volume),
 * every quadrature point inside the parent elements of A and B, and the
 * partition-of-unity identity sum_j C_A(i, j) = sum_j C_B(i, j) per component
 * (A and B reproduce constants).
 */
#include "carl_headers.h"

#include "libmesh/fe.h"
#include "libmesh/fe_map.h"
#include "libmesh/fe_interface.h"
#include "libmesh/quadrature_gauss.h"
#include "libmesh/exodusII_io.h"

#include <array>
#include <map>
#include <fstream>
#include <iomanip>
#include <sys/stat.h>

namespace
{
using libMesh::Point;
using libMesh::Real;
typedef std::array<long long, 4> Key;   // node coordinates (1 nm) + component

[[noreturn]] void die(const std::string& m) { std::cerr << "[exact] error: " << m << std::endl; MPI_Abort(MPI_COMM_WORLD, 2); throw 0; }
void require(bool ok, const std::string& m) { if (!ok) die(m); }

Key key(const Point& x, int c)
{
  return Key{{std::llround(x(0) * 1e9), std::llround(x(1) * 1e9), std::llround(x(2) * 1e9), c}};
}

// ---------------------------------------------------------------- 1D GLL
std::vector<Real> gll_nodes(int p)
{
  std::vector<Real> x(p + 1);
  for (int i = 0; i <= p; ++i) x[i] = -std::cos(M_PI * i / p);
  if (p == 1) return x;
  for (int i = 1; i < p; ++i)                 // Newton on P_p'(x) (interior GLL nodes)
    for (int it = 0; it < 100; ++it)
    {
      Real P0 = 1, P1 = x[i], d0 = 0, d1 = 1, dd0 = 0, dd1 = 0;
      for (int n = 2; n <= p; ++n)
      {
        Real P2 = ((2 * n - 1) * x[i] * P1 - (n - 1) * P0) / n;
        Real d2 = d0 + (2 * n - 1) * P1;                       // P_n' = P_{n-2}' + (2n-1) P_{n-1}
        Real dd2 = dd0 + (2 * n - 1) * d1;
        P0 = P1; P1 = P2; d0 = d1; d1 = d2; dd0 = dd1; dd1 = dd2;
      }
      Real dx = d1 / dd1; x[i] -= dx;
      if (std::abs(dx) < 1e-16) break;
    }
  return x;
}

// Lagrange basis on nodes z at s: values l[i], derivatives dl[i]
void lagrange(const std::vector<Real>& z, Real s, std::vector<Real>& l, std::vector<Real>& dl)
{
  const int n = z.size(); l.assign(n, 0); dl.assign(n, 0);
  for (int i = 0; i < n; ++i)
  {
    Real v = 1, d = 0;
    for (int j = 0; j < n; ++j)
    {
      if (j == i) continue;
      Real f = (s - z[j]) / (z[i] - z[j]);
      d = d * f + v / (z[i] - z[j]);
      v *= f;
    }
    l[i] = v; dl[i] = d;
  }
}

// ------------------------------------------------- geometric map of an Elem
// x(xi) and J = dx/dxi from the element's own LAGRANGE map (HEX8 / HEX27 / ...)
void geo_map(const libMesh::Elem* e, const Point& xi, Point& x, libMesh::RealTensor& J)
{
  const libMesh::Order o = e->default_order();
  x = Point(0, 0, 0); J = libMesh::RealTensor();
  for (unsigned n = 0; n < e->n_nodes(); ++n)
  {
    const Point& X = e->point(n);
    Real N = libMesh::FE<3, libMesh::LAGRANGE>::shape(e->type(), o, n, xi);
    x += N * X;
    for (unsigned b = 0; b < 3; ++b)
    {
      Real dN = libMesh::FE<3, libMesh::LAGRANGE>::shape_deriv(e->type(), o, n, b, xi);
      for (unsigned a = 0; a < 3; ++a) J(a, b) += X(a) * dN;
    }
  }
}

// Damped Newton inverse map (the element's own geometric map); returns false if outside
bool inverse(const libMesh::Elem* e, const Point& x, Point& xi, Real tol = 1e-12)
{
  // Use a safe loose tolerance in libMesh (1e-14 can trigger sentinel blow-up on HEX27)
  xi = libMesh::FEMap::inverse_map(3, e, x, 1e-6, /*secure*/ false);
  if (!std::isfinite(xi(0)) || !std::isfinite(xi(1)) || !std::isfinite(xi(2)) ||
      !libMesh::FEInterface::on_reference_element(xi, e->type(), 0.5))
  {
    const bool is_tet = (e->type() == libMesh::TET4 || e->type() == libMesh::TET10);
    xi = is_tet ? Point(0.25, 0.25, 0.25) : Point(0.0, 0.0, 0.0);
  }
  const Real target = 1e-13 * (1.0 + x.norm());
  Point y; libMesh::RealTensor J;
  for (int it = 0; it < 25; ++it)
  {
    geo_map(e, xi, y, J);
    Point r = x - y;
    const Real rn = r.norm();
    if (rn <= target) break;
    const Real det = J.det();
    if (!std::isfinite(det) || std::abs(det) < 1e-30) break;
    Point dxi = J.inverse() * r;
    Real alpha = 1.0;
    for (int ls = 0; ls < 8; ++ls)
    {
      Point xi_try = xi + alpha * dxi, y_try; libMesh::RealTensor J_try;
      geo_map(e, xi_try, y_try, J_try);
      if ((x - y_try).norm() < rn || alpha <= 1.0 / 128.0) { xi = xi_try; break; }
      alpha *= 0.5;
    }
  }
  return libMesh::FEInterface::on_reference_element(xi, e->type(), tol);
}

// ------------------------------------------------------------- the spaces
struct Basis { Real v; Point g; };   // value and physical gradient

struct Space
{
  // one entry per element: compact ids of its scalar nodes (component added later)
  std::vector<std::vector<int>> nodes;
  std::vector<Point> xyz;            // node coordinates (compact id)
  std::map<Key, int> id;             // coordinates -> compact id
  int add(const Point& x)
  {
    auto q = id.emplace(key(x, 0), (int)xyz.size());
    if (q.second) xyz.push_back(x);
    return q.first->second;
  }
};

// A: LAGRANGE of the element's own order, nodes = element nodes
void eval_lagrange(const libMesh::Elem* e, const Point& xi, std::vector<Basis>& b)
{
  Point x; libMesh::RealTensor J; geo_map(e, xi, x, J);
  libMesh::RealTensor Ji = J.inverse();
  const libMesh::Order o = e->default_order();
  b.resize(e->n_nodes());
  for (unsigned n = 0; n < e->n_nodes(); ++n)
  {
    b[n].v = libMesh::FE<3, libMesh::LAGRANGE>::shape(e->type(), o, n, xi);
    Point d;
    for (unsigned k = 0; k < 3; ++k) d(k) = libMesh::FE<3, libMesh::LAGRANGE>::shape_deriv(e->type(), o, n, k, xi);
    for (unsigned a = 0; a < 3; ++a) { Real s = 0; for (unsigned k = 0; k < 3; ++k) s += Ji(k, a) * d(k); b[n].g(a) = s; }
  }
}

// B / mediator: tensor GLL Lagrange of order p in the element's reference cube
// (libMesh HEX reference = [-1, 1]^3), node (i, j, k) at F(z_i, z_j, z_k)
struct GLL
{
  int p; std::vector<Real> z;
  explicit GLL(int p_) : p(p_), z(gll_nodes(p_)) {}
  void nodes(const libMesh::Elem* e, Space& S) const
  {
    std::vector<int> ids;
    for (int k = 0; k <= p; ++k) for (int j = 0; j <= p; ++j) for (int i = 0; i <= p; ++i)
    {
      Point x; libMesh::RealTensor J; geo_map(e, Point(z[i], z[j], z[k]), x, J);
      ids.push_back(S.add(x));
    }
    S.nodes.push_back(ids);
  }
  void eval(const libMesh::Elem* e, const Point& xi, std::vector<Basis>& b) const
  {
    Point x; libMesh::RealTensor J; geo_map(e, xi, x, J);
    libMesh::RealTensor Ji = J.inverse();
    std::vector<Real> l[3], dl[3];
    for (int a = 0; a < 3; ++a) lagrange(z, xi(a), l[a], dl[a]);
    b.resize((p + 1) * (p + 1) * (p + 1));
    int n = 0;
    for (int k = 0; k <= p; ++k) for (int j = 0; j <= p; ++j) for (int i = 0; i <= p; ++i, ++n)
    {
      b[n].v = l[0][i] * l[1][j] * l[2][k];
      Point d(dl[0][i] * l[1][j] * l[2][k], l[0][i] * dl[1][j] * l[2][k], l[0][i] * l[1][j] * dl[2][k]);
      for (unsigned a = 0; a < 3; ++a) { Real s = 0; for (unsigned q = 0; q < 3; ++q) s += Ji(q, a) * d(q); b[n].g(a) = s; }
    }
  }
};

// sparse accumulator: (row, col) -> value, rows/cols = compact scalar id * 3 + comp
typedef std::map<std::pair<int, int>, Real> Sparse;

// dense local block: L[(3 i + c) * 3 ns + 3 j + d]
struct Local
{
  int nm = 0, ns = 0; std::vector<Real> L;
  void reset(int m, int s) { nm = m; ns = s; L.assign(9 * (std::size_t)m * s, 0); }
  void add(const std::vector<Basis>& bm, const std::vector<Basis>& bs, Real w, Real l2, Real h1)
  {
    const std::size_t ld = 3 * (std::size_t)ns;
    for (int i = 0; i < nm; ++i)
      for (int j = 0; j < ns; ++j)
      {
        const Real dot = bm[i].g * bs[j].g, vv = bm[i].v * bs[j].v;
        for (int c = 0; c < 3; ++c)
        {
          Real* row = &L[(3 * i + c) * ld + 3 * j];
          for (int d = 0; d < 3; ++d) row[d] += w * h1 * bm[i].g(d) * bs[j].g(c);
          row[c] += w * (l2 * vv + h1 * dot);
        }
      }
  }
  void scatter(Sparse& C, const std::vector<int>& rm, const std::vector<int>& cs) const
  {
    const std::size_t ld = 3 * (std::size_t)ns;
    for (int i = 0; i < nm; ++i) for (int c = 0; c < 3; ++c)
      for (int j = 0; j < ns; ++j) for (int d = 0; d < 3; ++d)
      {
        const Real v = L[(3 * i + c) * ld + 3 * j + d];
        if (v != 0) C[{3 * rm[i] + c, 3 * cs[j] + d}] += v;
      }
  }
};

// gather a distributed Sparse on rank 0 (sum)
void reduce(Sparse& S, const libMesh::Parallel::Communicator& comm)
{
  std::vector<int> r, c; std::vector<Real> v;
  for (auto& e : S) { r.push_back(e.first.first); c.push_back(e.first.second); v.push_back(e.second); }
  comm.gather(0, r); comm.gather(0, c); comm.gather(0, v);
  S.clear();
  if (comm.rank() == 0) for (std::size_t i = 0; i < r.size(); ++i) S[{r[i], c[i]}] += v[i];
}

void put32(std::ostream& f, std::uint32_t n) { for (int i = 3; i >= 0; --i) f.put(char((n >> (8 * i)) & 255)); }
void put64(std::ostream& f, double x) { std::uint64_t b; std::memcpy(&b, &x, 8); for (int i = 7; i >= 0; --i) f.put(char((b >> (8 * i)) & 255)); }

void save(const Sparse& S, int nr, int nc, const std::string& path)
{
  std::vector<std::vector<std::pair<int, Real>>> rows(nr);
  for (auto& e : S) if (e.second != 0) rows[e.first.first].push_back({e.first.second, e.second});
  std::size_t nnz = 0; for (auto& r : rows) nnz += r.size();
  std::ofstream f(path, std::ios::binary); require(bool(f), "cannot open " + path);
  put32(f, 1211216); put32(f, nr); put32(f, nc); put32(f, nnz);
  for (auto& r : rows) put32(f, r.size());
  for (auto& r : rows) for (auto& e : r) put32(f, e.first);
  for (auto& r : rows) for (auto& e : r) put64(f, e.second);
  require(bool(f), "write failed " + path);
  std::ofstream(path + ".info") << "-matload_block_size 1\n";
  std::cout << "[exact] " << path << ": " << nr << " x " << nc << ", nnz " << nnz << std::endl;
}

void save_table(const Space& S, const std::string& path)
{
  std::ofstream f(path); f << "# map_id comp x y z\n" << std::setprecision(15);
  for (std::size_t n = 0; n < S.xyz.size(); ++n)
    for (int c = 0; c < 3; ++c)
      f << 3 * n + c << " " << c << " " << S.xyz[n](0) << " " << S.xyz[n](1) << " " << S.xyz[n](2) << "\n";
}

Real hex_volume(const libMesh::Elem* e, int q)
{
  libMesh::QGauss qr(3, libMesh::Order(q)); qr.init(libMesh::HEX8);
  Real v = 0;
  for (unsigned i = 0; i < qr.n_points(); ++i) { Point x; libMesh::RealTensor J; geo_map(e, qr.qp(i), x, J); v += qr.w(i) * J.det(); }
  return v;
}
} // namespace

int main(int argc, char** argv)
{
  libMesh::LibMeshInit init(argc, argv);
  libMesh::Parallel::Communicator& comm = init.comm();
  const int rank = comm.rank(), np = comm.size();

  GetPot cl(argc, argv), fp;
  require(cl.search(2, "-i", "--inputfile"), "usage: CArl_assemble_coupling_exact -i params");
  fp.parse_input_file(cl.next(std::string()), "#", "\n", " \t\n");
  auto str = [&](const char* k) { require(fp.search(k), std::string("missing key ") + k); return fp.next(std::string()); };
  auto stropt = [&](const char* k, const std::string& d) { return fp.search(k) ? fp.next(d) : d; };
  auto num = [&](const char* k, double d) { return fp.search(k) ? fp.next(d) : d; };
  const std::string meshA = str("MeshA"), meshB = str("MeshB"), out = str("OutputFolder");
  const std::string typeA = stropt("TypeA", "LAGRANGE");
  const bool A_gll = (typeA == "GLL");
  require(typeA == "LAGRANGE" || A_gll, "TypeA must be LAGRANGE or GLL");
  const int nestedA = (int) num("NestedHexA", 0);
  const std::string inter = nestedA ? stropt("InterBase", "") : str("InterBase");
  const int orderA = (int) num("OrderA", 1), geoA = (int) num("GeometryA", 1);
  const int geoB = (int) num("GeometryB", 1), pB = (int) num("OrderB", 1);
  const int pM = (int) num("OrderMediator", pB), nfiles = (int) num("InterFiles", 1), qextra = (int) num("QuadratureExtra", 0);
  const Real e = num("CouplingWidth", -1), kappa = num("CouplingRigidity", -1);
  require(e > 0 && kappa > 0 && pB >= 1 && pM >= 1 && (geoA == 1 || geoA == 2) && (geoB == 1 || geoB == 2), "bad parameters");
  require(A_gll ? (orderA >= 1) : (orderA == 1 || orderA == 2), "bad OrderA");
  const Real l2 = kappa / (e * e), h1 = kappa;

  // meshes: replicated, read exactly as CArl_build_intersections / CArl_assemble_coupling
  libMesh::ReplicatedMesh A(comm, 3), B(comm, 3);
  A.read(meshA); A.prepare_for_use();
  B.read(meshB); B.prepare_for_use();
  if ((!A_gll && orderA == 2) || (A_gll && geoA == 2)) A.all_second_order(true);
  if (geoB == 2) B.all_second_order(true);
  if (rank == 0)
    std::cout << "[exact] A: " << A.n_elem() << " elements, " << (A_gll ? "GLL" : "LAGRANGE") << " order " << orderA
              << (nestedA ? " (NestedHexA=1)" : "")
              << " | B: " << B.n_elem() << " elements, geometry HEX" << (geoB == 1 ? 8 : 27) << ", GLL order " << pB
              << ", mediator GLL order " << pM << " | l2 = " << l2 << ", h1 = " << h1 << std::endl;

  // intersections: either CArl tets (general) or direct nested A-hex inside B-hex pairs
  struct Tet { std::array<Point, 4> x; int a, b; };
  std::vector<Tet> tets;
  std::vector<std::pair<int, int>> nested_pairs; // (ea_id, eb_id)
  std::set<int> bandB;
  if (nestedA)
  {
    // Build uniform 3D spatial hash over B element bounding boxes
    Point bmin(1e30, 1e30, 1e30), bmax(-1e30, -1e30, -1e30);
    struct BBox { int id; Point lo, hi; };
    std::vector<BBox> bbs;
    bbs.reserve(B.n_elem());
    for (const auto el : B.element_ptr_range())
    {
      Point lo(1e30, 1e30, 1e30), hi(-1e30, -1e30, -1e30);
      for (unsigned n = 0; n < el->n_nodes(); ++n)
      {
        const Point& P = el->point(n);
        for (int d = 0; d < 3; ++d) { lo(d) = std::min(lo(d), P(d)); hi(d) = std::max(hi(d), P(d)); }
      }
      for (int d = 0; d < 3; ++d) { bmin(d) = std::min(bmin(d), lo(d)); bmax(d) = std::max(bmax(d), hi(d)); }
      bbs.push_back({(int) el->id(), lo, hi});
    }
    const int NB = 32;
    Point span = bmax - bmin;
    for (int d = 0; d < 3; ++d) if (span(d) <= 0) span(d) = 1.0;
    std::vector<std::vector<int>> grid(NB * NB * NB);
    auto bidx = [&](Real v, int d) -> int {
      int i = (int) std::floor((v - bmin(d)) / span(d) * NB);
      return std::max(0, std::min(NB - 1, i));
    };
    for (std::size_t idx = 0; idx < bbs.size(); ++idx)
    {
      int i0 = bidx(bbs[idx].lo(0), 0), i1 = bidx(bbs[idx].hi(0), 0);
      int j0 = bidx(bbs[idx].lo(1), 1), j1 = bidx(bbs[idx].hi(1), 1);
      int k0 = bidx(bbs[idx].lo(2), 2), k1 = bidx(bbs[idx].hi(2), 2);
      for (int k = k0; k <= k1; ++k)
        for (int j = j0; j <= j1; ++j)
          for (int i = i0; i <= i1; ++i)
            grid[(k * NB + j) * NB + i].push_back((int) idx);
    }
    for (const auto ea : A.element_ptr_range())
    {
      const Point c = ea->vertex_average();
      bool out_box = false;
      for (int d = 0; d < 3; ++d) if (c(d) < bmin(d) - 1e-7 || c(d) > bmax(d) + 1e-7) out_box = true;
      if (out_box) continue;
      int gi = bidx(c(0), 0), gj = bidx(c(1), 1), gk = bidx(c(2), 2);
      int match_b = -1;
      for (int bi : grid[(gk * NB + gj) * NB + gi])
      {
        const BBox& bb = bbs[bi];
        if (c(0) < bb.lo(0) - 1e-7 || c(0) > bb.hi(0) + 1e-7 ||
            c(1) < bb.lo(1) - 1e-7 || c(1) > bb.hi(1) + 1e-7 ||
            c(2) < bb.lo(2) - 1e-7 || c(2) > bb.hi(2) + 1e-7) continue;
        const libMesh::Elem* eb = B.elem_ptr(bb.id);
        Point xb;
        if (inverse(eb, c, xb, 1e-8)) { match_b = bb.id; break; }
      }
      if (match_b < 0) continue; // A element is outside B (e.g. inside F core hole)
      const libMesh::Elem* eb = B.elem_ptr(match_b);
      for (unsigned v = 0; v < ea->n_vertices(); ++v)
      {
        Point xb;
        require(inverse(eb, ea->point(v), xb, 1e-6),
                "NestedHexA=1: A element straddles a B element boundary; use NestedHexA=0 with InterBase");
      }
      nested_pairs.push_back({(int) ea->id(), match_b});
      bandB.insert(match_b);
    }
    if (rank == 0)
      std::cout << "[exact] nested hexes: " << nested_pairs.size() << " A elements in "
                << bandB.size() << " mediator (band B) elements" << std::endl;
  }
  else
  {
    for (int f = 0; f < nfiles; ++f)
    {
      const std::string base = inter + "_r_" + std::to_string(f) + "_n_" + std::to_string(nfiles);
      libMesh::ReplicatedMesh I(comm, 3); I.allow_renumbering(false); I.read(base + ".e"); I.prepare_for_use();
      std::ifstream t(base + "_inter_table.dat"); require(bool(t), "cannot open " + base + "_inter_table.dat");
      int nI, nT, nP; t >> nI >> nT >> nP;
      for (int i = 0; i < nI; ++i)
      {
        int id, ea, eb, n; t >> id >> ea >> eb >> n; require(bool(t), "truncated table " + base);
        bandB.insert(eb);
        for (int k = 0; k < n; ++k)
        {
          int tid; t >> tid;
          const libMesh::Elem* el = I.elem_ptr(tid);
          require(el->type() == libMesh::TET4, "intersection element is not a TET4");
          Tet T; for (int v = 0; v < 4; ++v) T.x[v] = el->point(v);
          T.a = ea; T.b = eb; tets.push_back(T);
        }
      }
    }
    if (rank == 0) std::cout << "[exact] intersections: " << tets.size() << " tets, " << bandB.size() << " mediator (band B) elements" << std::endl;
  }

  // spaces (built identically on every rank)
  Space SA, SB, SM; GLL gA(orderA), gB(pB), gM(pM);
  std::map<int, int> elA, elB, elM;               // mesh element id -> index in Space
  auto register_A = [&](int ea_id) {
    if (elA.count(ea_id)) return;
    const libMesh::Elem* el = A.elem_ptr(ea_id);
    if (A_gll) { elA[ea_id] = SA.nodes.size(); gA.nodes(el, SA); }
    else
    {
      std::vector<int> ids;
      for (unsigned n = 0; n < el->n_nodes(); ++n) ids.push_back(SA.add(el->point(n)));
      elA[ea_id] = SA.nodes.size(); SA.nodes.push_back(ids);
    }
  };
  if (nestedA) { for (const auto& pr : nested_pairs) register_A(pr.first); }
  else         { for (const auto& T : tets) register_A(T.a); }
  for (int b : bandB) { elM[b] = SM.nodes.size(); gM.nodes(B.elem_ptr(b), SM); }
  for (const auto el : B.element_ptr_range()) { elB[el->id()] = SB.nodes.size(); gB.nodes(el, SB); }
  const int nM = 3 * SM.xyz.size(), nA = 3 * SA.xyz.size(), nB = 3 * SB.xyz.size();
  if (rank == 0) std::cout << "[exact] dofs: mediator " << nM << ", A (band elements) " << nA << ", B (all) " << nB << std::endl;

  Sparse CA, CB, CM;
  Real vol_hex = 0, vol_tet = 0, worst_out = 0; long outside = 0, nqp = 0;

  // C_B and C_M: whole mediator elements, tensor Gauss of order 2 max(pB, pM) + 2 + extra (exact if affine)
  {
    libMesh::QGauss qr(3, libMesh::Order(2 * std::max(pB, pM) + 2 + qextra)); qr.init(libMesh::HEX8);
    int k = 0;
    for (int b : bandB)
    {
      if (k++ % np != rank) continue;
      const libMesh::Elem* el = B.elem_ptr(b);
      std::vector<int> rm(SM.nodes[elM[b]]), cb(SB.nodes[elB[b]]);
      std::vector<Basis> bm, bb; Local LB, LM;
      LB.reset(rm.size(), cb.size()); LM.reset(rm.size(), rm.size());
      for (unsigned q = 0; q < qr.n_points(); ++q)
      {
        Point x; libMesh::RealTensor J; geo_map(el, qr.qp(q), x, J);
        const Real w = qr.w(q) * J.det(); vol_hex += w;
        gM.eval(el, qr.qp(q), bm);
        if (pM == pB) bb = bm; else gB.eval(el, qr.qp(q), bb);
        LB.add(bm, bb, w, l2, h1); LM.add(bm, bm, w, l2, h1);
      }
      LB.scatter(CB, rm, cb); LM.scatter(CM, rm, rm);
    }
  }
  // C_A: either nested-hex tensor Gauss (exact on affine sub-hexes) or CArl's tets
  if (nestedA)
  {
    const int deg = pM + orderA + 2 + qextra;
    libMesh::QGauss qr(3, libMesh::Order(deg)); qr.init(libMesh::HEX8);
    std::vector<Basis> bm, ba; Local LA;
    for (std::size_t idx = 0; idx < nested_pairs.size(); ++idx)
    {
      if ((int)(idx % np) != rank) continue;
      const libMesh::Elem* ea = A.elem_ptr(nested_pairs[idx].first);
      const libMesh::Elem* eb = B.elem_ptr(nested_pairs[idx].second);
      const std::vector<int>& rm = SM.nodes[elM[nested_pairs[idx].second]];
      const std::vector<int>& ca = SA.nodes[elA[nested_pairs[idx].first]];
      LA.reset(rm.size(), ca.size());
      for (unsigned q = 0; q < qr.n_points(); ++q, ++nqp)
      {
        const Point& xa = qr.qp(q);
        Point x; libMesh::RealTensor Ja; geo_map(ea, xa, x, Ja);
        const Real w = qr.w(q) * std::abs(Ja.det());
        vol_tet += w;
        Point xb;
        bool inb = inverse(eb, x, xb, 1e-8);
        if (!inb)
        {
          ++outside;
          for (int a = 0; a < 3; ++a) worst_out = std::max(worst_out, std::abs(xb(a)) - 1);
        }
        gM.eval(eb, xb, bm);
        if (A_gll) gA.eval(ea, xa, ba); else eval_lagrange(ea, xa, ba);
        LA.add(bm, ba, w, l2, h1);
      }
      LA.scatter(CA, rm, ca);
    }
  }
  else
  {
    const int deg = 3 * (pM + orderA) + qextra;
    libMesh::QGauss qr(3, libMesh::Order(deg)); qr.init(libMesh::TET4);
    std::vector<Basis> bm, ba; Local LA;
    for (std::size_t t = 0; t < tets.size(); ++t)
    {
      if ((int)(t % np) != rank) continue;
      const Tet& T = tets[t];
      const libMesh::Elem* ea = A.elem_ptr(T.a); const libMesh::Elem* eb = B.elem_ptr(T.b);
      const Point e1 = T.x[1] - T.x[0], e2 = T.x[2] - T.x[0], e3 = T.x[3] - T.x[0];
      const Real det = std::abs(e1 * e2.cross(e3));          // reference TET4 volume = 1/6
      vol_tet += det / 6;
      const std::vector<int>& rm = SM.nodes[elM[T.b]]; const std::vector<int>& ca = SA.nodes[elA[T.a]];
      LA.reset(rm.size(), ca.size());
      for (unsigned q = 0; q < qr.n_points(); ++q, ++nqp)
      {
        const Point& r = qr.qp(q);
        const Point x = T.x[0] + r(0) * e1 + r(1) * e2 + r(2) * e3;
        const Real w = qr.w(q) * det;
        Point xa, xb;
        bool ina = inverse(ea, x, xa, 1e-8), inb = inverse(eb, x, xb, 1e-8);
        if (!ina || !inb)
        {
          ++outside;
          for (int a = 0; a < 3; ++a) worst_out = std::max(worst_out, std::max(std::abs(xa(a)), std::abs(xb(a))) - 1);
        }
        gM.eval(eb, xb, bm);
        if (A_gll) gA.eval(ea, xa, ba); else eval_lagrange(ea, xa, ba);
        LA.add(bm, ba, w, l2, h1);
      }
      LA.scatter(CA, rm, ca);
    }
  }
  comm.sum(vol_hex); comm.sum(vol_tet); comm.sum(outside); comm.sum(nqp); comm.max(worst_out);
  reduce(CA, comm); reduce(CB, comm); reduce(CM, comm);
  if (rank == 0)
  {
    std::cout << std::setprecision(15) << "[exact] volume: mediator elements " << vol_hex << ", A integration " << vol_tet
              << " (rel. diff " << std::abs(vol_hex - vol_tet) / vol_hex << ")" << std::endl;
    std::cout << "[exact] C_A quadrature points: " << nqp << ", outside a parent element: " << outside
              << " (worst excess " << worst_out << ")" << std::endl;
    // partition of unity (deg 0) and linear field reproduction (deg 1)
    std::vector<Real> sA(nM, 0), sB(nM, 0), sM(nM, 0);
    std::vector<Real> lA(nM, 0), lB(nM, 0), lM(nM, 0);
    auto lin_val = [](const Point& P, int c) {
      return (c == 0) ? (0.3 * P(0) - 0.7 * P(1) + 0.2 * P(2))
           : (c == 1) ? (-0.4 * P(0) + 0.5 * P(1) + 0.6 * P(2))
                      : (0.8 * P(0) + 0.1 * P(1) - 0.9 * P(2));
    };
    for (auto& x : CA) { sA[x.first.first] += x.second; lA[x.first.first] += x.second * lin_val(SA.xyz[x.first.second / 3], x.first.second % 3); }
    for (auto& x : CB) { sB[x.first.first] += x.second; lB[x.first.first] += x.second * lin_val(SB.xyz[x.first.second / 3], x.first.second % 3); }
    for (auto& x : CM) { sM[x.first.first] += x.second; lM[x.first.first] += x.second * lin_val(SM.xyz[x.first.second / 3], x.first.second % 3); }
    Real dA = 0, dB = 0, n = 0, dlA = 0, dlB = 0, nl = 0;
    for (int i = 0; i < nM; ++i)
    {
      dA += std::pow(sA[i] - sM[i], 2); dB += std::pow(sB[i] - sM[i], 2); n += sM[i] * sM[i];
      dlA += std::pow(lA[i] - lM[i], 2); dlB += std::pow(lB[i] - lM[i], 2); nl += lM[i] * lM[i];
    }
    std::cout << "[exact] constant field: ||C_A 1 - C_M 1|| / ||C_M 1|| = " << std::sqrt(dA / n)
              << " ; ||C_B 1 - C_M 1|| / . = " << std::sqrt(dB / n) << std::endl;
    std::cout << "[exact] linear field:   ||C_A x - C_M x|| / ||C_M x|| = " << std::sqrt(dlA / std::max(nl, 1e-30))
              << " ; ||C_B x - C_M x|| / . = " << std::sqrt(dlB / std::max(nl, 1e-30)) << std::endl;
    struct stat st; require(stat(out.c_str(), &st) == 0 && S_ISDIR(st.st_mode), "OutputFolder must exist");
    save(CA, nM, nA, out + "/coupling_matrix_macro.petscmat");
    save(CB, nM, nB, out + "/coupling_matrix_micro.petscmat");
    save(CM, nM, nM, out + "/coupling_matrix_mediator.petscmat");
    save_table(SA, out + "/table_A.txt"); save_table(SB, out + "/table_B.txt"); save_table(SM, out + "/table_M.txt");
  }
  return 0;
}
