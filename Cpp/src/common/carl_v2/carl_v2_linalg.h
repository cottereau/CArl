#ifndef CARL_V2_LINALG_H
#define CARL_V2_LINALG_H

#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <numeric>
#include <vector>

#include <petscblaslapack.h>

namespace carl_v2 {

// Small dense symmetric Cholesky factorization: A (n x n, row-major) -> lower L (row-major).
// Returns true on SPD success, false if non-positive pivot encountered.
inline bool chol_factor(int n, const std::vector<double> &A, std::vector<double> &L) {
    L.assign(static_cast<size_t>(n * n), 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            double s = 0.5 * (A[static_cast<size_t>(i * n + j)] + A[static_cast<size_t>(j * n + i)]);
            for (int k = 0; k < j; ++k)
                s -= L[static_cast<size_t>(i * n + k)] * L[static_cast<size_t>(j * n + k)];
            if (i == j) {
                if (s <= 1e-30) return false;
                L[static_cast<size_t>(i * n + j)] = std::sqrt(s);
            } else {
                L[static_cast<size_t>(i * n + j)] = s / L[static_cast<size_t>(j * n + j)];
            }
        }
    }
    return true;
}

// Solve (L L^T) x = b given lower Cholesky factor L (n x n, row-major).
inline void chol_solve(int n, const std::vector<double> &L,
                       const std::vector<double> &b, std::vector<double> &x) {
    x.resize(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        double s = b[static_cast<size_t>(i)];
        for (int k = 0; k < i; ++k) s -= L[static_cast<size_t>(i * n + k)] * x[static_cast<size_t>(k)];
        x[static_cast<size_t>(i)] = s / L[static_cast<size_t>(i * n + i)];
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = x[static_cast<size_t>(i)];
        for (int k = i + 1; k < n; ++k) s -= L[static_cast<size_t>(k * n + i)] * x[static_cast<size_t>(k)];
        x[static_cast<size_t>(i)] = s / L[static_cast<size_t>(i * n + i)];
    }
}

// Solve upper triangular U x = b (U is n x n, row-major).
inline void utri_solve(int n, const std::vector<double> &U,
                       const std::vector<double> &b, std::vector<double> &x) {
    x.resize(static_cast<size_t>(n));
    for (int i = n - 1; i >= 0; --i) {
        double s = b[static_cast<size_t>(i)];
        for (int k = i + 1; k < n; ++k) s -= U[static_cast<size_t>(i * n + k)] * x[static_cast<size_t>(k)];
        const double d = U[static_cast<size_t>(i * n + i)];
        x[static_cast<size_t>(i)] = (std::abs(d) > 1e-30) ? (s / d) : 0.0;
    }
}

// Solve symmetric generalized eigenproblem A Y = B Y diag(evals) via LAPACK dsygv.
// Inputs A, B are n x n row-major symmetric (B SPD). Outputs evals[n] ascending and Y_cols[j][i] = Y(i,j).
inline bool sym_gen_eig(int n, const std::vector<double> &A_in, const std::vector<double> &B_in,
                        std::vector<double> &evals, std::vector<std::vector<double>> &Y_cols) {
    if (n <= 0) return false;
    // Column-major copies for LAPACK
    std::vector<PetscScalar> A(static_cast<size_t>(n * n)), B(static_cast<size_t>(n * n));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            A[static_cast<size_t>(j * n + i)] = 0.5 * (A_in[static_cast<size_t>(i * n + j)] + A_in[static_cast<size_t>(j * n + i)]);
            B[static_cast<size_t>(j * n + i)] = 0.5 * (B_in[static_cast<size_t>(i * n + j)] + B_in[static_cast<size_t>(j * n + i)]);
        }
    }
    std::vector<PetscReal> w(static_cast<size_t>(n), 0.0);
    PetscBLASInt itype = 1, bn = static_cast<PetscBLASInt>(n), lda = bn, ldb = bn, info = 0;
    PetscBLASInt lwork = std::max<PetscBLASInt>(1, 4 * bn);
    std::vector<PetscScalar> work(static_cast<size_t>(lwork), 0.0);
    const char jobz = 'V', uplo = 'U';
    LAPACKsygv_(&itype, &jobz, &uplo, &bn, A.data(), &lda, B.data(), &ldb, w.data(), work.data(), &lwork, &info);
    if (info != 0) return false;

    evals.resize(static_cast<size_t>(n));
    Y_cols.assign(static_cast<size_t>(n), std::vector<double>(static_cast<size_t>(n), 0.0));
    for (int j = 0; j < n; ++j) {
        evals[static_cast<size_t>(j)] = static_cast<double>(w[static_cast<size_t>(j)]);
        for (int i = 0; i < n; ++i) {
            Y_cols[static_cast<size_t>(j)][static_cast<size_t>(i)] = PetscRealPart(A[static_cast<size_t>(j * n + i)]);
        }
    }
    return true;
}

// Small dense SVD: M (m x n, row-major) = U diag(S) Vt.
// Outputs S[min(m,n)], U (m x k, row-major), Vt (k x n, row-major) with k = min(m,n).
inline bool small_svd(int m, int n, const std::vector<double> &M_in,
                      std::vector<double> &S_out,
                      std::vector<double> &U_out,
                      std::vector<double> &Vt_out) {
    if (m <= 0 || n <= 0) return false;
    const int k = std::min(m, n);
    std::vector<PetscScalar> A(static_cast<size_t>(m * n));
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < n; ++j)
            A[static_cast<size_t>(j * m + i)] = M_in[static_cast<size_t>(i * n + j)];

    std::vector<PetscReal> S(static_cast<size_t>(k), 0.0);
    std::vector<PetscScalar> U(static_cast<size_t>(m * k), 0.0);
    std::vector<PetscScalar> Vt(static_cast<size_t>(k * n), 0.0);
    PetscBLASInt bm = m, bn = n, lda = m, ldu = m, ldvt = k, info = 0;
    PetscBLASInt lwork = std::max<PetscBLASInt>(1, 5 * std::max(m, n) + 2 * k * k);
    std::vector<PetscScalar> work(static_cast<size_t>(lwork), 0.0);
    const char jobu = 'S', jobvt = 'S';
    LAPACKgesvd_(&jobu, &jobvt, &bm, &bn, A.data(), &lda, S.data(), U.data(), &ldu, Vt.data(), &ldvt, work.data(), &lwork, &info);
    if (info != 0) return false;

    S_out.resize(static_cast<size_t>(k));
    for (int i = 0; i < k; ++i) S_out[static_cast<size_t>(i)] = static_cast<double>(S[static_cast<size_t>(i)]);
    U_out.resize(static_cast<size_t>(m * k));
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < k; ++j)
            U_out[static_cast<size_t>(i * k + j)] = PetscRealPart(U[static_cast<size_t>(j * m + i)]);
    Vt_out.resize(static_cast<size_t>(k * n));
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < n; ++j)
            Vt_out[static_cast<size_t>(i * n + j)] = PetscRealPart(Vt[static_cast<size_t>(j * k + i)]);
    return true;
}

// Compute largest eigenvalue of an m x m symmetric tridiagonal matrix (Lanczos T) via LAPACK dsyev.
inline double sym_max_eig(int m, const std::vector<double> &T_in) {
    if (m <= 0) return 1.0;
    std::vector<PetscScalar> A(static_cast<size_t>(m * m));
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j)
            A[static_cast<size_t>(j * m + i)] = T_in[static_cast<size_t>(i * m + j)];
    std::vector<PetscReal> w(static_cast<size_t>(m), 0.0);
    PetscBLASInt bn = m, lda = m, info = 0, lwork = std::max<PetscBLASInt>(1, 4 * m);
    std::vector<PetscScalar> work(static_cast<size_t>(lwork), 0.0);
    const char jobz = 'N', uplo = 'U';
    LAPACKsyev_(&jobz, &uplo, &bn, A.data(), &lda, w.data(), work.data(), &lwork, &info);
    if (info != 0) return 1.0;
    return static_cast<double>(w[static_cast<size_t>(m - 1)]);
}

// Column-vector helpers on length-L double arrays (runs identically on carl rank 0 or replicated)
inline double vec_dot(const std::vector<double> &a, const std::vector<double> &b) {
    double s = 0.0;
    const size_t n = a.size();
    for (size_t i = 0; i < n; ++i) s += a[i] * b[i];
    return s;
}

inline double vec_norm2(const std::vector<double> &a) {
    return std::sqrt(vec_dot(a, a));
}

inline void vec_axpy(std::vector<double> &y, double alpha, const std::vector<double> &x) {
    const size_t n = y.size();
    for (size_t i = 0; i < n; ++i) y[i] += alpha * x[i];
}

inline void vec_scale(std::vector<double> &y, double alpha) {
    for (double &v : y) v *= alpha;
}

// Weighted D^{-1}-norm: ||v||_D = sqrt(sum_i v_i^2 * invD_i)
inline double vec_norm_invD(const std::vector<double> &v, const std::vector<double> &invD) {
    double s = 0.0;
    const size_t n = v.size();
    for (size_t i = 0; i < n; ++i) s += v[i] * v[i] * invD[i];
    return std::sqrt(s);
}

// QR2-filtered modified Gram-Schmidt (Haelterman et al. 2016) on columns V_in (newest-first).
// Scales each v_i -> vhat_i = invSqrtD .* v_i.
// Keeps column i iff ||vhat_i||_2 >= abs_floor AND ||(I - Q Q^T) vhat_i||_2 >= eps_qr * ||vhat_i||_2.
// Outputs orthonormal Q[k], upper-triangular U (k x k, row-major), and kept_indices[k] into V_in.
inline void qr2_filter(const std::vector<std::vector<double>> &V_in,
                       const std::vector<double> &invSqrtD,
                       double eps_qr, double abs_floor, int c_max,
                       std::vector<std::vector<double>> &Q,
                       std::vector<double> &U,
                       std::vector<int> &kept) {
    Q.clear();
    kept.clear();
    const int ncand = static_cast<int>(V_in.size());
    if (ncand == 0) { U.clear(); return; }
    const size_t L = invSqrtD.size();

    std::vector<std::vector<double>> U_cols; // column j has length j+1
    std::vector<double> vhat(L), rcol;

    for (int idx = 0; idx < ncand && static_cast<int>(Q.size()) < c_max; ++idx) {
        const auto &vi = V_in[static_cast<size_t>(idx)];
        for (size_t l = 0; l < L; ++l) vhat[l] = invSqrtD[l] * vi[l];
        const double n0 = vec_norm2(vhat);
        if (n0 < abs_floor || n0 == 0.0) continue;

        const int k = static_cast<int>(Q.size());
        rcol.assign(static_cast<size_t>(k + 1), 0.0);
        // Two passes of MGS for numerical orthogonality
        for (int pass = 0; pass < 2; ++pass) {
            for (int j = 0; j < k; ++j) {
                const double h = vec_dot(Q[static_cast<size_t>(j)], vhat);
                rcol[static_cast<size_t>(j)] += h;
                vec_axpy(vhat, -h, Q[static_cast<size_t>(j)]);
            }
        }
        const double nr = vec_norm2(vhat);
        if (nr < eps_qr * n0 || nr < abs_floor) continue;

        rcol[static_cast<size_t>(k)] = nr;
        const double inv_nr = 1.0 / nr;
        for (size_t l = 0; l < L; ++l) vhat[l] *= inv_nr;
        Q.push_back(vhat);
        U_cols.push_back(rcol);
        kept.push_back(idx);
    }

    const int k = static_cast<int>(Q.size());
    U.assign(static_cast<size_t>(k * k), 0.0);
    for (int j = 0; j < k; ++j) {
        for (int i = 0; i <= j; ++i) {
            U[static_cast<size_t>(i * k + j)] = U_cols[static_cast<size_t>(j)][static_cast<size_t>(i)];
        }
    }
}

// Exact P0-inner-product QR2-filtered CGS2 (Walker-Ni P0-weighted GMRES equivalence):
// Inputs V_in (raw Delta G) and Vt_in (Delta G_tilde = P0^{-1} Delta G), newest-first.
// Since V_in = P0 * Vt_in, <a_tilde, b_tilde>_P0 = a_tilde^T b = a^T b_tilde (0 extra matvecs!).
// Outputs:
//   Qt[k] : P0-orthonormal basis in G_tilde-space (<Qt_i, Qt_j>_P0 = delta_ij)
//   Qh[k] : corresponding P0 * Qt[k] in G-space (so Qt_i^T Qh_j = delta_ij)
//   U     : k x k upper-triangular factor (row-major) with Vt_in[:, kept] = Qt * U, V_in[:, kept] = Qh * U
inline void qr2_filter_P0(const std::vector<std::vector<double>> &V_in,
                          const std::vector<std::vector<double>> &Vt_in,
                          double eps_qr, double abs_floor, int c_max,
                          std::vector<std::vector<double>> &Qt,
                          std::vector<std::vector<double>> &Qh,
                          std::vector<double> &U,
                          std::vector<int> &kept) {
    Qt.clear();
    Qh.clear();
    kept.clear();
    const int ncand = static_cast<int>(V_in.size());
    if (ncand == 0) { U.clear(); return; }

    std::vector<std::vector<double>> U_cols;
    for (int idx = 0; idx < ncand && static_cast<int>(Qt.size()) < c_max; ++idx) {
        std::vector<double> v  = V_in[static_cast<size_t>(idx)];
        std::vector<double> vt = Vt_in[static_cast<size_t>(idx)];
        const double d0 = vec_dot(vt, v);
        if (d0 <= 0.0) continue;
        const double n0 = std::sqrt(d0);
        if (n0 < abs_floor) continue;

        const int k = static_cast<int>(Qt.size());
        std::vector<double> rcol(static_cast<size_t>(k + 1), 0.0);
        // Two-pass CGS2 in <., .>_P0 inner product
        for (int pass = 0; pass < 2; ++pass) {
            std::vector<double> h(static_cast<size_t>(k), 0.0);
            for (int j = 0; j < k; ++j)
                h[static_cast<size_t>(j)] = 0.5 * (vec_dot(Qh[static_cast<size_t>(j)], vt)
                                                 + vec_dot(Qt[static_cast<size_t>(j)], v));
            for (int j = 0; j < k; ++j) {
                rcol[static_cast<size_t>(j)] += h[static_cast<size_t>(j)];
                vec_axpy(vt, -h[static_cast<size_t>(j)], Qt[static_cast<size_t>(j)]);
                vec_axpy(v,  -h[static_cast<size_t>(j)], Qh[static_cast<size_t>(j)]);
            }
        }
        const double dr = vec_dot(vt, v);
        if (dr <= 0.0) continue;
        const double nr = std::sqrt(dr);
        if (nr < eps_qr * n0 || nr < abs_floor) continue;

        rcol[static_cast<size_t>(k)] = nr;
        const double inv_nr = 1.0 / nr;
        vec_scale(vt, inv_nr);
        vec_scale(v,  inv_nr);
        Qt.push_back(std::move(vt));
        Qh.push_back(std::move(v));
        U_cols.push_back(std::move(rcol));
        kept.push_back(idx);
    }

    const int k = static_cast<int>(Qt.size());
    U.assign(static_cast<size_t>(k * k), 0.0);
    for (int j = 0; j < k; ++j) {
        for (int i = 0; i <= j; ++i) {
            U[static_cast<size_t>(i * k + j)] = U_cols[static_cast<size_t>(j)][static_cast<size_t>(i)];
        }
    }
}

// Low-rank factored MVJ inverse Jacobian: S_inv(x) = omega0 * P0^{-1}(x) + sum_c Z[c] * (Y[c]^T x)
// Recompressed via exact QR + small SVD (RS-SVD, Scheufele & Mehl 2017) keeping sigma >= svd_tol*sigma_1, rank <= rmax.
struct MVJModel {
    std::vector<std::vector<double>> Z; // each length L
    std::vector<std::vector<double>> Y; // each length L

    void clear() { Z.clear(); Y.clear(); }
    int rank() const { return static_cast<int>(Z.size()); }

    // y = sum_c Z[c] * (Y[c]^T x) added onto y_out (which already contains omega0 * P0^{-1} x)
    void add_lowrank_apply(const std::vector<double> &x, std::vector<double> &y_out) const {
        for (size_t c = 0; c < Z.size(); ++c) {
            const double dot = vec_dot(Y[c], x);
            vec_axpy(y_out, dot, Z[c]);
        }
    }

    // Update S_inv <- S_inv + (W - S_inv V) V^+ where V^+ = U^{-1} Q^T D^{-1/2}
    // W_eff[j] = W[j] - S_inv(V[j]) (passed in already computed),
    // Q_scaled[i] = D^{-1/2} Q[i] so V^+ x = U^{-1} Q_scaled^T x.
    // Then sum_j W_eff[j] (U^{-1} Q_scaled^T)_j = sum_i (sum_j W_eff[j] (U^{-1})_{j,i}) Q_scaled[i]^T!
    void append_secant_update(const std::vector<std::vector<double>> &W_eff,
                              const std::vector<std::vector<double>> &Q,
                              const std::vector<double> &U,
                              const std::vector<double> &invSqrtD) {
        const int k = static_cast<int>(Q.size());
        if (k == 0) return;
        const size_t L = invSqrtD.size();
        // Compute U^{-1} column by column: solve U * e_col = e_i for i = 0..k-1
        std::vector<double> rhs(static_cast<size_t>(k), 0.0), uinv_col(static_cast<size_t>(k), 0.0);
        for (int i = 0; i < k; ++i) {
            std::fill(rhs.begin(), rhs.end(), 0.0);
            rhs[static_cast<size_t>(i)] = 1.0;
            utri_solve(k, U, rhs, uinv_col);
            std::vector<double> z_new(L, 0.0);
            for (int j = 0; j < k; ++j) vec_axpy(z_new, uinv_col[static_cast<size_t>(j)], W_eff[static_cast<size_t>(j)]);
            std::vector<double> y_new(L, 0.0);
            for (size_t l = 0; l < L; ++l) y_new[l] = invSqrtD[l] * Q[static_cast<size_t>(i)][l];
            Z.push_back(std::move(z_new));
            Y.push_back(std::move(y_new));
        }
    }

    // Update S_tilde^{-1} <- S_tilde^{-1} + (W - S_tilde^{-1} Vt) (U^{-1} Qh^T)
    // where <Qt_i, x>_P0 = Qh_i^T x for any x in G_tilde-space!
    void append_secant_update_P0(const std::vector<std::vector<double>> &W_eff,
                                 const std::vector<std::vector<double>> &Qh,
                                 const std::vector<double> &U) {
        const int k = static_cast<int>(Qh.size());
        if (k == 0) return;
        const size_t L = Qh[0].size();
        std::vector<double> rhs(static_cast<size_t>(k), 0.0), uinv_col(static_cast<size_t>(k), 0.0);
        for (int i = 0; i < k; ++i) {
            std::fill(rhs.begin(), rhs.end(), 0.0);
            rhs[static_cast<size_t>(i)] = 1.0;
            utri_solve(k, U, rhs, uinv_col);
            std::vector<double> z_new(L, 0.0);
            for (int j = 0; j < k; ++j) vec_axpy(z_new, uinv_col[static_cast<size_t>(j)], W_eff[static_cast<size_t>(j)]);
            Z.push_back(std::move(z_new));
            Y.push_back(Qh[static_cast<size_t>(i)]);
        }
    }

    // RS-SVD compression of Z Y^T (L x r * r x L) -> rank <= rmax, sigma >= tol * sigma_1
    void compress(double svd_tol, int rmax) {
        const int r = static_cast<int>(Z.size());
        if (r <= 1) return;
        const size_t L = Z[0].size();

        // Thin QR of Z = Qz Rz and Y = Qy Ry (two-pass MGS, scale-invariant!)
        auto thin_qr = [&](const std::vector<std::vector<double>> &A,
                           std::vector<std::vector<double>> &Qa,
                           std::vector<double> &Ra, int &ka) {
            Qa.clear();
            std::vector<std::vector<double>> cols;
            std::vector<double> v(L);
            for (int j = 0; j < r; ++j) {
                v = A[static_cast<size_t>(j)];
                const double n0 = vec_norm2(v);
                const int cur = static_cast<int>(Qa.size());
                std::vector<double> c(static_cast<size_t>(cur + 1), 0.0);
                for (int pass = 0; pass < 2; ++pass) {
                    for (int i = 0; i < cur; ++i) {
                        double h = vec_dot(Qa[static_cast<size_t>(i)], v);
                        c[static_cast<size_t>(i)] += h;
                        vec_axpy(v, -h, Qa[static_cast<size_t>(i)]);
                    }
                }
                double nr = vec_norm2(v);
                if (n0 > 0.0 && nr > 1e-14 * n0) {
                    c[static_cast<size_t>(cur)] = nr;
                    vec_scale(v, 1.0 / nr);
                    Qa.push_back(v);
                } else {
                    c.pop_back();
                }
                cols.push_back(std::move(c));
            }
            ka = static_cast<int>(Qa.size());
            Ra.assign(static_cast<size_t>(ka * r), 0.0);
            for (int j = 0; j < r; ++j) {
                for (size_t i = 0; i < cols[static_cast<size_t>(j)].size(); ++i) {
                    Ra[i * static_cast<size_t>(r) + static_cast<size_t>(j)] = cols[static_cast<size_t>(j)][i];
                }
            }
        };

        std::vector<std::vector<double>> Qz, Qy;
        std::vector<double> Rz, Ry;
        int kz = 0, ky = 0;
        thin_qr(Z, Qz, Rz, kz);
        thin_qr(Y, Qy, Ry, ky);
        if (kz == 0 || ky == 0) { clear(); return; }

        // M = Rz * Ry^T (kz x ky)
        std::vector<double> M(static_cast<size_t>(kz * ky), 0.0);
        for (int i = 0; i < kz; ++i) {
            for (int j = 0; j < ky; ++j) {
                double s = 0.0;
                for (int p = 0; p < r; ++p)
                    s += Rz[static_cast<size_t>(i * r + p)] * Ry[static_cast<size_t>(j * r + p)];
                M[static_cast<size_t>(i * ky + j)] = s;
            }
        }

        std::vector<double> S, Us, Vts;
        if (!small_svd(kz, ky, M, S, Us, Vts)) return;
        const int kmin = std::min(kz, ky);
        const double s_cut = (kmin > 0) ? svd_tol * S[0] : 0.0;
        int keep = 0;
        while (keep < kmin && keep < rmax && S[static_cast<size_t>(keep)] >= s_cut && S[static_cast<size_t>(keep)] > 1e-30)
            ++keep;

        std::vector<std::vector<double>> Znew(static_cast<size_t>(keep), std::vector<double>(L, 0.0));
        std::vector<std::vector<double>> Ynew(static_cast<size_t>(keep), std::vector<double>(L, 0.0));
        for (int c = 0; c < keep; ++c) {
            const double sig = S[static_cast<size_t>(c)];
            for (int i = 0; i < kz; ++i)
                vec_axpy(Znew[static_cast<size_t>(c)], sig * Us[static_cast<size_t>(i * kmin + c)], Qz[static_cast<size_t>(i)]);
            for (int j = 0; j < ky; ++j)
                vec_axpy(Ynew[static_cast<size_t>(c)], Vts[static_cast<size_t>(c * ky + j)], Qy[static_cast<size_t>(j)]);
        }
        Z = std::move(Znew);
        Y = std::move(Ynew);
    }
};

} // namespace carl_v2

#endif /* CARL_V2_LINALG_H */
