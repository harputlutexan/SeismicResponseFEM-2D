// Stage 10: implementation of skyline.hpp.
// Source: docs/math/10_skyline_solver.md, Part A (Status: APPROVED, user, 2026-12-10).
#include "skyline.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>

namespace seis2d {

namespace {

// 10 eq (S10.4): tau, decision D1.
constexpr double pivot_tau = 1e-12;

// 10 eq (S10.1), A2 step 1: the profile conditions of the skyline storage.
void check_profile(const Skyline& A) {
    const std::size_t n = A.first.size();
    if (n < 1) throw std::invalid_argument("skyline_factor: n must be >= 1");
    if (A.start.size() != n + 1) throw std::invalid_argument("skyline_factor: start must have n + 1 entries");
    if (A.start[0] != 0) throw std::invalid_argument("skyline_factor: start[0] must be 0");
    for (std::size_t J = 0; J < n; ++J) {
        const int f = A.first[J];
        if (f < 0 || static_cast<std::size_t>(f) > J)
            throw std::invalid_argument("skyline_factor: need 0 <= first[J] <= J");
        // start[J + 1] > start[J] is tested first so that the unsigned difference cannot wrap.
        if (!(A.start[J + 1] > A.start[J]) || A.start[J + 1] - A.start[J] != J - static_cast<std::size_t>(f) + 1)
            throw std::invalid_argument("skyline_factor: start[J+1] - start[J] must be the column height");
    }
    if (A.val.size() != A.start[n]) throw std::invalid_argument("skyline_factor: val must have start[n] entries");
}

}  // namespace

// 10 eq (S10.1)-(S10.4), A2 step 1.
SkylineFactor skyline_factor(const Skyline& A) {
    check_profile(A);
    SkylineFactor F{A};
    const int n = static_cast<int>(A.first.size());
    const std::vector<int>& first = F.UD.first;
    const std::vector<std::size_t>& start = F.UD.start;
    std::vector<double>& val = F.UD.val;
    for (int J = 0; J < n; ++J) {
        const int fJ = first[J];
        double* colJ = val.data() + start[J];  // colJ[I - fJ] is row I of column J, (S7.6)
        // (S10.2): A_IJ is overwritten by g_IJ, I ascending.
        for (int I = fJ; I < J; ++I) {
            const int fI = first[I];
            const double* colI = val.data() + start[I];  // U_KI, K < I
            const int m = std::max(fI, fJ);
            double g = colJ[I - fJ];
            for (int K = m; K < I; ++K) g -= colI[K - fI] * colJ[K - fJ];
            colJ[I - fJ] = g;
        }
        // (S10.3): g_IJ is overwritten by U_IJ; D_J.
        const double AJJ = colJ[J - fJ];  // value before factorisation
        double D = AJJ;
        for (int I = fJ; I < J; ++I) {
            const double g = colJ[I - fJ];
            const double U = g / val[start[I + 1] - 1];  // D_I, the diagonal of column I
            D -= U * g;
            colJ[I - fJ] = U;
        }
        // (S10.4)
        if (!(std::isfinite(D) && D > pivot_tau * std::fabs(AJJ)))
            throw std::invalid_argument("equation " + std::to_string(J) +
                                        ": pivot not positive (unused equation or unsupported structure)");
        colJ[J - fJ] = D;
    }
    return F;
}

// 10 eq (S10.5), (S10.6), A2 step 2.
std::vector<double> skyline_solve(const SkylineFactor& factor, const std::vector<double>& b) {
    const Skyline& S = factor.UD;
    const int n = static_cast<int>(S.first.size());
    if (b.size() != S.first.size()) throw std::invalid_argument("skyline_solve: b must have n entries");
    std::vector<double> x = b;
    // (S10.5): forward, y in x.
    for (int J = 0; J < n; ++J) {
        std::size_t k = S.start[J];
        double y = x[J];
        for (int I = S.first[J]; I < J; ++I, ++k) y -= S.val[k] * x[I];
        x[J] = y;
    }
    // (S10.5): z = y / D.
    for (int J = 0; J < n; ++J) x[J] /= S.val[S.start[J + 1] - 1];
    // (S10.6): back, x_J is final when column J is used.
    for (int J = n - 1; J >= 1; --J) {
        std::size_t k = S.start[J];
        const double xJ = x[J];
        for (int I = S.first[J]; I < J; ++I, ++k) x[I] -= S.val[k] * xJ;
    }
    return x;
}

// 10 eq (S10.7), A2 step 3.
double skyline_residual(const Skyline& A, const std::vector<double>& x, const std::vector<double>& b) {
    const std::size_t n = A.first.size();
    if (x.size() != n || b.size() != n) throw std::invalid_argument("skyline_residual: x and b must have n entries");
    const std::vector<double> Ax = skyline_multiply(A, x);
    double r_max = 0.0, x_max = 0.0, b_max = 0.0;
    for (std::size_t I = 0; I < n; ++I) {
        const double r = b[I] - Ax[I];
        if (!std::isfinite(r) || !std::isfinite(x[I])) return std::numeric_limits<double>::quiet_NaN();
        r_max = std::max(r_max, std::fabs(r));
        x_max = std::max(x_max, std::fabs(x[I]));
        b_max = std::max(b_max, std::fabs(b[I]));
    }
    if (r_max == 0.0) return 0.0;
    // Absolute row sums of the full symmetric matrix.
    std::vector<double> row(n, 0.0);
    for (int J = 0; J < static_cast<int>(n); ++J) {
        std::size_t k = A.start[J];
        for (int I = A.first[J]; I < J; ++I, ++k) {
            row[I] += std::fabs(A.val[k]);  // stored A_IJ
            row[J] += std::fabs(A.val[k]);  // its mirror A_JI
        }
        row[J] += std::fabs(A.val[k]);  // diagonal
    }
    const double A_max = *std::max_element(row.begin(), row.end());
    return r_max / (A_max * x_max + b_max);
}

// 10 eq (S10.8), A2 step 4.
std::vector<double> load_vector(const Mesh& mesh, const EquationMap& map, const std::vector<NodalLoad>& loads) {
    check_equation_map(mesh, map);
    const int nodes = static_cast<int>(mesh.x.size());
    std::vector<double> F(map.n_eq, 0.0);
    for (const NodalLoad& q : loads) {
        if (q.node < 0 || q.node >= nodes) throw std::invalid_argument("load_vector: node out of range");
        if (q.d != 0 && q.d != 1) throw std::invalid_argument("load_vector: d must be 0 or 1");
        if (!std::isfinite(q.value)) throw std::invalid_argument("load_vector: value must be finite");
        const int l = map.eq[2 * static_cast<std::size_t>(q.node) + q.d];
        if (l >= 0) F[l] += q.value;
    }
    return F;
}

// 10 eq (S10.9), A2 step 4.
std::vector<double> nodal_vector(const EquationMap& map, const std::vector<double>& u) {
    if (map.n_eq < 0 || u.size() != static_cast<std::size_t>(map.n_eq))
        throw std::invalid_argument("nodal_vector: u must have n_eq entries");
    std::vector<double> out(map.eq.size(), 0.0);
    for (std::size_t q = 0; q < map.eq.size(); ++q) {
        const int l = map.eq[q];
        if (l < -1 || l >= map.n_eq) throw std::invalid_argument("nodal_vector: map entry outside -1..n_eq-1");
        if (l >= 0) out[q] = u[l];
    }
    return out;
}

}  // namespace seis2d
