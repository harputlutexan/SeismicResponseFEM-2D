// Stage 2: implementation of d_matrix.hpp.
// Source: docs/math/02_d_matrix.md, Part A (Status: APPROVED, user, 2026-12-06).
#include "d_matrix.hpp"

#include <stdexcept>

#include "validate.hpp"
#include "wave_params.hpp"

namespace seis2d {

namespace {
// A3 step 4: G > 0, K >= 2G/3 (same expression as in (S2.5) at nu = 0, so K(nu=0) passes bitwise).
void check_GK(double G, double K) {
    check_finite_pos(G, "G must be > 0");
    check_finite_pos(K, "K must be > 0");
    if (!(K >= 2.0 * G / 3.0)) throw std::invalid_argument("K must satisfy K >= 2G/3");
}
}  // namespace

// 02 eq (S2.3)
Mat3 d_matrix_plane_strain(double G, double nu) {
    check_finite_pos(G, "G must be > 0");
    check_nu(nu);
    const double lam = lame_lambda_from_G(G, nu);
    return {lam + 2.0 * G, lam, 0.0, lam, lam + 2.0 * G, 0.0, 0.0, 0.0, G};
}

// 02 eq (S2.4)
Mat3 d_matrix_from_E_nu(double E, double nu) {
    check_finite_pos(E, "E must be > 0");
    check_nu(nu);
    const double c = E / ((1.0 + nu) * (1.0 - 2.0 * nu));
    const double a = c * (1.0 - nu), b = c * nu;
    return {a, b, 0.0, b, a, 0.0, 0.0, 0.0, c * (1.0 - 2.0 * nu) / 2.0};
}

// 02 eq (S2.5)
double bulk_modulus_from_G_nu(double G, double nu) {
    check_finite_pos(G, "G must be > 0");
    check_nu(nu);
    return 2.0 * G * (1.0 + nu) / (3.0 * (1.0 - 2.0 * nu));
}

// 02 eq (S2.7)
double poisson_from_G_K(double G, double K) {
    check_GK(G, K);
    return (3.0 * K - 2.0 * G) / (2.0 * (3.0 * K + G));
}

// 02 eq (S2.6)
Mat3 d_matrix_from_G_K(double G, double K) {
    check_GK(G, K);
    const double d11 = K + 4.0 * G / 3.0, d12 = K - 2.0 * G / 3.0;
    return {d11, d12, 0.0, d12, d11, 0.0, 0.0, 0.0, G};
}

// 02 eq (S2.2)
Vec3 stress_from_strain(const Mat3& D, const Vec3& eps) {
    Vec3 s{};
    for (int i = 0; i < 3; ++i) s[i] = D[3 * i] * eps[0] + D[3 * i + 1] * eps[1] + D[3 * i + 2] * eps[2];
    return s;
}

// 02 eq (S2.8)
Vec3 leading_minors(const Mat3& D) {
    const double m1 = D[0];
    const double m2 = D[0] * D[4] - D[1] * D[3];
    const double m3 = D[0] * (D[4] * D[8] - D[5] * D[7]) - D[1] * (D[3] * D[8] - D[5] * D[6]) +
                      D[2] * (D[3] * D[7] - D[4] * D[6]);
    return {m1, m2, m3};
}

// 02 eq (S2.8)
bool is_spd(const Mat3& D) {
    if (D[1] != D[3] || D[2] != D[6] || D[5] != D[7]) return false;
    const Vec3 m = leading_minors(D);
    return m[0] > 0.0 && m[1] > 0.0 && m[2] > 0.0;
}

}  // namespace seis2d
