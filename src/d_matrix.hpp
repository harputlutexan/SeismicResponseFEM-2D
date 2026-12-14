// Stage 2: plane-strain constitutive matrix D (engineering shear strain), 3x3 row-major.
// Source: docs/math/02_d_matrix.md, Part A (Status: APPROVED, user, 2026-12-06), equations (S2.2)-(S2.8), A3 steps 1-5.
// SI units; strain/stress order (xx, zz, xz). Invalid input throws std::invalid_argument.
#pragma once

#include <array>

namespace seis2d {

using Mat3 = std::array<double, 9>;  // row-major: D[3*i + j]
using Vec3 = std::array<double, 3>;

// 02 eq (S2.3), A3 step 1: G > 0, 0 <= nu < 0.5; lambda from stage 1 lame_lambda_from_G.
Mat3 d_matrix_plane_strain(double G, double nu);

// 02 eq (S2.4), A3 step 2: E > 0, 0 <= nu < 0.5; c = E / ((1 + nu)(1 - 2 nu)).
Mat3 d_matrix_from_E_nu(double E, double nu);

// 02 eq (S2.5), A3 step 3: K = 2 G (1 + nu) / (3 (1 - 2 nu)); G > 0, 0 <= nu < 0.5.
double bulk_modulus_from_G_nu(double G, double nu);

// 02 eq (S2.7), A3 step 3: nu = (3K - 2G) / (2 (3K + G)); G > 0, K >= 2G/3.
double poisson_from_G_K(double G, double K);

// 02 eq (S2.6), A3 step 4: G > 0, K >= 2G/3 (nu >= 0); no nu used.
Mat3 d_matrix_from_G_K(double G, double K);

// 02 eq (S2.2), A3 step 5: sigma = D eps.
Vec3 stress_from_strain(const Mat3& D, const Vec3& eps);

// 02 eq (S2.8), A3 step 5: m1 = D11, m2 = D11 D22 - D12 D21, m3 = det D (cofactor expansion).
Vec3 leading_minors(const Mat3& D);

// 02 eq (S2.8), A3 step 5: true iff D = D^T and m1, m2, m3 > 0.
bool is_spd(const Mat3& D);

}  // namespace seis2d
