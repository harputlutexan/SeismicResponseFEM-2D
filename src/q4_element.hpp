// Stage 4: Jacobian, physical shape-function derivatives, strain-displacement matrix B and 2x2 Gauss rule for the Q4.
// Source: docs/math/04_jacobian_and_b.md, Part A (Status: APPROVED, user, 2026-12-07), equations (S4.1)-(S4.5), A2 steps 1-5.
// Policy (A2 step 3): std::invalid_argument if !(detJ > 0) at the requested point, or if xi, eta or any node
// coordinate is non-finite. No tolerance. Only the requested point is checked (Gauss points only).
#pragma once

#include <array>

namespace seis2d {

struct GaussPoint {
    double xi, eta, w;
};

// 04 eq (S4.5), A2 step 1: four points GP1..GP4 = (-g,-g), (+g,-g), (+g,+g), (-g,+g), w = 1, g = 1/sqrt(3).
std::array<GaussPoint, 4> q4_gauss();

struct Q4Geometry {
    double x_xi, z_xi, x_eta, z_eta;  // 04 eq (S4.1): J = [x_xi z_xi; x_eta z_eta]
    double detJ;                      // 04 eq (S4.2)
    std::array<double, 4> dNdx;       // 04 eq (S4.3)
    std::array<double, 4> dNdz;       // 04 eq (S4.3)
};

// 04 eq (S4.1)-(S4.3), A2 steps 2-3. Throws std::invalid_argument as stated in the header comment.
Q4Geometry q4_geometry(double xi, double eta, const std::array<double, 4>& xn, const std::array<double, 4>& zn);

// 04 eq (S4.4), A2 step 4: B (3 x 8), rows (eps_xx, eps_zz, gamma_xz), columns (ux1, uz1, ..., ux4, uz4). No checks.
using Q4B = std::array<std::array<double, 8>, 3>;
Q4B q4_b_matrix(const std::array<double, 4>& dNdx, const std::array<double, 4>& dNdz);

// 04 eq (S4.5), A2 step 5: sum_k w_k detJ_k over GP1..GP4; throws as q4_geometry (first bad point).
double q4_area(const std::array<double, 4>& xn, const std::array<double, 4>& zn);

}  // namespace seis2d
