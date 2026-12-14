// Stage 6: element stiffness K_e (variant (2), selective reduced integration) and element mass M_e of the Q4.
// Source: docs/math/06_element_matrices.md, Part A (Status: APPROVED, user, 2026-12-08), equations (S6.1), (S6.2), A2 steps 1-3.
// Policy: std::invalid_argument for non-finite coordinates or det J <= 0 at a Gauss point (as q4_geometry), for G or rho not
// finite or <= 0, and for kappa/G not finite or < 1. DOF order (ux1, uz1, ..., ux4, uz4).
#pragma once

#include <array>

namespace seis2d {

using Q4K = std::array<std::array<double, 8>, 8>;

// 06 eq (S6.1), A2 step 1: K_s = sum_k detJ_k B_k^T D_s B_k (the matrix is K_e / G without the volumetric part).
Q4K q4_shear_stiffness(const std::array<double, 4>& xn, const std::array<double, 4>& zn);

// 06 eq (S6.1), A2 step 1: K_v = W b_v^T b_v, W = 4 detJ(0,0), b_v(0,0) via q4_vol_points(selective).
Q4K q4_vol_stiffness(const std::array<double, 4>& xn, const std::array<double, 4>& zn);

// 06 eq (S6.1), A2 step 2: K_e = G (K_s + r K_v), r = kappa/G.
Q4K q4_stiffness(const std::array<double, 4>& xn, const std::array<double, 4>& zn, double G, double kappa_over_G_value);

// 06 eq (S6.2), A2 step 3: consistent mass M_e = rho sum_k detJ_k N_k^T N_k.
Q4K q4_mass(const std::array<double, 4>& xn, const std::array<double, 4>& zn, double rho);

// 06 eq (S6.2), A2 step 3: lumped mass, the 8 diagonal entries (m1, m1, ..., m4, m4); comparison only.
std::array<double, 8> q4_mass_lumped(const std::array<double, 4>& xn, const std::array<double, 4>& zn, double rho);

}  // namespace seis2d
