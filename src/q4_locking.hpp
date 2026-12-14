// Stage 5: volumetric rows, volumetric points of the three Q4 variants, volumetric energy indicator, kappa/G, probe.
// Source: docs/math/05_locking_and_q4_variant.md, Part A (Status: APPROVED, user, 2026-12-08), equations (S5.1)-(S5.6), A2 steps 1-5.
// Policy: q4_vol_points / q4_vol_energy / q4_vol_probe throw std::invalid_argument as q4_geometry does (det J <= 0 at a
// used point, non-finite coordinates); q4_vol_energy and q4_vol_probe also throw for non-finite u. kappa_over_G throws std::invalid_argument if !(0 <= nu < 0.5).
// No element matrix here (stage 6); the variant is not chosen in this module.
#pragma once

#include <array>
#include <vector>

namespace seis2d {

using Q4Row = std::array<double, 8>;  // 1 x 8 row, DOF order (ux1, uz1, ..., ux4, uz4) of (S4.4)

enum class Q4Variant { plain, selective, bbar };  // 05 eq (S5.3): (1), (2), (3)

struct VolPoint {
    double W;   // weight W_p of (S5.3)
    Q4Row b;    // row b_p of (S5.3)
};

// 05 eq (S5.2), A2 step 1: b_v = m^T B = (N1x, N1z, ..., N4x, N4z). No checks.
Q4Row q4_vol_row(const std::array<double, 4>& dNdx, const std::array<double, 4>& dNdz);

// 05 eq (S5.3), A2 step 2: plain 4 points (W = det J_p, b at GP_p), selective 1 point (W = 4 det J(0,0), b at centre),
// bbar 1 point (W = A, b = (1/A) sum det J_k b_k).
std::vector<VolPoint> q4_vol_points(Q4Variant variant, const std::array<double, 4>& xn, const std::array<double, 4>& zn);

struct VolEnergy {
    double Sv;        // 05 eq (S5.4): S_v = sum_p W_p (b_p u)^2
    double UvOverG;   // 05 eq (S5.4): U_v / G = (kappa/G) / 2 * S_v
};

// 05 eq (S5.4), A2 step 3.
VolEnergy q4_vol_energy(Q4Variant variant, const std::array<double, 4>& xn, const std::array<double, 4>& zn,
                        const Q4Row& u, double kappa_over_G);

// 05 eq (S5.1) with (S2.8), A2 step 4: kappa/G = 1/(1 - 2 nu); throws if !(0 <= nu < 0.5).
double kappa_over_G(double nu);

struct VolProbe {
    std::array<double, 4> V;  // V_k = eps_v det J at GP1..GP4
    double c0, c_xi, c_eta;   // 05 eq (S5.6)
};

// 05 eq (S5.5), (S5.6), A2 step 5.
VolProbe q4_vol_probe(const std::array<double, 4>& xn, const std::array<double, 4>& zn, const Q4Row& u);

}  // namespace seis2d
