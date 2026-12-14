// Stage 3: bilinear Q4 shape functions and their parent-coordinate derivatives on the square [-1, 1]^2.
// Source: docs/math/03_q4_shape_functions.md, Part A (Status: APPROVED, user, 2026-12-07), equations (S3.1)-(S3.3), A2 steps 1-3.
// Node order 1..4 counter-clockwise in (xi, eta) (S3.1). Non-finite input throws std::invalid_argument.
#pragma once

#include <array>

namespace seis2d {

// 03 eq (S3.1), A2 step 1: nodal parent coordinates (index 0..3 = node 1..4).
inline constexpr std::array<double, 4> q4_xi = {-1.0, +1.0, +1.0, -1.0};
inline constexpr std::array<double, 4> q4_eta = {-1.0, -1.0, +1.0, +1.0};

struct Q4Shape {
    std::array<double, 4> N;       // 03 eq (S3.2)
    std::array<double, 4> dNdxi;   // 03 eq (S3.3)
    std::array<double, 4> dNdeta;  // 03 eq (S3.3)
};

// 03 eq (S3.2), (S3.3), A2 steps 2-3: N, dN/dxi, dN/deta in one call. Any finite (xi, eta) is accepted
// (also outside [-1, 1]^2, no clamping); NaN or +-infinity throws std::invalid_argument.
Q4Shape q4_shape(double xi, double eta);

}  // namespace seis2d
