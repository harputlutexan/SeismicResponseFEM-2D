// Stage 3: implementation of q4_shape.hpp.
// Source: docs/math/03_q4_shape_functions.md, Part A (Status: APPROVED, user, 2026-12-07).
#include "q4_shape.hpp"

#include <cmath>
#include <stdexcept>

namespace seis2d {

// 03 eq (S3.2), (S3.3); A2 step 3 input policy.
Q4Shape q4_shape(double xi, double eta) {
    if (!std::isfinite(xi) || !std::isfinite(eta)) throw std::invalid_argument("q4_shape: xi and eta must be finite");
    Q4Shape s{};
    for (int i = 0; i < 4; ++i) {
        const double xi_i = q4_xi[i], eta_i = q4_eta[i];
        s.N[i] = 0.25 * (1.0 + xi_i * xi) * (1.0 + eta_i * eta);  // (S3.2)
        s.dNdxi[i] = 0.25 * xi_i * (1.0 + eta_i * eta);           // (S3.3)
        s.dNdeta[i] = 0.25 * eta_i * (1.0 + xi_i * xi);           // (S3.3)
    }
    return s;
}

}  // namespace seis2d
