// Stage 4: implementation of q4_element.hpp.
// Source: docs/math/04_jacobian_and_b.md, Part A (Status: APPROVED, user, 2026-12-07).
#include "q4_element.hpp"

#include <cmath>
#include <stdexcept>

#include "q4_shape.hpp"

namespace seis2d {

// 04 eq (S4.5), A2 step 1.
std::array<GaussPoint, 4> q4_gauss() {
    const double g = 1.0 / std::sqrt(3.0);
    return {{{-g, -g, 1.0}, {+g, -g, 1.0}, {+g, +g, 1.0}, {-g, +g, 1.0}}};
}

// 04 eq (S4.1), (S4.2), (S4.3); A2 steps 2-3.
Q4Geometry q4_geometry(double xi, double eta, const std::array<double, 4>& xn, const std::array<double, 4>& zn) {
    if (!std::isfinite(xi) || !std::isfinite(eta)) throw std::invalid_argument("q4_geometry: xi and eta must be finite");
    for (int i = 0; i < 4; ++i)
        if (!std::isfinite(xn[i]) || !std::isfinite(zn[i]))
            throw std::invalid_argument("q4_geometry: node coordinates must be finite");
    const Q4Shape s = q4_shape(xi, eta);  // 03 eq (S3.3)
    Q4Geometry r{};
    r.x_xi = r.z_xi = r.x_eta = r.z_eta = 0.0;
    for (int i = 0; i < 4; ++i) {
        r.x_xi += s.dNdxi[i] * xn[i];    // (S4.1)
        r.x_eta += s.dNdeta[i] * xn[i];  // (S4.1)
        r.z_xi += s.dNdxi[i] * zn[i];    // (S4.1)
        r.z_eta += s.dNdeta[i] * zn[i];  // (S4.1)
    }
    r.detJ = r.x_xi * r.z_eta - r.z_xi * r.x_eta;  // (S4.2)
    if (!(r.detJ > 0.0)) throw std::invalid_argument("q4_geometry: det J must be > 0 at the requested point");
    for (int i = 0; i < 4; ++i) {
        r.dNdx[i] = (r.z_eta * s.dNdxi[i] - r.z_xi * s.dNdeta[i]) / r.detJ;   // (S4.3)
        r.dNdz[i] = (-r.x_eta * s.dNdxi[i] + r.x_xi * s.dNdeta[i]) / r.detJ;  // (S4.3)
    }
    return r;
}

// 04 eq (S4.4), A2 step 4.
Q4B q4_b_matrix(const std::array<double, 4>& dNdx, const std::array<double, 4>& dNdz) {
    Q4B B{};  // zero-initialised: the 8 structural zeros are exactly 0
    for (int i = 0; i < 4; ++i) {
        B[0][2 * i] = dNdx[i];
        B[1][2 * i + 1] = dNdz[i];
        B[2][2 * i] = dNdz[i];
        B[2][2 * i + 1] = dNdx[i];
    }
    return B;
}

// 04 eq (S4.5), A2 step 5.
double q4_area(const std::array<double, 4>& xn, const std::array<double, 4>& zn) {
    double a = 0.0;
    for (const GaussPoint& gp : q4_gauss()) a += gp.w * q4_geometry(gp.xi, gp.eta, xn, zn).detJ;
    return a;
}

}  // namespace seis2d
