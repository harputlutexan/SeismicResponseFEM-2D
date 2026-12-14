// Stage 5: implementation of q4_locking.hpp.
// Source: docs/math/05_locking_and_q4_variant.md, Part A (Status: APPROVED, user, 2026-12-08).
#include "q4_locking.hpp"

#include <cmath>
#include <stdexcept>

#include "q4_element.hpp"
#include "validate.hpp"

namespace seis2d {

namespace {
double dot(const Q4Row& b, const Q4Row& u) {
    double s = 0.0;
    for (int i = 0; i < 8; ++i) s += b[i] * u[i];
    return s;
}
void check_u_finite(const Q4Row& u) {
    for (double ui : u) check_finite(ui, "u must be finite");
}
Q4Row row_at(const Q4Geometry& r) { return q4_vol_row(r.dNdx, r.dNdz); }
}  // namespace

// 05 eq (S5.2), A2 step 1.
Q4Row q4_vol_row(const std::array<double, 4>& dNdx, const std::array<double, 4>& dNdz) {
    Q4Row b{};
    for (int i = 0; i < 4; ++i) {
        b[2 * i] = dNdx[i];
        b[2 * i + 1] = dNdz[i];
    }
    return b;
}

// 05 eq (S5.3), A2 step 2.
std::vector<VolPoint> q4_vol_points(Q4Variant variant, const std::array<double, 4>& xn, const std::array<double, 4>& zn) {
    std::vector<VolPoint> pts;
    if (variant == Q4Variant::plain) {  // (1)
        for (const GaussPoint& gp : q4_gauss()) {
            const Q4Geometry r = q4_geometry(gp.xi, gp.eta, xn, zn);
            pts.push_back({r.detJ, row_at(r)});
        }
    } else if (variant == Q4Variant::selective) {  // (2): W = 4 det J(0,0), b = b_v(0,0)
        const Q4Geometry r = q4_geometry(0.0, 0.0, xn, zn);
        pts.push_back({4.0 * r.detJ, row_at(r)});
    } else {  // (3): W = A, b = (1/A) sum det J_k b_k
        const double A = q4_area(xn, zn);
        Q4Row bar{};
        for (const GaussPoint& gp : q4_gauss()) {
            const Q4Geometry r = q4_geometry(gp.xi, gp.eta, xn, zn);
            const Q4Row bk = row_at(r);
            for (int i = 0; i < 8; ++i) bar[i] += gp.w * r.detJ * bk[i];
        }
        for (int i = 0; i < 8; ++i) bar[i] /= A;
        pts.push_back({A, bar});
    }
    return pts;
}

// 05 eq (S5.4), A2 step 3.
VolEnergy q4_vol_energy(Q4Variant variant, const std::array<double, 4>& xn, const std::array<double, 4>& zn,
                        const Q4Row& u, double kappa_over_G_value) {
    check_kappa_over_G(kappa_over_G_value);  // 06 A2 step 4 (i)
    check_u_finite(u);
    double s = 0.0;
    for (const VolPoint& p : q4_vol_points(variant, xn, zn)) {
        const double e = dot(p.b, u);
        s += p.W * e * e;  // S_v = sum W_p (b_p u)^2
    }
    return {s, 0.5 * kappa_over_G_value * s};  // U_v/G = (kappa/G)/2 S_v
}

// 05 eq (S5.1) with kappa = G/(1-2nu) (S2.8), A2 step 4.
double kappa_over_G(double nu) {
    check_nu(nu);
    return 1.0 / (1.0 - 2.0 * nu);
}

// 05 eq (S5.5), (S5.6), A2 step 5.
VolProbe q4_vol_probe(const std::array<double, 4>& xn, const std::array<double, 4>& zn, const Q4Row& u) {
    VolProbe p{};
    check_u_finite(u);
    const std::array<GaussPoint, 4> gp = q4_gauss();
    for (int k = 0; k < 4; ++k) {
        const Q4Geometry r = q4_geometry(gp[k].xi, gp[k].eta, xn, zn);
        p.V[k] = dot(row_at(r), u) * r.detJ;  // V_k = eps_v det J at GP_k
    }
    const double g = gp[1].xi;  // = 1/sqrt(3)
    p.c0 = 0.25 * (p.V[0] + p.V[1] + p.V[2] + p.V[3]);
    p.c_xi = (p.V[1] + p.V[2] - p.V[0] - p.V[3]) / (4.0 * g);
    p.c_eta = (p.V[2] + p.V[3] - p.V[0] - p.V[1]) / (4.0 * g);
    return p;
}

}  // namespace seis2d
