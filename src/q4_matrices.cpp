// Stage 6: implementation of q4_matrices.hpp.
// Source: docs/math/06_element_matrices.md, Part A (Status: APPROVED, user, 2026-12-08).
#include "q4_matrices.hpp"

#include "q4_element.hpp"
#include "q4_locking.hpp"
#include "q4_shape.hpp"
#include "validate.hpp"

namespace seis2d {

// 06 eq (S6.1), A2 step 1.
Q4K q4_shear_stiffness(const std::array<double, 4>& xn, const std::array<double, 4>& zn) {
    // D_s of (S5.1): [1 -1 0; -1 1 0; 0 0 1]
    static const double Ds[3][3] = {{1.0, -1.0, 0.0}, {-1.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    Q4K K{};
    for (const GaussPoint& gp : q4_gauss()) {
        const Q4Geometry r = q4_geometry(gp.xi, gp.eta, xn, zn);
        const Q4B B = q4_b_matrix(r.dNdx, r.dNdz);
        double DB[3][8];
        for (int a = 0; a < 3; ++a)
            for (int j = 0; j < 8; ++j) {
                double s = 0.0;
                for (int c = 0; c < 3; ++c) s += Ds[a][c] * B[c][j];
                DB[a][j] = s;
            }
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 8; ++j) {
                double s = 0.0;
                for (int a = 0; a < 3; ++a) s += B[a][i] * DB[a][j];
                K[i][j] += gp.w * r.detJ * s;
            }
    }
    return K;
}

// 06 eq (S6.1), A2 step 1.
Q4K q4_vol_stiffness(const std::array<double, 4>& xn, const std::array<double, 4>& zn) {
    q4_area(xn, zn);  // A2 step 1 "throw as q4_geometry" and A3 row c_06a-9: det J > 0 at all four GP (W throws), not only at the centre
    const VolPoint p = q4_vol_points(Q4Variant::selective, xn, zn)[0];
    Q4K K{};
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j) K[i][j] = p.W * p.b[i] * p.b[j];
    return K;
}

// 06 eq (S6.1), A2 step 2.
Q4K q4_stiffness(const std::array<double, 4>& xn, const std::array<double, 4>& zn, double G, double kappa_over_G_value) {
    check_finite_pos(G, "G must be finite and > 0");
    check_kappa_over_G(kappa_over_G_value);
    const Q4K Ks = q4_shear_stiffness(xn, zn);
    const Q4K Kv = q4_vol_stiffness(xn, zn);
    Q4K K{};
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j) K[i][j] = G * (Ks[i][j] + kappa_over_G_value * Kv[i][j]);
    return K;
}

// 06 eq (S6.2), A2 step 3.
Q4K q4_mass(const std::array<double, 4>& xn, const std::array<double, 4>& zn, double rho) {
    check_finite_pos(rho, "rho must be finite and > 0");
    Q4K M{};
    for (const GaussPoint& gp : q4_gauss()) {
        const Q4Geometry r = q4_geometry(gp.xi, gp.eta, xn, zn);
        const Q4Shape s = q4_shape(gp.xi, gp.eta);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                const double m = rho * gp.w * r.detJ * s.N[i] * s.N[j];  // N^T N has I_2 node blocks
                M[2 * i][2 * j] += m;
                M[2 * i + 1][2 * j + 1] += m;
            }
    }
    return M;
}

// 06 eq (S6.2), A2 step 3.
std::array<double, 8> q4_mass_lumped(const std::array<double, 4>& xn, const std::array<double, 4>& zn, double rho) {
    check_finite_pos(rho, "rho must be finite and > 0");
    std::array<double, 8> m{};
    for (const GaussPoint& gp : q4_gauss()) {
        const Q4Geometry r = q4_geometry(gp.xi, gp.eta, xn, zn);
        const Q4Shape s = q4_shape(gp.xi, gp.eta);
        for (int i = 0; i < 4; ++i) {
            m[2 * i] += rho * gp.w * r.detJ * s.N[i];
            m[2 * i + 1] = m[2 * i];
        }
    }
    return m;
}

}  // namespace seis2d
