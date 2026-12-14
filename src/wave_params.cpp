// Stage 1 (pilot): implementation of wave_params.hpp.
// Source: docs/math/01_governing_equations.md, Part A (Status: APPROVED, user, 2026-12-06).
#include "wave_params.hpp"

#include <cmath>
#include <stdexcept>

#include "validate.hpp"

namespace seis2d {

// 01 eq (S1.11)
double shear_speed(double rho, double G) {
    check_finite_pos(rho, "rho must be > 0");
    check_finite_pos(G, "G must be > 0");
    return std::sqrt(G / rho);
}

// 01 eq (S1.12)
double p_modulus_from_G(double G, double nu) {
    check_finite_pos(G, "G must be > 0");
    check_nu(nu);
    return 2.0 * G * (1.0 - nu) / (1.0 - 2.0 * nu);
}

// 01 eq (S1.11), (S1.12)
double p_speed(double rho, double G, double nu) {
    check_finite_pos(rho, "rho must be > 0");
    return std::sqrt(p_modulus_from_G(G, nu) / rho);
}

// 01 eq (S1.7)
double lame_lambda_from_G(double G, double nu) {
    check_finite_pos(G, "G must be > 0");
    check_nu(nu);
    return 2.0 * G * nu / (1.0 - 2.0 * nu);
}

// 01 eq (S1.7)
double lame_lambda_from_E(double E, double nu) {
    check_finite_pos(E, "E must be > 0");
    check_nu(nu);
    return E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
}

// 01 eq (S1.7)
double shear_modulus_from_E(double E, double nu) {
    check_finite_pos(E, "E must be > 0");
    check_nu(nu);
    return E / (2.0 * (1.0 + nu));
}

// 01 eq (S1.12)
double vp_over_vs(double nu) {
    check_nu(nu);
    return std::sqrt(2.0 * (1.0 - nu) / (1.0 - 2.0 * nu));
}

// 01 eq (S1.12)
double sigma_yy_over_zz(double nu) {
    check_nu(nu);
    return nu / (1.0 - nu);
}

// 01 eq (S1.13), (S1.14); A3 step 4
double travelling_residual(double M, double rho, double V, int d, double z, double t, double hz, double ht) {
    check_finite_pos(rho, "rho must be > 0");
    check_finite_pos(M, "M must be > 0");
    check_finite_pos(V, "V must be > 0");
    if (d != 1 && d != -1) throw std::invalid_argument("d must be +1 or -1");
    check_finite_pos(hz, "hz must be > 0");
    check_finite_pos(ht, "ht must be > 0");
    check_finite(z, "z must be finite");
    check_finite(t, "t must be finite");
    auto u = [&](double zz, double tt) {
        const double s = tt - d * zz / V;
        return s * s;
    };
    const double utt = (u(z, t + ht) - 2.0 * u(z, t) + u(z, t - ht)) / (ht * ht);
    const double uzz = (u(z + hz, t) - 2.0 * u(z, t) + u(z - hz, t)) / (hz * hz);
    return (rho * utt - M * uzz) / (2.0 * rho);
}

}  // namespace seis2d
