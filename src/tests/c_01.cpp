// Test c_01 (stage 1): plane-strain wave parameters and travelling-wave residual.
// Source of all values and tolerances: docs/math/01_governing_equations.md, Part A, table A4 (rows c_01-1 ... c_01-9).
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

#include "../wave_params.hpp"
#include "testfw.hpp"

using namespace seis2d;

namespace {
const double kRho = 2000.0;  // A4 input
const double kG = 8.0e7;     // A4 input
const double kZ = 3.0, kT = 0.01, kHz = 0.1, kHt = 1.0e-3;  // A3 step 5

const char* g_row = "";

// Observed-value printing (stage gate 2026-12-06): the line starts with two spaces so it is not counted as a row line.
// The value is printed before the check, so a failing row also shows it. Limits and tolerances are those of A4.
void orel(const char* what, double got, double want, double tol) {
    std::printf("  obs %s %s observed %.9g expected %.9g limit %.3g rel\n", g_row, what, got, want, tol);
    tf::rel(what, got, want, tol);
}
void oabs(const char* what, double got, double want, double tol) {
    std::printf("  obs %s %s observed %.9g expected %.9g limit %.3g abs\n", g_row, what, got, want, tol);
    tf::abs(what, got, want, tol);
}

template <class F>
bool throws(F f) {
    try {
        f();
    } catch (const std::invalid_argument&) {
        return true;
    }
    return false;
}
}  // namespace

TEST_NOTE("c_01-1", "Vs from G and from E") {
    g_row = "c_01-1";
    orel("Vs(G)", shear_speed(kRho, kG), 200.0, 1e-12);
    const double E[3] = {1.6e8, 2.0e8, 2.384e8};
    const double nu[3] = {0.0, 0.25, 0.49};
    for (int i = 0; i < 3; ++i) orel("Vs(E)", shear_speed(kRho, shear_modulus_from_E(E[i], nu[i])), 200.0, 1e-12);
}

TEST_NOTE("c_01-2", "lambda from G, nu") {
    g_row = "c_01-2";
    oabs("lambda nu=0", lame_lambda_from_G(kG, 0.0), 0.0, 1e-6);
    orel("lambda nu=0.25", lame_lambda_from_G(kG, 0.25), 8.0e7, 1e-12);
    orel("lambda nu=1/3", lame_lambda_from_G(kG, 1.0 / 3.0), 1.6e8, 1e-12);
    orel("lambda nu=0.49", lame_lambda_from_G(kG, 0.49), 3.92e9, 1e-12);
}

TEST_NOTE("c_01-3", "lambda from E, nu") {
    g_row = "c_01-3";
    orel("lambda E=2e8 nu=0.25", lame_lambda_from_E(2.0e8, 0.25), 8.0e7, 1e-12);
    orel("lambda E=2.384e8 nu=0.49", lame_lambda_from_E(2.384e8, 0.49), 3.92e9, 1e-12);
}

TEST_NOTE("c_01-4", "Vp") {
    g_row = "c_01-4";
    orel("Vp nu=0.25", p_speed(kRho, kG, 0.25), 346.4102, 1e-6);
    orel("Vp nu=1/3", p_speed(kRho, kG, 1.0 / 3.0), 400.0, 1e-12);
    orel("Vp nu=0", p_speed(kRho, kG, 0.0), 282.8427, 1e-6);
    orel("Vp nu=0.49", p_speed(kRho, kG, 0.49), 1428.286, 1e-6);
}

TEST_NOTE("c_01-5", "Vp/Vs and sigma_yy/sigma_zz") {
    g_row = "c_01-5";
    orel("Vp/Vs nu=0.25", vp_over_vs(0.25), std::sqrt(3.0), 1e-12);
    orel("Vp/Vs nu=1/3", vp_over_vs(1.0 / 3.0), 2.0, 1e-12);
    orel("Vp/Vs nu=0", vp_over_vs(0.0), std::sqrt(2.0), 1e-12);
    orel("Vp/Vs nu=0.49", vp_over_vs(0.49), std::sqrt(51.0), 1e-12);
    orel("syy/szz nu=0.25", sigma_yy_over_zz(0.25), 1.0 / 3.0, 1e-12);
    orel("syy/szz nu=1/3", sigma_yy_over_zz(1.0 / 3.0), 0.5, 1e-12);
    oabs("syy/szz nu=0", sigma_yy_over_zz(0.0), 0.0, 1e-12);
    orel("syy/szz nu=0.49", sigma_yy_over_zz(0.49), 0.960784, 1e-6);
}

TEST_NOTE("c_01-6", "S residual") {
    g_row = "c_01-6";
    const double Vs = shear_speed(kRho, kG);
    for (int d = -1; d <= 1; d += 2) oabs("S residual", travelling_residual(kG, kRho, Vs, d, kZ, kT, kHz, kHt), 0.0, 1e-9);
}

TEST_NOTE("c_01-7", "P residual") {
    g_row = "c_01-7";
    const double nus[2] = {0.25, 1.0 / 3.0};
    for (double nu : nus)
        for (int d = -1; d <= 1; d += 2) {
            const double M = p_modulus_from_G(kG, nu);
            const double Vp = p_speed(kRho, kG, nu);
            oabs("P residual", travelling_residual(M, kRho, Vp, d, kZ, kT, kHz, kHt), 0.0, 1e-9);
        }
}

TEST_NOTE("c_01-8", "wrong modulus") {
    g_row = "c_01-8";
    const double Vs = shear_speed(kRho, kG);
    for (int d = -1; d <= 1; d += 2) {
        oabs("S with lambda+2mu, nu=0.25",
                travelling_residual(p_modulus_from_G(kG, 0.25), kRho, Vs, d, kZ, kT, kHz, kHt), -2.0, 1e-9);
        oabs("S with lambda+2mu, nu=1/3",
                travelling_residual(p_modulus_from_G(kG, 1.0 / 3.0), kRho, Vs, d, kZ, kT, kHz, kHt), -3.0, 1e-9);
        oabs("P with mu, nu=0.25",
                travelling_residual(kG, kRho, p_speed(kRho, kG, 0.25), d, kZ, kT, kHz, kHt), 2.0 / 3.0, 1e-9);
    }
}

TEST_NOTE("c_01-9", "invalid input throws") {
    g_row = "c_01-9";
    std::printf("  obs c_01-9 12 invalid-input calls, each must throw std::invalid_argument (limit: 12 of 12)\n");
    CHECK(throws([] { shear_speed(0.0, kG); }));
    CHECK(throws([] { shear_speed(kRho, 0.0); }));
    CHECK(throws([] { shear_speed(kRho, -1.0); }));
    CHECK(throws([] { shear_modulus_from_E(0.0, 0.25); }));
    CHECK(throws([] { lame_lambda_from_G(kG, -0.1); }));
    CHECK(throws([] { lame_lambda_from_G(kG, 0.5); }));
    CHECK(throws([] { lame_lambda_from_E(2.0e8, -0.1); }));
    CHECK(throws([] { lame_lambda_from_E(2.0e8, 0.5); }));
    CHECK(throws([] { p_speed(0.0, kG, 0.25); }));
    CHECK(throws([] { p_speed(kRho, 0.0, 0.25); }));
    CHECK(throws([] { p_speed(kRho, kG, -0.1); }));
    CHECK(throws([] { p_speed(kRho, kG, 0.5); }));

    // Non-finite inputs (review M1, user decision 2026-12-08): +inf and NaN must throw as well; counted separately.
    const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
    int total = 0, ok = 0;
#define NF(call)                                          \
    do {                                                  \
        ++total;                                          \
        if (throws([&] { (void)(call); })) ++ok;          \
        else std::printf("  obs c_01-9 no throw: %s\n", #call); \
    } while (0)
    for (double x : {inf, nan}) {
        NF(shear_speed(x, kG));
        NF(shear_speed(kRho, x));
        NF(shear_modulus_from_E(x, 0.25));
        NF(p_modulus_from_G(x, 0.25));
        NF(p_speed(x, kG, 0.25));
        NF(p_speed(kRho, x, 0.25));
        NF(lame_lambda_from_G(x, 0.0));
        NF(lame_lambda_from_E(x, 0.25));
        NF(vp_over_vs(x));
        NF(sigma_yy_over_zz(x));
        NF(travelling_residual(x, kRho, 200.0, 1, kZ, kT, kHz, kHt));
        NF(travelling_residual(kG, x, 200.0, 1, kZ, kT, kHz, kHt));
        NF(travelling_residual(kG, kRho, x, 1, kZ, kT, kHz, kHt));
        NF(travelling_residual(kG, kRho, 200.0, 1, x, kT, kHz, kHt));
        NF(travelling_residual(kG, kRho, 200.0, 1, kZ, x, kHz, kHt));
        NF(travelling_residual(kG, kRho, 200.0, 1, kZ, kT, x, kHt));
        NF(travelling_residual(kG, kRho, 200.0, 1, kZ, kT, kHz, x));
    }
    NF(lame_lambda_from_G(inf, -inf));
#undef NF
    std::printf("  obs c_01-9 %d non-finite calls, each must throw std::invalid_argument (limit: %d of %d), observed %d\n", total, total, total, ok);
    CHECK(ok == total);
}

int main() { return tf::run_all(); }
