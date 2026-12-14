// Test c_02 (stage 2): plane-strain D matrix. Gate IDs c_02a (rows 1-7) and c_02b (rows 1-6).
// Source of all values and tolerances: docs/math/02_d_matrix.md, Part A, table A4 (G = 8e7, rho = 2000).
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

#include "../d_matrix.hpp"
#include "../wave_params.hpp"
#include "testfw.hpp"

using namespace seis2d;

namespace {
const double kG = 8.0e7, kRho = 2000.0;
const double kNu[4] = {0.0, 0.25, 1.0 / 3.0, 0.49};
// A4 table
const double kD11[4] = {1.6e8, 2.4e8, 3.2e8, 4.08e9};
const double kD12[4] = {0.0, 8.0e7, 1.6e8, 3.92e9};
const double kM2[4] = {2.56e16, 5.12e16, 7.68e16, 1.28e18};
const double kDet[4] = {2.048e24, 4.096e24, 6.144e24, 1.024e26};

const char* g_row = "";

// Observed-value lines start with two spaces (not counted by the gate) and are printed before the check.
void orel(const char* what, double got, double want, double tol) {
    std::printf("  obs %s %s observed %.9g expected %.9g limit %.3g rel\n", g_row, what, got, want, tol);
    tf::rel(what, got, want, tol);
}
void oabs(const char* what, double got, double want, double tol) {
    std::printf("  obs %s %s observed %.9g expected %.9g limit %.3g abs\n", g_row, what, got, want, tol);
    tf::abs(what, got, want, tol);
}
// Relative limit; where the expected value is 0 (relative error undefined) the limit is tol * scale, absolute.
void orel0(const char* what, double got, double want, double tol, double scale) {
    if (want == 0.0) oabs(what, got, 0.0, tol * scale);
    else orel(what, got, want, tol);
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

// Non-finite-input counter (review M1, user decision 2026-12-08): +inf and NaN must throw; counted apart from the rows above.
int g_nf_total = 0, g_nf_ok = 0;
#define NF(call)                                                       \
    do {                                                               \
        ++g_nf_total;                                                  \
        if (throws([&] { (void)(call); })) ++g_nf_ok;                  \
        else std::printf("  obs %s no throw: %s\n", g_row, #call);       \
    } while (0)
void nf_finish() {
    std::printf("  obs %s %d non-finite calls, each must throw std::invalid_argument (limit: %d of %d), observed %d\n", g_row,
                g_nf_total, g_nf_total, g_nf_total, g_nf_ok);
    const bool ok = g_nf_ok == g_nf_total;
    g_nf_total = g_nf_ok = 0;
    if (!ok) throw tf::Failure("non-finite input did not throw (see obs lines above)");
}
const double kInf = std::numeric_limits<double>::infinity(), kNaN = std::numeric_limits<double>::quiet_NaN();

// Compare a full D with the A4 table row i.
void check_table(const Mat3& D, int i, double tol) {
    orel0("D11", D[0], kD11[i], tol, kD11[i]);
    orel0("D22", D[4], kD11[i], tol, kD11[i]);
    orel0("D12", D[1], kD12[i], tol, kD11[i]);
    orel0("D21", D[3], kD12[i], tol, kD11[i]);
    orel("D33", D[8], 8.0e7, tol);
    oabs("D13", D[2], 0.0, 0.0);
    oabs("D23", D[5], 0.0, 0.0);
    oabs("D31", D[6], 0.0, 0.0);
    oabs("D32", D[7], 0.0, 0.0);
}
}  // namespace

TEST_NOTE("c_02a-1", "d_matrix_plane_strain table") {
    g_row = "c_02a-1";
    for (int i = 0; i < 4; ++i) {
        const Mat3 D = d_matrix_plane_strain(kG, kNu[i]);
        check_table(D, i, 1e-12);
        CHECK(D[1] == D[3]);  // bitwise
    }
}

TEST_NOTE("c_02a-2", "d_matrix_from_E_nu table") {
    g_row = "c_02a-2";
    for (int i = 0; i < 4; ++i) check_table(d_matrix_from_E_nu(2.0 * kG * (1.0 + kNu[i]), kNu[i]), i, 1e-12);
}

TEST_NOTE("c_02a-3", "leading minors, is_spd, control") {
    g_row = "c_02a-3";
    for (int i = 0; i < 4; ++i) {
        const Mat3 D = d_matrix_plane_strain(kG, kNu[i]);
        const Vec3 m = leading_minors(D);
        orel("m1", m[0], kD11[i], 1e-9);
        orel("m2", m[1], kM2[i], 1e-9);
        orel("m3", m[2], kDet[i], 1e-9);
        CHECK(is_spd(D));
    }
    const Mat3 C = {1, 2, 0, 2, 1, 0, 0, 0, 1};
    orel("control m2", leading_minors(C)[1], -3.0, 1e-9);
    CHECK(!is_spd(C));
}

TEST_NOTE("c_02a-4", "uniaxial strain stress ratios") {
    g_row = "c_02a-4";
    const double want[4] = {0.0, 1.0 / 3.0, 0.5, 0.960784313725};
    for (int i = 0; i < 4; ++i) {
        const Mat3 D = d_matrix_plane_strain(kG, kNu[i]);
        const Vec3 s = stress_from_strain(D, {0.0, 1.0e-3, 0.0});
        const double syy = lame_lambda_from_G(kG, kNu[i]) * (0.0 + 1.0e-3);
        oabs("sxx/szz", s[0] / s[1], want[i], 1e-6);
        oabs("syy/szz", syy / s[1], want[i], 1e-6);
    }
}

TEST_NOTE("c_02a-5", "stress from strain, nu = 0.25") {
    g_row = "c_02a-5";
    const Mat3 D = d_matrix_plane_strain(kG, 0.25);
    const double lam = lame_lambda_from_G(kG, 0.25);
    {
        const Vec3 s = stress_from_strain(D, {0.0, 0.0, 1.0e-3});
        const double tol = 1e-9 * 8.0e4;
        oabs("sxx", s[0], 0.0, tol);
        oabs("szz", s[1], 0.0, tol);
        oabs("tau", s[2], 8.0e4, tol);
    }
    {
        const Vec3 s = stress_from_strain(D, {1.0e-3, -2.0e-3, 4.0e-3});
        const double syy = lam * (1.0e-3 - 2.0e-3);
        const double tol = 1e-9 * 4.0e5;  // |sigma|_max = 4e5
        oabs("sxx", s[0], 8.0e4, tol);
        oabs("szz", s[1], -4.0e5, tol);
        oabs("tau", s[2], 3.2e5, tol);
        oabs("syy", syy, -8.0e4, tol);
    }
}

TEST_NOTE("c_02a-6", "wave speeds from D") {
    g_row = "c_02a-6";
    const double vp[4] = {282.842712475, 346.410161514, 400.0, 1428.28568571};
    for (int i = 0; i < 4; ++i) {
        const Mat3 D = d_matrix_plane_strain(kG, kNu[i]);
        orel("sqrt(D11/rho)", std::sqrt(D[0] / kRho), vp[i], 1e-6);
    }
    orel("sqrt(D33/rho)", std::sqrt(d_matrix_plane_strain(kG, 0.25)[8] / kRho), 200.0, 1e-6);
}

TEST_NOTE("c_02a-7", "invalid input throws") {
    g_row = "c_02a-7";
    std::printf("  obs c_02a-7 11 invalid-input calls, each must throw std::invalid_argument (limit: 11 of 11)\n");
    CHECK(throws([] { d_matrix_plane_strain(0.0, 0.25); }));
    CHECK(throws([] { d_matrix_plane_strain(kG, -0.1); }));
    CHECK(throws([] { d_matrix_plane_strain(kG, 0.5); }));
    CHECK(throws([] { d_matrix_plane_strain(kG, 0.6); }));
    CHECK(throws([] { d_matrix_from_E_nu(0.0, 0.25); }));
    CHECK(throws([] { d_matrix_from_E_nu(2.0e8, -0.1); }));
    CHECK(throws([] { d_matrix_from_E_nu(2.0e8, 0.5); }));
    CHECK(throws([] { d_matrix_from_E_nu(2.0e8, 0.6); }));
    CHECK(throws([] { bulk_modulus_from_G_nu(0.0, 0.25); }));
    CHECK(throws([] { bulk_modulus_from_G_nu(kG, 0.5); }));
    CHECK(throws([] { bulk_modulus_from_G_nu(kG, -0.1); }));
    for (double x : {kInf, kNaN}) {
        NF(d_matrix_plane_strain(x, 0.25));
        NF(d_matrix_plane_strain(kG, x));
        NF(d_matrix_from_E_nu(x, 0.25));
        NF(d_matrix_from_E_nu(2.0e8, x));
        NF(bulk_modulus_from_G_nu(x, 0.25));
        NF(bulk_modulus_from_G_nu(kG, x));
    }
    NF(d_matrix_plane_strain(kG, -kInf));
    nf_finish();
}

TEST_NOTE("c_02b-1", "bulk modulus") {
    g_row = "c_02b-1";
    const double want[4] = {1.6e8 / 3.0, 4.0e8 / 3.0, 6.4e8 / 3.0, 1.192e10 / 3.0};
    for (int i = 0; i < 4; ++i) orel("K", bulk_modulus_from_G_nu(kG, kNu[i]), want[i], 1e-11);
}

TEST_NOTE("c_02b-2", "d_matrix_from_G_K round trip") {
    g_row = "c_02b-2";
    const double K[4] = {1.6e8 / 3.0, 4.0e8 / 3.0, 6.4e8 / 3.0, 1.192e10 / 3.0};
    for (int i = 0; i < 4; ++i) check_table(d_matrix_from_G_K(kG, K[i]), i, 1e-11);
}

// Row-local soft checking: every sub-case runs and prints its observed value; failures are
// collected and the row fails at the end (testfw.hpp unchanged; tf::rel/abs throw at first failure).
int g_soft_failed = 0;
template <class F>
void soft(F f) {
    try {
        f();
    } catch (const tf::Failure& e) {
        ++g_soft_failed;
        std::printf("  obs %s sub-case FAILED: %s\n", g_row, e.what());
    }
}
void soft_finish() {
    if (g_soft_failed > 0) {
        const int n = g_soft_failed;
        g_soft_failed = 0;
        throw tf::Failure(std::to_string(n) + " sub-case(s) not met (see obs lines above)");
    }
}

TEST_NOTE("c_02b-3", "large K") {
    g_row = "c_02b-3";
    g_soft_failed = 0;
    {
        const Mat3 D = d_matrix_from_G_K(kG, 2.2e9);
        soft([&] { orel("D11 K=2.2e9", D[0], 2306666666.6667, 1e-9); });
        soft([&] { orel("D12 K=2.2e9", D[1], 2146666666.6667, 1e-9); });
        soft([&] { orel("D33 K=2.2e9", D[8], 8.0e7, 1e-9); });
        soft([&] { CHECK(std::isfinite(D[0]) && std::isfinite(D[1])); });
    }
    {
        const Mat3 D = d_matrix_from_G_K(kG, 1.0e12);
        soft([&] { orel("D11 K=1e12", D[0], 1000106666666.6667, 1e-9); });
        soft([&] { orel("D12 K=1e12", D[1], 999946666666.6667, 1e-9); });
        soft([&] { orel("D11-D12 K=1e12", D[0] - D[1], 1.6e8, 1e-9); });
        soft([&] { orel("D33 K=1e12", D[8], 8.0e7, 1e-9); });
        soft([&] { CHECK(std::isfinite(D[0]) && std::isfinite(D[1])); });
    }
    soft_finish();
}

TEST_NOTE("c_02b-4", "poisson_from_G_K") {
    g_row = "c_02b-4";
    g_soft_failed = 0;
    const double K[4] = {4.0e8 / 3.0, 6.4e8 / 3.0, 2.2e9, 1.0e12};
    const double want[4] = {0.25, 1.0 / 3.0, 0.482035928144, 0.499960001067};
    for (int i = 0; i < 4; ++i) {
        const double nu = poisson_from_G_K(kG, K[i]);
        soft([&] { oabs("nu", nu, want[i], 1e-9); });
        soft([&] { CHECK(nu < 0.5); });
    }
    soft_finish();
}

TEST_NOTE("c_02b-5", "K = 2.2e9, stresses and mean stress") {
    g_row = "c_02b-5";
    const double K = 2.2e9;
    const Mat3 D = d_matrix_from_G_K(kG, K);
    const Vec3 s = stress_from_strain(D, {1.0e-3, 2.0e-3, 0.0});
    const double syy = (K - 2.0 * kG / 3.0) * (1.0e-3 + 2.0e-3);  // (S2.9), lambda = K - 2G/3 (S2.6)
    orel("sxx", s[0], 6.6e6, 1e-9);
    orel("szz", s[1], 6.76e6, 1e-9);
    orel("syy", syy, 6.44e6, 1e-9);
    const double mean = (s[0] + syy + s[1]) / 3.0;  // (S2.10)
    orel("mean", mean, 6.6e6, 1e-9);
    orel("mean vs 3e-3 K", mean, 3.0e-3 * K, 1e-9);
}

TEST_NOTE("c_02b-6", "invalid input throws") {
    g_row = "c_02b-6";
    std::printf("  obs c_02b-6 10 invalid-input calls, each must throw std::invalid_argument (limit: 10 of 10)\n");
    CHECK(throws([] { d_matrix_from_G_K(kG, 0.0); }));
    CHECK(throws([] { d_matrix_from_G_K(kG, -1.0e8); }));
    CHECK(throws([] { d_matrix_from_G_K(kG, 5.0e7); }));
    CHECK(throws([] { d_matrix_from_G_K(0.0, 2.2e9); }));
    CHECK(throws([] { d_matrix_from_G_K(-kG, 2.2e9); }));
    CHECK(throws([] { poisson_from_G_K(0.0, 2.2e9); }));
    CHECK(throws([] { poisson_from_G_K(-kG, 2.2e9); }));
    CHECK(throws([] { poisson_from_G_K(kG, 0.0); }));
    CHECK(throws([] { poisson_from_G_K(kG, -1.0e8); }));
    CHECK(throws([] { poisson_from_G_K(kG, 5.0e7); }));
    for (double x : {kInf, kNaN}) {
        NF(d_matrix_from_G_K(x, 2.2e9));
        NF(d_matrix_from_G_K(kG, x));
        NF(poisson_from_G_K(x, 2.2e9));
        NF(poisson_from_G_K(kG, x));
    }
    NF(d_matrix_from_G_K(kG, -kInf));
    NF(poisson_from_G_K(kG, -kInf));
    nf_finish();
}

int main() { return tf::run_all(); }
