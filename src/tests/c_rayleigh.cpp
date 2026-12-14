// Stage 9: the pure scalar 1D tests of Rayleigh damping, copied from the 1D project (read-only source), 2026-12-10.
// Source: docs/math/09_rayleigh_damping.md, Part A (Status: APPROVED, user, 2026-12-10), A2 step 2.
// 1D source: code/tests/test_damping.cpp
//   sha256 dd23903dc8cfeae1f5d3e93dbe49cd624b07d2fcf5f6f3ea52ce8c5f6dffb5b0
//   lines 26-73 (07-a, 07-b, 07-c, 07-d, 07-e), 126-136 (07-j), 189-195 (07-s5-step2).
// unused 1D preamble removed; test bodies verbatim. From the preamble only the needed includes (include path edit:
// "../src/damping.hpp" -> "../rayleigh.hpp"), `using namespace seis`, `pi` and `coef_a()` are kept; main is as in 1D.
// Not carried (need 1D-only modules or functions): 07-f, g, h, i, k, l, m, o, n1, n2, n3.
#include "../rayleigh.hpp"
#include "testfw.hpp"

#include <vector>

using namespace seis;

namespace {

const double pi = tf::kPi;

// 07-a anchors: xi = 0.05, fA = 1, fB = 3 Hz
RayleighCoef coef_a() { return rayleigh_coefficients(0.05, 1.0, 3.0); }

}  // namespace

TEST("07-a") {  // alpha = 0.15 pi = 0.4712389; beta = 0.05/(4 pi) = 0.003978874 ; 1e-12 relative
    const RayleighCoef c = coef_a();
    tf::rel("alpha", c.alpha, 0.15 * pi, 1e-12);
    tf::rel("beta", c.beta, 0.05 / (4.0 * pi), 1e-12);
    tf::abs("alpha printed", c.alpha, 0.4712389, 5e-8);   // printed to 7 decimals: half a unit
    tf::abs("beta printed", c.beta, 0.003978874, 5e-10);  // printed to 9 decimals: half a unit
}

TEST("07-b") {  // V8: (7.2) at fA, fB: 0.0375+0.0125 = 0.05 at 1 Hz; 0.0125+0.0375 = 0.05 at 3 Hz ; 1e-12 relative
    const RayleighCoef c = coef_a();
    const double w1 = 2 * pi * 1.0, w3 = 2 * pi * 3.0;
    tf::rel("mass term 1 Hz", c.alpha / (2 * w1), 0.0375, 1e-12);
    tf::rel("stiff term 1 Hz", c.beta * w1 / 2, 0.0125, 1e-12);
    tf::rel("mass term 3 Hz", c.alpha / (2 * w3), 0.0125, 1e-12);
    tf::rel("stiff term 3 Hz", c.beta * w3 / 2, 0.0375, 1e-12);
    tf::rel("xi(1)", rayleigh_xi(c, 1.0), 0.05, 1e-12);
    tf::rel("xi(3)", rayleigh_xi(c, 3.0), 0.05, 1e-12);
}

TEST("07-c") {  // minimum at f* = sqrt3 = 1.732051 Hz, xi = 0.866025*0.05 = 0.04330127 ; 1e-9
    // f* and 0.866025 are printed to 7/6 digits: checked at 1e-9 against the closed forms
    // sqrt(fA fB) and 2 sqrt(fA fB)/(fA+fB), and at 1e-6 against the printed values.
    const RayleighCoef c = coef_a();
    const double fs = std::sqrt(1.0 * 3.0);
    tf::abs("f* printed", fs, 1.732051, 1e-6);
    tf::abs("xi(f*)", rayleigh_xi(c, fs), 0.04330127, 1e-9);
    tf::abs("xi(f*) closed form", rayleigh_xi(c, fs), 0.05 * 2 * std::sqrt(3.0) / 4, 1e-9);
    tf::abs("normalized min printed", rayleigh_xi_normalized(fs, 1.0, 3.0), 0.866025, 1e-6);
    CHECK(rayleigh_xi(c, fs * 1.001) > rayleigh_xi(c, fs) && rayleigh_xi(c, fs / 1.001) > rayleigh_xi(c, fs));
}

TEST("07-d") {  // (7.4), 07-a anchors: 2.575 (10 Hz); 7.525 (0.1 Hz); 1.625 (0.5 and 6 Hz) ; 1e-12
    tf::rel("10 Hz", rayleigh_xi_normalized(10.0, 1.0, 3.0), 2.575, 1e-12);
    tf::rel("0.1 Hz", rayleigh_xi_normalized(0.1, 1.0, 3.0), 7.525, 1e-12);
    tf::rel("0.5 Hz", rayleigh_xi_normalized(0.5, 1.0, 3.0), 1.625, 1e-12);
    tf::rel("6 Hz", rayleigh_xi_normalized(6.0, 1.0, 3.0), 1.625, 1e-12);
    tf::rel("(7.4) = (7.2)/xi at 10 Hz", rayleigh_xi(coef_a(), 10.0) / 0.05, 2.575, 1e-12);
}

TEST("07-e") {  // equal anchors fA=fB=2, xi=0.05: alpha = 0.2 pi, beta = 0.0125/pi; xi(2)=0.05 is the minimum ; 1e-12
    const RayleighCoef c = rayleigh_coefficients(0.05, 2.0, 2.0);
    tf::rel("alpha", c.alpha, 0.2 * pi, 1e-12);
    tf::rel("beta", c.beta, 0.0125 / pi, 1e-12);
    tf::abs("alpha printed", c.alpha, 0.6283185, 5e-8);
    tf::abs("beta printed", c.beta, 0.003978874, 5e-10);
    tf::rel("xi(2)", rayleigh_xi(c, 2.0), 0.05, 1e-12);
    CHECK(rayleigh_xi(c, 2.01) > 0.05 && rayleigh_xi(c, 1.99) > 0.05);
}

TEST("07-j") {  // N3 rule on 04-a1 layers, fmax=25: sum H/Vs = 0.05 s; f0 = 5 Hz; fB = min(25,25) = 25 ; 1e-12
    const std::vector<Layer> L = {{6.0, 1800.0, 150.0}, {4.0, 2000.0, 400.0}};
    tf::rel("sum H/Vs", 6.0 / 150.0 + 4.0 / 400.0, 0.05, 1e-12);
    tf::rel("f0", travel_time_f0(L), 5.0, 1e-12);
    const Anchors a = rayleigh_anchors(L, 25.0);  // must not throw: fB = fmax allowed
    tf::rel("fA", a.fA, 5.0, 1e-12);
    tf::rel("fB", a.fB, 25.0, 1e-12);
    bool thrown = false;  // guard: fA >= fmax is an error (07 §3)
    try { rayleigh_anchors(L, 5.0); } catch (const std::invalid_argument&) { thrown = true; }
    CHECK(thrown);
}

TEST_NOTE("07-s5-step2", "input checks of 07 §1.3 / §5 Step 2") {
    bool t1 = false, t2 = false, t3 = false;
    try { rayleigh_coefficients(-0.01, 1.0, 3.0); } catch (const std::invalid_argument&) { t1 = true; }
    try { rayleigh_coefficients(0.05, 0.0, 3.0); } catch (const std::invalid_argument&) { t2 = true; }
    try { validate_anchors(1.0, 30.0, 25.0); } catch (const std::invalid_argument&) { t3 = true; }
    CHECK(t1 && t2 && t3);
}

int main() { return tf::run_all(); }
