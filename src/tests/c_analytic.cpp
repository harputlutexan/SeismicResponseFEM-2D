// Copied unchanged from the 1D project (read-only source), 2026-12-05.
// Source: code/tests/test_analytic.cpp
// Source sha256: b3e19204a20e23d4c73680cc95d82a8e3b2fafc3d9dd30942f341112ebdebbaf
// Only this header comment was added; the content below is the original.
// Module analytic: hand-check tests of docs/math/01_governing_pde.md §8.
// Test values: rho=2000, Vs=200, H=10 (G=8e7); halfspace rho_b=2000, Vb=400.
#include "../analytic.hpp"
#include "testfw.hpp"

using namespace seis;

namespace {
const double rho = 2000.0, Vs = 200.0, H = 10.0, G = rho * Vs * Vs;
const double rb = 2000.0, Vb = 400.0;
}  // namespace

TEST("01-a1") {  // f_n, n=1,2,3 ; tol 1e-12 relative
    tf::rel("f1", rigid_base_frequency(1, Vs, H), 5.0, 1e-12);
    tf::rel("f2", rigid_base_frequency(2, Vs, H), 15.0, 1e-12);
    tf::rel("f3", rigid_base_frequency(3, Vs, H), 25.0, 1e-12);
}

TEST("01-a2") {  // ratios 3, 5 ; tol 1e-12 relative
    const double f1 = rigid_base_frequency(1, Vs, H);
    tf::rel("f2/f1", rigid_base_frequency(2, Vs, H) / f1, 3.0, 1e-12);
    tf::rel("f3/f1", rigid_base_frequency(3, Vs, H) / f1, 5.0, 1e-12);
}

TEST("01-a3") {  // phi_1 at 0, H, H/2 ; tol 1e-12 absolute
    tf::abs("phi1(0)", rigid_base_mode_shape(1, 0.0, H), 1.0, 1e-12);
    tf::abs("phi1(H)", rigid_base_mode_shape(1, H, H), 0.0, 1e-12);
    tf::abs("phi1(H/2)", rigid_base_mode_shape(1, H / 2, H), std::cos(tf::kPi / 4), 1e-12);
}

TEST("01-b1") {  // alpha_z = 0.5 ; tol 1e-12 relative
    tf::rel("alpha_z", impedance_ratio(rho, Vs, rb, Vb), 0.5, 1e-12);
}

TEST("01-b2") {  // |A| at 5 Hz = 2 ; tol 1e-12 relative
    tf::rel("|A|(5)", one_layer_amplification(5.0, rho, Vs, H, rb, Vb), 2.0, 1e-12);
}

TEST("01-b3") {  // |A| at 0 and 10 Hz = 1 ; tol 1e-12 relative
    tf::rel("|A|(0)", one_layer_amplification(0.0, rho, Vs, H, rb, Vb), 1.0, 1e-12);
    tf::rel("|A|(10)", one_layer_amplification(10.0, rho, Vs, H, rb, Vb), 1.0, 1e-12);
}

TEST("01-b4") {  // |A| at 2.5 Hz = 1.264911 ; tol 1e-6 relative
    tf::rel("|A|(2.5)", one_layer_amplification(2.5, rho, Vs, H, rb, Vb), 1.264911, 1e-6);
}

TEST("01-b5") {  // |A| at 4.5 Hz = 1.930394 (< 2) ; tol 1e-6 relative
    const double A = one_layer_amplification(4.5, rho, Vs, H, rb, Vb);
    tf::rel("|A|(4.5)", A, 1.930394, 1e-6);
    CHECK(A < 2.0);
}

TEST("01-b6") {  // |A| at 15 Hz = 2 ; tol 1e-12 relative
    tf::rel("|A|(15)", one_layer_amplification(15.0, rho, Vs, H, rb, Vb), 2.0, 1e-12);
}

TEST("01-b7") {  // matched impedance (Vb=200) -> |A| = 1 at 2.5 and 7.3 Hz ; tol 1e-12 relative
    tf::rel("|A|(2.5)", one_layer_amplification(2.5, rho, Vs, H, 2000.0, 200.0), 1.0, 1e-12);
    tf::rel("|A|(7.3)", one_layer_amplification(7.3, rho, Vs, H, 2000.0, 200.0), 1.0, 1e-12);
}

TEST("01-b8") {  // rigid limit, rho_b*Vb = 1e15, f = 10/3 Hz -> 2 ; tol 1e-6 relative
    tf::rel("|A|(10/3)", one_layer_amplification(10.0 / 3.0, rho, Vs, H, 2.5e12, 400.0), 2.0, 1e-6);
}

TEST("01-c1") {  // a=1 -> tau(H)=2e4 Pa, u(0)-u(H)=-1.25e-3 m ; tol 1e-12 relative
    tf::rel("tau(H)", quasi_static_base_traction(rho, 1.0, H), 2.0e4, 1e-12);
    tf::rel("u0-uH", quasi_static_offset(rho, 1.0, H, G), -1.25e-3, 1e-12);
}

TEST("01-c2") {  // interface strain ratio gamma+/gamma- = G-/G+ = 0.25 ; "exact" (tol 0)
    const double Gm = rho * Vs * Vs, Gp = 2000.0 * 400.0 * 400.0;
    CHECK(Gp == 3.2e8);
    const double tau = 1.0;  // any common interface stress (01 §2.3 item 2)
    tf::abs("gamma+/gamma-", (tau / Gp) / (tau / Gm), 0.25, 0.0);
}

TEST_NOTE("01-s6-step1", "input checks of 01 §6 Step 1") {
    bool thrown = false;
    try { rigid_base_frequency(0, Vs, H); } catch (const std::invalid_argument&) { thrown = true; }
    CHECK(thrown);
    thrown = false;
    try { one_layer_amplification(-1.0, rho, Vs, H, rb, Vb); } catch (const std::invalid_argument&) { thrown = true; }
    CHECK(thrown);
}

int main() { return tf::run_all(); }
