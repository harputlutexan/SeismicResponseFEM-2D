// Copied unchanged from the 1D project (read-only source), 2026-12-05.
// Source: code/src/analytic.hpp
// Source sha256: 0603237413b628738a02f6dd986a4af8cc5b1784109099ab14470f2ed3add89a
// Only this header comment was added; the content below is the original.
// Closed-form references from docs/math/01_governing_pde.md (topic 01).
// SI units, per unit horizontal area; z positive downward (01 §1).
#pragma once

namespace seis {

// 01 §6, eq. (1.5): f_n = (2n-1) Vs / (4H) [Hz], uniform layer on rigid base.
double rigid_base_frequency(int n, double Vs, double H);

// 01 eq. (1.5): phi_n(z) = cos((2n-1) pi z / (2H)).
double rigid_base_mode_shape(int n, double z, double H);

// 01 eq. (1.6): alpha_z = rho Vs / (rho_b Vb).
double impedance_ratio(double rho, double Vs, double rho_b, double Vb);

// 01 §6, eq. (1.7): |A(f)| surface/outcrop, one undamped layer on halfspace.
double one_layer_amplification(double f, double rho, double Vs, double H,
                               double rho_b, double Vb);

// 01 §5: u(0) - u(H) = -rho a H^2 / (2G) under constant base acceleration a.
double quasi_static_offset(double rho, double a, double H, double G);

// 01 §5: base traction tau(H) = rho a H.
double quasi_static_base_traction(double rho, double a, double H);

}  // namespace seis
