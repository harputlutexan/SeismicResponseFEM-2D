// Stage 1 (pilot): plane-strain wave parameters and travelling-wave residual.
// Source: docs/math/01_governing_equations.md, Part A (Status: APPROVED, user, 2026-12-06), equations (S1.7), (S1.11)-(S1.14).
// SI units; z positive downward. Project range 0 <= nu < 0.5; invalid input throws std::invalid_argument (A3 step 1).
#pragma once

namespace seis2d {

// 01 eq (S1.11): Vs = sqrt(G / rho).
double shear_speed(double rho, double G);

// 01 eq (S1.11), (S1.12): Vp = sqrt((lambda + 2 G) / rho), lambda + 2 G = 2 G (1 - nu) / (1 - 2 nu).
double p_speed(double rho, double G, double nu);

// 01 eq (S1.7): lambda = 2 G nu / (1 - 2 nu).
double lame_lambda_from_G(double G, double nu);

// 01 eq (S1.7): lambda = E nu / ((1 + nu)(1 - 2 nu)).
double lame_lambda_from_E(double E, double nu);

// 01 eq (S1.7): G = E / (2 (1 + nu)).
double shear_modulus_from_E(double E, double nu);

// 01 eq (S1.12): constrained modulus lambda + 2 G = 2 G (1 - nu) / (1 - 2 nu).
double p_modulus_from_G(double G, double nu);

// 01 eq (S1.12): Vp / Vs = sqrt(2 (1 - nu) / (1 - 2 nu)).
double vp_over_vs(double nu);

// 01 eq (S1.12): sigma_yy / sigma_zz = nu / (1 - nu) for a P wave.
double sigma_yy_over_zz(double nu);

// 01 eq (S1.13), (S1.14), A3 step 4: relative residual r = (rho u_tt - M u_zz) / (2 rho) of the travelling wave
// u = (t - d z / V)^2 (f'' = 2), from central differences with steps hz, ht. d = +1 down, d = -1 up.
// Exact value 1 - M / (rho V^2).
double travelling_residual(double M, double rho, double V, int d, double z, double t, double hz, double ht);

}  // namespace seis2d
