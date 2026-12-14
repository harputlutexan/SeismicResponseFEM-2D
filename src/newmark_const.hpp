// Stage 11: period error and time-step rule of the average-acceleration scheme, copied from the 1D project (read-only
// source), 2026-12-10.
// Source: docs/math/11_newmark.md, Part A (Status: APPROVED, user, 2026-12-10), A2 step 1, (S11.10), (S11.11).
// 1D source, copied verbatim: code/src/newmark.hpp lines 19-32
//   sha256 27f633d21def32c046be5fae4e8673450f675f07c14a8bdb270d4107d3c9d14e
// Only this header comment and the namespace lines were added; the equation numbers "(11.x)" in the copied comments are
// those of the 1D math file 11_newmark.md. Its eq (11.7) is (S11.10), (11.8) is (S11.11).
#pragma once

namespace seis {

// (11.7): Tbar/T = Omega / (2 atan(Omega/2)); 1 for Omega = 0.
double newmark_period_ratio(double Omega);
// (11.7): rotation angle per step, phi = 2 atan(Omega/2).
double newmark_phase(double Omega);

struct TimeStepRule {
    double dt_acc;              // (11.8): sqrt(12 eps_t) / (2 pi fmax)
    int R;                      // ceil(dt_r / dt_acc)
    double dt;                  // dt_r / R
    double Omega_fmax;          // 2 pi fmax dt
    double period_error_fmax;   // Tbar/T - 1 at fmax, (11.7)
};
// 11 §4. eps_t = 0.0025 in the project.
TimeStepRule time_step_rule(double fmax, double dt_r, double eps_t);

}  // namespace seis
