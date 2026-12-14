// Stage 11: implementation of newmark_const.hpp, copied from the 1D project (read-only source), 2026-12-10.
// Source: docs/math/11_newmark.md, Part A (Status: APPROVED, user, 2026-12-10), A2 step 1, (S11.10), (S11.11).
// 1D source, copied verbatim: code/src/newmark.cpp lines 17 (kPi) and 71-91
//   sha256 fada44561382f78d06c730e39a6f66d188575bf040b4db94aec07ba36b1dfe39
// Only this header comment, the includes and the namespace lines were added.
#include "newmark_const.hpp"

#include <cmath>
#include <stdexcept>

namespace seis {

namespace {
constexpr double kPi = 3.14159265358979323846;
}  // namespace

// 11 eq (11.7): phase per step 2 atan(Omega/2) of the average-acceleration scheme.
double newmark_phase(double Omega) { return 2.0 * std::atan(0.5 * Omega); }

// 11 eq (11.7): T_h / T.
double newmark_period_ratio(double Omega) {
    if (Omega == 0.0) return 1.0;
    return Omega / newmark_phase(Omega);  // (11.7)
}

// 11 §4 items 1-2, eq (11.8): dt_acc, R = ceil(dt_r / dt_acc), dt = dt_r / R.
TimeStepRule time_step_rule(double fmax, double dt_r, double eps_t) {
    if (!(fmax > 0.0) || !(dt_r > 0.0) || !(eps_t > 0.0) || !std::isfinite(fmax) || !std::isfinite(dt_r))
        throw std::invalid_argument("time_step_rule: fmax, dt_r, eps_t must be positive and finite");
    TimeStepRule t{};
    t.dt_acc = std::sqrt(12.0 * eps_t) / (2.0 * kPi * fmax);  // (11.8)
    t.R = static_cast<int>(std::ceil(dt_r / t.dt_acc));
    t.dt = dt_r / t.R;
    t.Omega_fmax = 2.0 * kPi * fmax * t.dt;
    t.period_error_fmax = newmark_period_ratio(t.Omega_fmax) - 1.0;
    return t;
}

}  // namespace seis
