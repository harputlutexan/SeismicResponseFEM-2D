// Stage 11: the pure scalar 1D test 11-j of the time-step rule, copied from the 1D project (read-only source), 2026-12-10.
// Source: docs/math/11_newmark.md, Part A (Status: APPROVED, user, 2026-12-10), A2 step 2, D1.
// 1D source: code/tests/test_newmark.cpp
//   sha256 da9af46ab989649534a0787316699b5e3b0b6714910cdddd6c194b88ed01930d
//   lines 27-28 (using), 255-264 (11-j), 462 (main).
// unused 1D preamble removed; test body and ID verbatim. From the preamble only the needed includes (include path edit:
// "../src/newmark.hpp" -> "../newmark_const.hpp") and lines 27-28 are kept.
#include <cmath>

#include "../newmark_const.hpp"
#include "testfw.hpp"

using namespace seis;
using tf::kPi;

TEST("11-j") {  // dt rule (11.8), fmax = 25, dt_r = 0.01, eps_t = 0.0025 ; 1e-4 relative
    const TimeStepRule r = time_step_rule(25.0, 0.01, 0.0025);
    tf::rel("dt_acc", r.dt_acc, 1.10266e-3, 1e-4);
    CHECK(r.R == 10);
    tf::rel("dt", r.dt, 0.001, 1e-12);
    tf::rel("period error 25 Hz", r.period_error_fmax, 0.002053, 1e-4);
    // 0.817 % is printed to 3 digits: checked at half a unit in the last printed digit (convention).
    tf::abs("period error 50 Hz", newmark_period_ratio(2 * kPi * 50 * r.dt) - 1, 0.00817, 5e-6);
    tf::rel("omega_max dt", std::sqrt(12.0) * 10 * 25 * r.dt, 0.8660, 1e-4);
}

int main() { return tf::run_all(); }
