// Test b_01 (stage 13): P wave in a homogeneous column, vertical direction (d = 1), refinements s = 1, 2, 4; rows 1-5.
// Source of the rows: docs/math/13_system_verification.md, Part A: (S13.5) pulse, (S13.6) e_s, p_k, q, A1 test values,
// A3 run rows. Limits: docs/plan/acceptance_criteria.md, section "b_01" (LOCKED, user, 2026-12-11), copied unchanged.
// Synthetic test values only (no client data). Run from the project root.
#include <cmath>

#include "../runs13.hpp"
#include "run_rows.hpp"
#include "testfw.hpp"

using namespace runs13;

namespace {
// Locked limits.
constexpr double kLimE1 = 1e-3;     // b_01-1: e_1 <= 1e-3
constexpr double kLimE2 = 2.5e-4;   // b_01-2: e_2 <= 2.5e-4
constexpr double kLimE4 = 6e-5;     // b_01-3: e_4 <= 6e-5
constexpr double kLimRate = 1.5;    // b_01-4: p_0 >= 1.5 and p_1 >= 1.5
constexpr double kLimQ = 1e-3;      // b_01-5: |q - 1| <= 1e-3 (s = 1)

rows::Once<PulseRun> g_s1([] { return run_pulse(kPMatched, 1); });
rows::Once<PulseRun> g_s2([] { return run_pulse(kPMatched, 2); });
rows::Once<PulseRun> g_s4([] { return run_pulse(kPMatched, 4); });
}  // namespace

TEST_NOTE("b_01-1", "(S13.6): delay error e_1") { rows::le("b_01-1", "e_1", delay_error(g_s1.get()), kLimE1); }

TEST_NOTE("b_01-2", "(S13.6): delay error e_2") { rows::le("b_01-2", "e_2", delay_error(g_s2.get()), kLimE2); }

TEST_NOTE("b_01-3", "(S13.6): delay error e_4") { rows::le("b_01-3", "e_4", delay_error(g_s4.get()), kLimE4); }

TEST_NOTE("b_01-4", "(S13.6): observed rates p_0 and p_1") {
    const double e1 = delay_error(g_s1.get()), e2 = delay_error(g_s2.get()), e4 = delay_error(g_s4.get());
    const double p0 = observed_rate(e1, e2), p1 = observed_rate(e2, e4);
    std::printf("  obs b_01-4 p_0 value %.6e limit >= %.6e\n", p0, kLimRate);
    std::printf("  obs b_01-4 p_1 value %.6e limit >= %.6e\n", p1, kLimRate);
    if (!(std::isfinite(p0) && std::isfinite(p1) && p0 >= kLimRate && p1 >= kLimRate))
        throw tf::Failure("observed rate not finite or below the limit (both p_0 and p_1 must hold)");
}

TEST_NOTE("b_01-5", "(S13.6): amplitude ratio |q - 1|, s = 1") {
    rows::le("b_01-5", "|q-1|", std::fabs(amplitude_ratio(g_s1.get()) - 1.0), kLimQ);
}

int main() { return tf::run_all(); }
