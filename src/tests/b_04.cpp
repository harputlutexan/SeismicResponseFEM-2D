// Test b_04 (stage 13): reflection at the viscous boundary, s = 1; rows 1-3.
// Source of the rows: docs/math/13_system_verification.md, Part A: (S13.5) pulse, (S13.7) Gamma and R_b, A1 test values,
// A3 run rows. Limits: docs/plan/acceptance_criteria.md, section "b_04" (LOCKED, user, 2026-12-11), copied unchanged.
// Synthetic test values only (no client data). Run from the project root.
#include <cmath>

#include "../runs13.hpp"
#include "run_rows.hpp"
#include "testfw.hpp"

using namespace runs13;

namespace {
// Locked limits.
constexpr double kLimGammaS = 5e-3;  // b_04-1: |Gamma| <= 5e-3, S wave, matched base
constexpr double kLimGammaP = 5e-3;  // b_04-2: |Gamma| <= 5e-3, P wave, matched base
constexpr double kLimRel = 1e-2;     // b_04-3: |Gamma / R_b - 1| <= 1e-2, S wave, rho_b = 3 rho

rows::Once<PulseRun> g_S([] { return run_pulse(kSMatched, 1); });
rows::Once<PulseRun> g_P([] { return run_pulse(kPMatched, 1); });
rows::Once<PulseRun> g_3([] { return run_pulse(kS3rho, 1); });
}  // namespace

TEST_NOTE("b_04-1", "(S13.7): |Gamma|, S wave, matched base") {
    rows::le("b_04-1", "|Gamma|", std::fabs(reflection(g_S.get(), 1.0).Gamma), kLimGammaS);
}

TEST_NOTE("b_04-2", "(S13.7): |Gamma|, P wave, matched base") {
    rows::le("b_04-2", "|Gamma|", std::fabs(reflection(g_P.get(), 1.0).Gamma), kLimGammaP);
}

TEST_NOTE("b_04-3", "(S13.7): |Gamma/R_b - 1|, S wave, rho_b = 3 rho") {
    const Reflection r = reflection(g_3.get(), 3.0);
    std::printf("  obs b_04-3 R_b value %.6e (expected -0.5)\n", r.Rb);
    rows::le("b_04-3", "|Gamma/R_b-1|", r.rel, kLimRel);
}

int main() { return tf::run_all(); }
