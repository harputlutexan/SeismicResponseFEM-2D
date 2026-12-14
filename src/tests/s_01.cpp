// Test s_01 (stage 13): baseline profile, tied 2D column against the stored 1D run, rows 1-3.
// CONFIDENTIAL: names the project record and client files; its output is client-derived (S13 A4). No record or site value
// is written here: the inputs come from input/parameters.csv.
// Source of the rows: docs/math/13_system_verification.md, Part A: (S13.2) r_a, (S13.3) r_S, (S13.4) r_gamma, A2 step 3,
// A3. Limits: docs/plan/acceptance_criteria.md, section "s_01 and s_02" (LOCKED, user, 2026-12-11), copied unchanged.
// Run from the project root. A missing file or a failed reference check is a FAIL naming the file, never a skip.
#include <vector>

#include "../runs13.hpp"
#include "run_rows.hpp"
#include "testfw.hpp"

using namespace runs13;

namespace {
constexpr const char* kRecordFile = "input/client/HEC000_RSN1787_acceleration.csv";  // project record (outcrop motion)
constexpr const char* kHistoryFile = "input/client/baseline_history.csv";                          // stored 1D surface history

// Locked limits.
constexpr double kLimRa = 1e-9;      // s_01-1: r_a <= 1e-9
constexpr double kLimRS = 1e-9;      // s_01-2: r_S <= 1e-9
constexpr double kLimRgamma = 1e-8;  // s_01-3: r_gamma <= 1e-8

rows::Once<SiteResult> g_run([] {
    const Parameters p = read_parameters(kParametersPath);
    return run_site(site_model(p, false), load_record(kRecordFile));
});
}  // namespace

TEST_NOTE("s_01-1", "(S13.2): r_a, surface acceleration history") {
    const SiteResult& r = g_run.get();
    const std::vector<double> ref = read_history_reference(kHistoryFile, r.dt, r.Nt);
    rows::le("s_01-1", "r_a", metric_ra(r.a_s, ref), kLimRa);
}

TEST_NOTE("s_01-2", "(S13.3): r_S, surface spectrum on the 601 grid frequencies") {
    const SiteResult& r = g_run.get();
    const std::vector<double> ref = read_spectrum_reference(kBaselineSpectrum, r.f);  // grid and row count checked first
    rows::le("s_01-2", "r_S", metric_rS(r.S, ref), kLimRS);
}

TEST_NOTE("s_01-3", "(S13.4): r_gamma, layer peak strains") {
    const SiteResult& r = g_run.get();
    const std::vector<double> ref = read_layer_reference(kBaselineLayers, r.gamma_layer.size());
    rows::le("s_01-3", "r_gamma", metric_rgamma(r.gamma_layer, ref), kLimRgamma);
}

int main() { return tf::run_all(); }
