// Copied unchanged from the 1D project (read-only source), 2026-12-05.
// Source: code/tests/test_response_spectrum.cpp
// Source sha256: d45525eb2b2dfb08d1bb616041fd6ac58664c6b1ae50ca5237235c9014e79ae0
// Only this header comment was added; the content below is the original.
// Tests for docs/math/13_response_spectrum.md §6 (13-a1..13-m, 13-w1..13-w5). Run checks 13-n (Hector Mine
// outcrop), 13-o and 13-p (Case 1) are deferred. N22 (2026-12-04): 13-x3 (unit test); 13-x1, 13-x2 (run checks on the
// stored Case 1 run output/case1/, SKIPPED when those files or the client record are absent).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <stdexcept>
#include <vector>

#include "../input_motion.hpp"
#include "../newmark_const.hpp"
#include "../response_spectrum.hpp"
#include "testfw.hpp"

using namespace seis;
using tf::kPi;

namespace {
const double w = 2 * kPi, w2 = w * w;  // f = 1 Hz

std::vector<double> sampled(int Nt, double dt, double (*fn)(double)) {
    std::vector<double> a(Nt + 1);
    for (int n = 0; n <= Nt; ++n) a[n] = fn(n * dt);
    return a;
}
double step1(double) { return 1.0; }
double ramp1(double t) { return t; }
double sin1(double t) { return std::sin(2 * kPi * t); }

bool rejects(void (*fn)()) {
    try {
        fn();
    } catch (const std::invalid_argument&) {
        return true;
    }
    return false;
}
}  // namespace

TEST("13-a1") {  // step a = 1, xi = 0, 1 s ; 1e-12 relative vs closed form; hand values 1e-7
    std::vector<double> x;
    const SdofResult r = sdof_response(sampled(1000, 0.001, step1), 0.001, 1.0, 0.0, 0, &x);
    for (int n : {250, 500, 730}) {
        const double t = n * 0.001;
        tf::rel("x vs closed form", x[n], -(1.0 / w2) * (1 - std::cos(w * t)), 1e-12);
    }
    tf::rel("x(0.25) hand", x[250], -0.025330296, 1e-7);
    tf::rel("x(0.5) hand", x[500], -0.050660592, 1e-7);
    tf::rel("PSA", r.PSA, 2.0, 1e-7);
    tf::abs("t at PSA", r.t_max, 0.5, 1e-12);
}

TEST("13-a2") {  // step, xi = 0.05, 2 s ; x(0.5) 2e-6 (hand precision); PSA 1e-5 relative
    const double xi = 0.05;
    tf::rel("omega_d", w * std::sqrt(1 - xi * xi), 6.2753264, 1e-7);
    tf::rel("E", std::exp(-0.05 * kPi), 0.8546360, 1e-7);
    std::vector<double> x;
    const SdofResult r = sdof_response(sampled(2000, 0.001, step1), 0.001, 1.0, xi, 0, &x);
    tf::abs("omega^2 x(0.5)", w2 * x[500], -1.854461, 2e-6);
    tf::rel("PSA", r.PSA, 1.0 + std::exp(-xi * kPi / std::sqrt(1 - xi * xi)), 1e-5);
    tf::rel("PSA printed", r.PSA, 1.854468, 1e-5);
}

TEST("13-a3") {  // ramp a = t, xi = 0 ; 1e-12 relative vs closed form; hand values 1e-6
    std::vector<double> x;
    sdof_response(sampled(1000, 0.001, ramp1), 0.001, 1.0, 0.0, 0, &x);
    for (int n : {250, 1000}) {
        const double t = n * 0.001;
        tf::rel("x vs closed form", x[n], -(1.0 / w2) * (t - std::sin(w * t) / w), 1e-12);
    }
    tf::rel("x(0.25) hand", x[250], -0.002301132, 1e-6);
    tf::rel("x(1) hand", x[1000], -0.025330296, 1e-6);
}

TEST("13-b") {  // a = sin 2 pi t, oscillator 100 Hz, xi = 0.05, 2 s (m = 8) ; 2e-5 relative
    const SdofResult r = sdof_response(sampled(2000, 0.001, sin1), 0.001, 100.0, 0.05);
    CHECK(r.m == 8);
    const double rr = 0.01;
    const double amp = 1.0 / std::sqrt(std::pow(1 - rr * rr, 2) + std::pow(2 * 0.05 * rr, 2));
    tf::rel("amplification formula", amp, 1.0000995, 1e-7);
    tf::rel("PSA/a0", r.PSA, 1.0000995, 2e-5);
}

TEST("13-c") {  // undamped resonance, 5 s: PSA = 5 pi ; 1e-5 relative
    const SdofResult r = sdof_response(sampled(5000, 0.001, sin1), 0.001, 1.0, 0.0);
    tf::rel("PSA", r.PSA, 5 * kPi, 1e-5);
    tf::rel("PSA printed", r.PSA, 15.707963, 1e-5);
}

TEST("13-d") {  // damped resonance xi = 0.05, 40 s: PSA = 1/(2 xi) = 10 ; 2e-5 relative
    const SdofResult r = sdof_response(sampled(40000, 0.001, sin1), 0.001, 1.0, 0.05);
    tf::rel("PSA", r.PSA, 10.0, 2e-5);
}

TEST("13-e") {  // sampling invariance, record (0,1,0,-1,0), dt_r = 0.01, f = 10, xi = 0.05 ; 1e-12
    // Tolerance: 1e-12 relative to max|x| for x; for xdot the same 1e-12 relative to max|xdot|.
    const std::vector<double> rec{0.0, 1.0, 0.0, -1.0, 0.0};
    std::vector<double> xA, vA, xB, vB, xC, vC;
    sdof_response(rec, 0.01, 10.0, 0.05, 1, &xA, &vA);
    CHECK(substeps(10.0, 0.01) == 8);
    sdof_response(rec, 0.01, 10.0, 0.05, 0, &xB, &vB);
    const std::vector<double> aC = interpolate_to_grid(rec, 0.01, 0.001, 40);
    CHECK(substeps(10.0, 0.001) == 1);
    sdof_response(aC, 0.001, 10.0, 0.05, 0, &xC, &vC);
    double xm = 0.0, vm = 0.0;
    for (int i = 1; i <= 4; ++i) {
        xm = std::max(xm, std::fabs(xA[i]));
        vm = std::max(vm, std::fabs(vA[i]));
    }
    for (int i = 1; i <= 4; ++i) {
        tf::abs("x A vs B", xB[i], xA[i], 1e-12 * xm);
        tf::abs("x A vs C", xC[10 * i], xA[i], 1e-12 * xm);
        tf::abs("xdot A vs B", vB[i], vA[i], 1e-12 * vm);
        tf::abs("xdot A vs C", vC[10 * i], vA[i], 1e-12 * vm);
    }
}

TEST("13-f") {  // sub-step rule (13.7) ; exact m; theta_s 1e-6
    tf::rel("theta_s", substep_theta(), 0.0447251, 1e-6);
    // 13-f row: pi/theta_s = 70.24229 (5 decimals printed: half a unit of the last digit)
    tf::abs("pi/theta_s printed", kPi / substep_theta(), 70.24229, 5e-6);
    CHECK(substeps(100.0, 0.001) == 8);
    CHECK(substeps(25.0, 0.001) == 2);
    CHECK(substeps(14.0, 0.001) == 1);
    CHECK(substeps(10.0, 0.01) == 8);
}

TEST("13-g") {  // grid (13.9) ; count exact; 1e-12 relative
    const std::vector<double> f = spectrum_grid(200);
    CHECK(f.size() == 601);
    CHECK(f[0] == 0.1 && f[200] == 1.0 && f[400] == 10.0 && f[600] == 100.0);
    tf::rel("f1", f[1], std::pow(10.0, -1.0 + 1.0 / 200), 1e-12);
    tf::abs("f1 printed", f[1], 0.1011579, 5e-8);
    tf::rel("grid ratio", f[2] / f[1], std::pow(10.0, 0.005), 1e-12);
    const SpectraResult r = compute_spectra(std::vector<double>(3, 0.0), std::vector<double>(3, 0.0), 0.001, 0.05,
                                            0.0, 0.0, 0.0);
    CHECK(r.f.size() == 607 && r.n_grid == 601);
    // printed to 9 decimals in (13.9): half a unit in the last printed digit (convention)
    tf::abs("dln f printed", r.dlnf, 0.011512925, 5e-10);
    const std::vector<double> f400 = spectrum_grid(400);
    CHECK(f400.size() == 1201 && f400[400] == 1.0 && f400[1200] == 100.0);
}

TEST("13-h") {  // refinement (13.10), y = (0.9, 1.0, 0.95) ; 1e-6 relative
    const double rg = std::pow(10.0, 0.005), dlnf = std::log(10.0) / 200;
    const Peak p = refine_peak({2 / rg, 2.0, 2 * rg}, {0.9, 1.0, 0.95}, 0, 2, dlnf);
    CHECK(p.defined && p.k == 1 && !p.at_edge);
    tf::rel("delta", p.delta, 1.0 / 6.0, 1e-12);
    tf::rel("f_peak", p.f_peak, 2.003841, 1e-6);
    tf::rel("dln f / 6 printed", dlnf / 6, 0.0019188, 5e-5);
    CHECK(p.value == 1.0);
}

TEST("13-i") {  // edges ; exact
    // (i) y = (1,1,1): zero denominator -> delta = 0 (formula (13.10); in a band the first-index
    //     rule would put the maximum of (1,1,1) at the band edge).
    CHECK(parabolic_delta(1, 1, 1) == 0.0);
    const std::vector<double> f{1.0, 2.0, 3.0, 4.0};
    // (ii) maximum at k_a: f_peak = f_ka, flagged.
    const Peak p2 = refine_peak(f, {5.0, 1.0, 0.5, 0.2}, 0, 3, 0.1);
    CHECK(p2.defined && p2.k == 0 && p2.at_edge && p2.f_peak == 1.0);
    // (iii) y = (1,2,2): first index of the max is the middle point, delta = +1/2.
    const Peak p3 = refine_peak(f, {1.0, 2.0, 2.0}, 0, 2, 0.1);
    CHECK(p3.defined && p3.k == 1 && !p3.at_edge && p3.delta == 0.5);
    CHECK(parabolic_delta(1, 2, 2) == 0.5);
}

TEST("13-j") {  // end diagnostic (13.8): step a = 1, xi = 0, record ends at 0.25 ; 1e-9 relative
    const SdofResult r = sdof_response(sampled(250, 0.001, step1), 0.001, 1.0, 0.0);
    tf::rel("PSA", r.PSA, 1.0, 1e-9);
    tf::rel("x_end", r.x_end, -1.0 / w2, 1e-9);
    tf::rel("xdot_end", r.xd_end, -1.0 / w, 1e-9);
    tf::rel("omega^2 A_end", w2 * r.A_end, std::sqrt(2.0), 1e-9);
    tf::rel("omega^2 A_end printed", w2 * r.A_end, 1.414214, 1e-6);
    CHECK(r.end_flag);
}

TEST("13-k") {  // zero input ; exact
    const std::vector<double> z(11, 0.0);
    const SpectraResult r = compute_spectra(z, z, 0.001, 0.05, 0.0, 0.0, 0.0);
    for (size_t k = 0; k < r.f.size(); ++k) {
        CHECK(r.surf[k].Sd == 0.0 && r.surf[k].PSA == 0.0 && r.surf[k].Sa_abs == 0.0);
        CHECK(r.outc[k].Sd == 0.0 && r.outc[k].PSA == 0.0 && r.outc[k].Sa_abs == 0.0);
    }
    for (int k = 0; k < r.n_grid; ++k) CHECK(!r.rrs_defined[k]);
    CHECK(!r.peak_s.defined && !r.peak_o.defined && !r.peak_rrs.defined);
    CHECK(!r.zpa_s_ratio_defined && !r.zpa_o_ratio_defined);
}

TEST("13-l") {  // invalid inputs rejected
    CHECK(rejects([] { sdof_response({0, 1, 0}, 0.001, 1.0, -0.01); }));
    CHECK(rejects([] { sdof_response({0, 1, 0}, 0.001, 1.0, 1.0); }));
    CHECK(rejects([] { sdof_response({0, 1, 0}, 0.001, 0.0, 0.05); }));
    CHECK(rejects([] { sdof_response({0, 1, 0}, 0.001, -1.0, 0.05); }));
    CHECK(rejects([] { sdof_response({0, 1, 0}, 0.0, 1.0, 0.05); }));
    CHECK(rejects([] { sdof_response({0, std::numeric_limits<double>::quiet_NaN(), 0}, 0.001, 1.0, 0.05); }));
    CHECK(rejects([] { sdof_response({0, std::numeric_limits<double>::infinity(), 0}, 0.001, 1.0, 0.05); }));
    CHECK(rejects([] { compute_spectra({0, 1}, {0, 1}, 0.001, 1.0, 1, 1, 1); }));
}

TEST("13-m") {  // (13.3): Sa_abs >= PSA (1 - 1e-3) on 13-a2; Sa_abs = PSA exactly for xi = 0 (13-a1)
    const SdofResult r2 = sdof_response(sampled(2000, 0.001, step1), 0.001, 1.0, 0.05);
    CHECK(r2.Sa_abs >= r2.PSA * (1 - 1e-3));
    const SdofResult r1 = sdof_response(sampled(1000, 0.001, step1), 0.001, 1.0, 0.0);
    CHECK(r1.Sa_abs == r1.PSA);
}

TEST("13-w1") {  // input errors (§0, N19), each rejected (invalid argument)
    // (i) record with 0 or 1 samples
    CHECK(rejects([] { sdof_response({}, 0.001, 1.0, 0.05); }));
    CHECK(rejects([] { sdof_response({1.0}, 0.001, 1.0, 0.05); }));
    CHECK(rejects([] { compute_spectra({}, {}, 0.001, 0.05, 1, 1, 1); }));
    CHECK(rejects([] { compute_spectra({1.0}, {1.0}, 0.001, 0.05, 1, 1, 1); }));
    // (ii) surface and outcrop histories of different length
    CHECK(rejects([] { compute_spectra({0, 1, 0}, {0, 1}, 0.001, 0.05, 1, 1, 1); }));
    // (iii) xi = -0.01 or xi = 1
    CHECK(rejects([] { sdof_response({0, 1, 0}, 0.001, 1.0, -0.01); }));
    CHECK(rejects([] { sdof_response({0, 1, 0}, 0.001, 1.0, 1.0); }));
    CHECK(rejects([] { compute_spectra({0, 1}, {0, 1}, 0.001, -0.01, 1, 1, 1); }));
    CHECK(rejects([] { compute_spectra({0, 1}, {0, 1}, 0.001, 1.0, 1, 1, 1); }));
    // (iv) dt = inf or NaN
    CHECK(rejects([] { sdof_response({0, 1, 0}, std::numeric_limits<double>::infinity(), 1.0, 0.05); }));
    CHECK(rejects([] { sdof_response({0, 1, 0}, std::numeric_limits<double>::quiet_NaN(), 1.0, 0.05); }));
    CHECK(rejects([] { compute_spectra({0, 1}, {0, 1}, std::numeric_limits<double>::infinity(), 0.05, 1, 1, 1); }));
    CHECK(rejects([] { compute_spectra({0, 1}, {0, 1}, std::numeric_limits<double>::quiet_NaN(), 0.05, 1, 1, 1); }));
    // (v) f = inf
    CHECK(rejects([] { sdof_response({0, 1, 0}, 0.001, std::numeric_limits<double>::infinity(), 0.05); }));
    // (vi) m < 0
    CHECK(rejects([] { sdof_response({0, 1, 0}, 0.001, 1.0, 0.05, -1); }));
    CHECK(rejects([] { sdof_coefficients(1.0, 0.05, 0.001, -1); }));
    // (vii) ppd = 0
    CHECK(rejects([] { spectrum_grid(0); }));
    CHECK(rejects([] { compute_spectra({0, 1}, {0, 1}, 0.001, 0.05, 1, 1, 1, 0); }));
}

TEST("13-w2") {  // refine_peak with a bad band (§3.2, N19): ka < 0; kb < ka; kb >= length of y -> rejected
    CHECK(rejects([] { refine_peak({1, 2, 3}, {1, 2, 1}, -1, 2, 0.1); }));
    CHECK(rejects([] { refine_peak({1, 2, 3}, {1, 2, 1}, 2, 1, 0.1); }));
    CHECK(rejects([] { refine_peak({1, 2, 3}, {1, 2, 1}, 0, 3, 0.1); }));
}

TEST("13-w3") {  // zero outcrop, non-zero surface sin 2 pi t, 1 s, dt = 0.001 (§0, §3.3, N19) ; exact
    const std::vector<double> as = sampled(1000, 0.001, sin1), ao(1001, 0.0);
    double pga_s = 0.0;
    for (double x : as) pga_s = std::max(pga_s, std::fabs(x));
    const SpectraResult r = compute_spectra(as, ao, 0.001, 0.05, pga_s, 0.0, 0.0);
    for (int k = 0; k < r.n_grid; ++k) CHECK(!r.rrs_defined[k]);
    CHECK(!r.peak_rrs.defined);
    CHECK(!r.zpa_o_ratio_defined);
    CHECK(r.peak_s.defined);
}

TEST("13-w4") {  // zero input, ratios (§0, N19; complements 13-k): both ZPA ratios "undefined" ; exact
    const std::vector<double> z(11, 0.0);
    const SpectraResult r = compute_spectra(z, z, 0.001, 0.05, 0.0, 0.0, 0.0);
    CHECK(!r.zpa_s_ratio_defined && !r.zpa_o_ratio_defined);
}

TEST("13-w5") {  // non-finite PGA (§0 rule, N19): NaN -> undefined; +inf -> undefined; PGA 2, ZPA 2.02 -> 1.01 ; exact
    const ZpaRatio a = zpa_ratio(2.02, std::numeric_limits<double>::quiet_NaN());
    CHECK(!a.defined && !std::isnan(a.value));
    const ZpaRatio b = zpa_ratio(2.02, std::numeric_limits<double>::infinity());
    CHECK(!b.defined && !std::isnan(b.value));
    const ZpaRatio c = zpa_ratio(2.02, 2.0);
    CHECK(c.defined && c.value == 1.01);
    // the same rule inside compute_spectra (Step 9): PGA_s = NaN, PGA_grid = +inf
    const std::vector<double> as = sampled(1000, 0.001, sin1);
    const SpectraResult r = compute_spectra(as, as, 0.001, 0.05, std::numeric_limits<double>::quiet_NaN(),
                                            std::numeric_limits<double>::infinity(), 1.0);
    CHECK(!r.zpa_s_ratio_defined && !r.zpa_o_ratio_defined);
    CHECK(!std::isnan(r.zpa_s_ratio) && !std::isnan(r.zpa_o_ratio));
}

// ---- N22 (13 §3.5 addendum, approved 2026-12-04): 13-x3 unit test; 13-x1, 13-x2 run checks ----

TEST("13-x3") {  // (13.21): a_g = sin(pi t), f = 1 Hz (r = 0.5), xi = 0.05, dt = 1 ms (m = 1), 0-44 s, window
                 // [40, 44] s: (i) omega^2 max_W |x| = 1/sqrt(D) = 1.330380 (1e-5 rel); (ii) x(40) = 0.00224162 m,
                 // x(40.5) = -0.0336243 m (3.4e-7 m abs)
    const double xi = 0.05, dt = 0.001, r = 0.5;
    const int Nt = 44000;
    std::vector<double> a(Nt + 1), x;
    for (int n = 0; n <= Nt; ++n) a[n] = std::sin(kPi * n * dt);
    const SdofResult res = sdof_response(a, dt, 1.0, xi, 0, &x);
    CHECK(res.m == 1);
    const double D = (1 - r * r) * (1 - r * r) + (2 * xi * r) * (2 * xi * r);
    tf::rel("D", D, 0.565, 1e-12);
    tf::rel("sqrt D", std::sqrt(D), 0.7516648, 1e-7);
    tf::rel("1/sqrt D", 1.0 / std::sqrt(D), 1.330380, 1e-6);
    double xmax = 0.0;
    for (int n = 40000; n <= 44000; ++n) xmax = std::max(xmax, std::fabs(x[n]));
    tf::rel("(i) omega^2 max_W |x| vs 1/sqrt(D)", w2 * xmax, 1.0 / std::sqrt(D), 1e-5);
    tf::rel("(i) omega^2 max_W |x| printed", w2 * xmax, 1.330380, 1e-5);
    tf::rel("(i) max_W |x| printed", xmax, 0.03369892, 1e-5);
    tf::abs("(ii) x(40)", x[40000], 0.00224162, 3.4e-7);
    tf::abs("(ii) x(40.5)", x[40500], -0.0336243, 3.4e-7);
    tf::abs("(ii) x(40) closed form", x[40000], 2 * xi * r / (w2 * D), 3.4e-7);
    tf::abs("(ii) x(40.5) closed form", x[40500], -(1 - r * r) / (w2 * D), 3.4e-7);
    std::printf("   13-x3: omega^2 max_W|x| = %.7f (1/sqrt D = %.7f, rel dev %.2e); x(40) = %.8f, x(40.5) = %.8f m\n",
                w2 * xmax, 1.0 / std::sqrt(D), std::fabs(w2 * xmax * std::sqrt(D) - 1.0), x[40000], x[40500]);
}

namespace {
// Stored Case 1 run for 13-x1 / 13-x2 (13 §3.5, N22). These are run checks: without the stored files they are
// SKIPPED (as 10-g without the client record; 13 §3.5 "skipped without output"). Paths relative to the project root.
const char* kHist = "output/case1/aux/history.csv";
const char* kSpecSurf = "output/case1/data/spectrum_surface.csv";
const char* kRec = "input/client/HEC000_RSN1787_acceleration.csv";

bool exists(const char* p) { return static_cast<bool>(std::ifstream(p)); }
std::vector<std::string> split_commas(const std::string& s) {
    std::vector<std::string> v;
    std::string c;
    std::istringstream in(s);
    while (std::getline(in, c, ',')) v.push_back(c);
    return v;
}
struct StoredRun {
    double dt = 0.0;
    std::vector<double> a_s;            // a0_mps2 of history.csv (m/s^2)
    std::vector<double> f_st, sa_st;    // data/spectrum_surface.csv
    double pga_s = 0.0;                 // max |a_s| over the stored samples (12)
};
// Steps 1 and 4 of 13-x1 (file checks); skips if a stored file or the record is absent.
StoredRun load_stored_run() {
    for (const char* p : {kHist, kSpecSurf, kRec})
        if (!exists(p)) tf::skip(std::string("run check, needs a stored Case 1 run: ") + p + " absent");
    StoredRun s;
    // dt and N_t: the run values; dt by (11.8) from the record step, as run_case (fmax 25 Hz, eps_t 0.0025)
    const RecordFile rf = read_record_csv(kRec);
    s.dt = time_step_rule(25.0, record_time_step(rf.t), 0.0025).dt;
    std::ifstream in(kHist);
    std::string line;
    std::getline(in, line);
    const std::vector<std::string> h = split_commas(line);
    int ct = -1, ca = -1;
    for (size_t i = 0; i < h.size(); ++i) {
        if (h[i] == "t_s") ct = static_cast<int>(i);
        if (h[i] == "a0_mps2") ca = static_cast<int>(i);
    }
    CHECK(ct >= 0 && ca >= 0);  // a_s stored in m/s^2 (no conversion needed)
    double tdev = 0.0;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        const std::vector<std::string> v = split_commas(line);
        CHECK(v.size() == h.size());
        const double t = std::stod(v[ct]);
        tdev = std::max(tdev, std::fabs(t - static_cast<double>(s.a_s.size()) * s.dt));
        s.a_s.push_back(std::stod(v[ca]));
        s.pga_s = std::max(s.pga_s, std::fabs(s.a_s.back()));
    }
    tf::abs("step 1: max |t_n - n dt| (s)", tdev, 0.0, 1e-9);
    std::ifstream sp(kSpecSurf);
    std::getline(sp, line);
    CHECK(line == "f_Hz,SA_g");
    while (std::getline(sp, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        const std::vector<std::string> v = split_commas(line);
        CHECK(v.size() == 2);
        s.f_st.push_back(std::stod(v[0]));
        s.sa_st.push_back(std::stod(v[1]));
    }
    CHECK(s.f_st.size() == 601);  // step 4
    return s;
}
}  // namespace

TEST("13-x1") {  // run check (N22): 5 % recompute of SA_s on grid (13.9) from aux/history.csv vs data/spectrum_surface.csv;
                 // 601 rows; max_k e_k <= 1e-9 relative (user decision 2026-12-04; a failure is reported, never widened)
    const StoredRun s = load_stored_run();
    const std::vector<double> f = spectrum_grid(200);  // step 2, (13.9)
    CHECK(f.size() == 601);
    double emax = 0.0, femax = 0.0, fdev = 0.0;
    int npos = 0;
    for (size_t k = 0; k < f.size(); ++k) {
        fdev = std::max(fdev, std::fabs(f[k] / s.f_st[k] - 1.0));  // step 4
        const double sa = sdof_response(s.a_s, s.dt, f[k], 0.05).PSA / kG0;  // steps 2-3, m by (13.7)
        CHECK(s.sa_st[k] != 0.0);  // e_k undefined otherwise
        const double e = std::fabs(sa - s.sa_st[k]) / s.sa_st[k];  // step 5
        if (e > 0.0) ++npos;
        if (e > emax) emax = e, femax = f[k];
    }
    std::printf("   13-x1: dt = %.6g s, N_t = %zu, max e_k = %.3e at f = %.6g Hz, rows with e_k > 0: %d of 601, "
                "max |f_rec/f_stored - 1| = %.2e\n",
                s.dt, s.a_s.size() - 1, emax, femax, npos, fdev);
    tf::abs("step 4: max |f_rec/f_stored - 1|", fdev, 0.0, 1e-11);
    tf::abs("step 5: max_k e_k", emax, 0.0, 1e-9);
}

TEST("13-x2") {  // run check (N22), information check, defined after results were seen: 1 - 1e-3 <= ZPA_100,s / PGA_s
                 // <= |H(0.25, xi)| for xi = 0.02, 0.05, 0.10 (recompute) and the stored 5 % spectrum; plateau
                 // (mean SA over k = 521..600, 40.27-100 Hz) and its ratio to PGA_s printed as information
    // xi = 0.10 printed limit corrected 1.065154 -> 1.0651529 (user decision 2026-12-04, item 3: only the printed
    // bound changes; band and tolerance unchanged).
    const double up_printed[3] = {1.066606, 1.066288, 1.0651529}, xis[3] = {0.02, 0.05, 0.10};
    // The band uses the formula value |H(r = 0.25, xi)| of (13.11); the printed limits of 13 §6 are compared with it
    // (1e-6 relative, i.e. the 7 printed digits) and a mismatch is reported at the end, after the band check.
    double up[3];
    std::string printed_err;
    for (int i = 0; i < 3; ++i) {
        up[i] = 1.0 / std::sqrt(0.87890625 + std::pow(2 * xis[i] * 0.25, 2));
        const double e = std::fabs(up[i] / up_printed[i] - 1.0);
        if (!(e <= 1e-6))
            printed_err += tf::fmt("printed upper limit for xi = %.2f: formula %.9f, printed %.6f, rel err %.2e > 1e-6; ",
                                   xis[i], up[i], up_printed[i], e);
    }
    StoredRun s;
    try {
        s = load_stored_run();
    } catch (const tf::Skip& sk) {
        if (!printed_err.empty()) throw tf::Failure(printed_err + "(band check skipped: " + sk.what() + ")");
        throw;
    }
    const std::vector<double> f = spectrum_grid(200);
    tf::rel("f_521", f[521], 40.27, 1e-3);
    CHECK(f[520] < 40.0 && f[521] >= 40.0 && f[600] == 100.0);
    bool ok = true;
    for (int i = 0; i < 3; ++i) {
        double pl = 0.0, zpa = 0.0;
        for (int k = 521; k <= 600; ++k) {
            const double psa = sdof_response(s.a_s, s.dt, f[k], xis[i]).PSA;
            pl += psa / kG0;
            if (k == 600) zpa = psa;
        }
        pl /= 80.0;
        const double q = zpa / s.pga_s;
        const bool in = q >= 1.0 - 1e-3 && q <= up[i];
        ok = ok && in;
        std::printf("   13-x2: xi = %.2f: ZPA_100,s / PGA_s = %.8f, band [0.999, %.6f] %s; plateau 40-100 Hz = %.6f g, "
                    "plateau / PGA_s = %.6f (information)\n",
                    xis[i], q, up[i], in ? "inside" : "OUTSIDE", pl, pl * kG0 / s.pga_s);
    }
    const double q_st = s.sa_st[600] * kG0 / s.pga_s;  // stored 5 % spectrum
    const bool in_st = q_st >= 1.0 - 1e-3 && q_st <= up[1];
    ok = ok && in_st;
    std::printf("   13-x2: stored 5 %%: ZPA_100,s / PGA_s = %.8f, band [0.999, %.6f] %s; PGA_s = %.7f m/s^2\n", q_st,
                up[1], in_st ? "inside" : "OUTSIDE", s.pga_s);
    if (!printed_err.empty()) throw tf::Failure(printed_err + (ok ? "band check: all inside" : "band check: OUTSIDE"));
    CHECK(ok);
}

int main() { return tf::run_all(); }
