// Copied unchanged from the 1D project (read-only source), 2026-12-05.
// Source: code/tests/test_input_motion.cpp
// Source sha256: 70b420689af7bbac3937ed1427d3ade2f247a977e47fe5a0db641e5c3366c08e
// Stage 12 partial copy (docs/math/12_input_postprocessing.md, Part A, A2 step 8; 2026-12-10): lines 1-182 and 482 of
// the earlier copy are kept, test bodies verbatim; include path edited, the includes of base.hpp and spectrum_partb.hpp
// removed. Not carried (decision D2, 1D-only modules and file layout): 10-p, 10-p2, 10-q, 10-r.
// Module input_motion: hand-check tests of docs/math/10_input_motion.md §5.
// 10-g reads the client record in place from input/client/ (run from the project root).
#include "../input_motion.hpp"
#include "testfw.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <vector>

using namespace seis;

namespace {
const double pi = tf::kPi;
const char* kRecord = "input/client/HEC000_RSN1787_acceleration.csv";

std::vector<double> record_of(int Nr, double (*fa)(double), double dt_r) {
    std::vector<double> a(Nr);
    for (int i = 0; i < Nr; ++i) a[i] = fa(i * dt_r);
    return a;
}
}  // namespace

TEST("10-a") {  // constant a0 = 2, dt_r = 0.01, dt = 0.001, 1 s: v_n = a0 t_n (v(1)=2), d_n = a0 t_n^2/2 (d(1)=1) ; 1e-12 rel
    const std::vector<double> a = record_of(101, [](double) { return 2.0; }, 0.01);
    const InputMotion m = process_input_motion(a, 0.01, 0.001);
    CHECK(m.Nt == 1000);
    for (int n = 1; n <= m.Nt; ++n) {
        const double t = n * 0.001;
        tf::rel("v_n", m.v[n], 2.0 * t, 1e-12);
        tf::rel("d_n", m.d[n], 2.0 * t * t / 2.0, 1e-12);
    }
    tf::rel("v(1)", m.v[1000], 2.0, 1e-12);
    tf::rel("d(1)", m.d[1000], 1.0, 1e-12);
}

TEST("10-b") {  // linear a = 3 t: v_n = 3 t_n^2/2 exactly (v(1) = 1.5) ; 1e-12 relative
    const std::vector<double> a = record_of(101, [](double t) { return 3.0 * t; }, 0.01);
    const InputMotion m = process_input_motion(a, 0.01, 0.001);
    for (int n = 1; n <= m.Nt; ++n) {
        const double t = n * 0.001;
        tf::rel("v_n", m.v[n], 3.0 * t * t / 2.0, 1e-12);
    }
    tf::rel("v(1)", m.v[1000], 1.5, 1e-12);
}

TEST("10-c") {  // midpoint: a_i = 1, a_{i+1} = 3, R = 10, n = iR + 5 -> a_n = 2 ; exact
    const std::vector<double> a = {0.0, 1.0, 3.0, 0.0};  // i = 1
    const std::vector<double> an = interpolate_to_grid(a, 0.01, 0.001, analysis_steps(4, 0.01, 0.001));
    CHECK(an[1 * 10 + 5] == 2.0);
}

TEST("10-d") {  // scale s = 0.5 on a record with peak 0.2 g: PGA = 0.1 g = 0.980665 m/s^2 ; 1e-12 relative
    const std::vector<double> a = record_to_si({0.0, -0.05, 0.2, -0.1}, 0.5);
    tf::rel("PGA", peak_abs(a), 0.980665, 1e-12);
    tf::rel("PGA = 0.1 g", peak_abs(a), 0.1 * kG0, 1e-12);
}

TEST("10-e") {  // a_rec = cos(2 pi 25 t_i), dt_r = 0.01: 25 Hz Fourier amplitude of the interpolated
    // signal = 8/pi^2 = 0.8105695 = sinc^2(0.25) ; 1e-6
    const double dt_r = 0.01, dt = 1e-5;
    const int Nr = 101;  // 1 s = 25 periods
    std::vector<double> a(Nr);
    for (int i = 0; i < Nr; ++i) a[i] = std::cos(2 * pi * 25 * i * dt_r);
    const int Nt = analysis_steps(Nr, dt_r, dt);
    const std::vector<double> an = interpolate_to_grid(a, dt_r, dt, Nt);
    // amplitude = (2/T) int_0^T a(t) cos(2 pi 25 t) dt, trapezoid on the fine grid
    double s = 0.0;
    for (int n = 0; n <= Nt; ++n) {
        const double w = (n == 0 || n == Nt) ? 0.5 : 1.0;
        s += w * an[n] * std::cos(2 * pi * 25 * n * dt);
    }
    const double amp = 2.0 / (Nt * dt) * s * dt;
    tf::abs("amplitude", amp, 0.8105695, 1e-6);
    tf::abs("8/pi^2", 8.0 / (pi * pi), 0.8105695, 1e-6);
    tf::abs("sinc^2(0.25)", linear_interp_gain(25.0, dt_r), 0.8105695, 1e-6);
    // (10.2) values, printed to 4 digits / 3 significant digits
    tf::abs("gain 5 Hz", linear_interp_gain(5.0, dt_r), 0.9918, 5e-5);
    tf::abs("gain 10 Hz", linear_interp_gain(10.0, dt_r), 0.9675, 5e-5);
    tf::abs("gain 95 Hz", linear_interp_gain(95.0, dt_r), 0.00275, 5e-6);
}

TEST("10-f") {  // baseline options on constant a = 1e-3, T = 45.3 s ; 1e-9
    // (a): v_end = 0.0453, d_end = 1.026045; (b): a = 0, v = 0; (c) degree 1 on v: a = 0.
    const double dt_r = 0.01, dt = 0.001;
    const std::vector<double> a(4531, 1e-3);
    const InputMotion m = process_input_motion(a, dt_r, dt);  // option (a): none
    CHECK(m.baseline == "none (as supplied)");
    tf::abs("v_end", m.v.back(), 0.0453, 1e-9);
    tf::abs("d_end", m.d_end, 1.026045, 1e-9);
    const std::vector<double> ab = baseline_mean_removal(a);  // option (b)
    std::vector<double> vb, db;
    integrate_trapezoid(ab, dt_r, vb, db);
    for (size_t i = 0; i < ab.size(); ++i) {
        tf::abs("(b) a", ab[i], 0.0, 1e-9);
        tf::abs("(b) v", vb[i], 0.0, 1e-9);
    }
    const std::vector<double> ac = baseline_polynomial(a, dt_r, 1);  // option (c), degree 1, fit target v
    for (double x : ac) tf::abs("(c) a", x, 0.0, 1e-9);
}

TEST("10-g") {  // project data (V7): N_r = 4531, dt_r = 0.01 s, PGA = 0.26558 g = 2.60445 m/s^2 (6 significant digits)
    // 10 §5 10-g (N19): without the client record the test is SKIPPED, not failed.
    if (!std::ifstream(kRecord)) tf::skip("no client record");
    const RecordFile r = read_record_csv(kRecord);
    CHECK(r.a_g.size() == 4531);
    const double dt_r = record_time_step(r.t);
    tf::abs("dt_r", dt_r, 0.01, 1e-15);
    const std::vector<double> a = record_to_si(r.a_g, 1.0);
    const double pga = peak_abs(a);
    tf::abs("PGA [m/s^2], 6 significant digits", pga, 2.60445, 5e-6);
    tf::abs("PGA [g], 5 significant digits", pga / kG0, 0.26558, 5e-6);
    const InputMotion m = process_input_motion(a, dt_r, 0.001);  // runs the Step 6 self-check
    CHECK(m.Nt == 45300 && m.pga_grid == m.pga_rec);
}

TEST("10-h") {  // grid dt_r = 0.01, dt = 0.001, N_r = 4531: R = 10; N_t = 45300; sample 4530 at n = 45300 (t = 45.3);
    // last sample: i = min(4530, 4529) = 4529, w = 1, a_45300 = a_4530 exactly; no index outside 0..N_r-1 ; exact
    const int Nr = 4531;
    const double dt_r = 0.01, dt = 0.001;
    CHECK(std::round(dt_r / dt) == 10.0 && std::fabs(dt_r / dt - 10.0) <= 1e-9);
    const int Nt = analysis_steps(Nr, dt_r, dt);
    CHECK(Nt == 45300);
    tf::abs("t_Nt", Nt * dt, 45.3, 1e-12);
    const GridIndex g = grid_index(45300, dt_r, dt, Nr);
    CHECK(g.i == 4529 && g.w == 1.0);
    std::vector<double> a(Nr);
    for (int i = 0; i < Nr; ++i) a[i] = std::sin(0.37 * i) + 0.001 * i;  // deterministic, all distinct
    const std::vector<double> an = interpolate_to_grid(a, dt_r, dt, Nt);
    CHECK(an.size() == 45301);
    CHECK(an[45300] == a[4530]);
    for (int n = 0; n <= Nt; ++n) {
        const GridIndex gi = grid_index(n, dt_r, dt, Nr);
        CHECK(gi.i >= 0 && gi.i + 1 <= Nr - 1 && gi.w >= 0.0 && gi.w <= 1.0);
    }
    for (int i = 0; i < Nr; ++i) CHECK(an[i * 10] == a[i]);  // every record sample is a grid sample
}

TEST("10-i") {  // non-integer ratio, dt_r = 0.01, dt = 0.003, a_i = i: t_1 -> 0.3; t_4 -> 1.2 ; 1e-12
    std::vector<double> a(10);
    for (int i = 0; i < 10; ++i) a[i] = i;
    const std::vector<double> an = interpolate_to_grid(a, 0.01, 0.003, analysis_steps(10, 0.01, 0.003));
    tf::rel("a(t1)", an[1], 0.3, 1e-12);
    tf::rel("a(t4)", an[4], 1.2, 1e-12);
}

TEST("10-j") {  // a_rec = (0,1,0), dt_r = 0.01, dt = 0.003 (N_t = 6): 0, 0.3, 0.6, 0.9, 0.8, 0.5, 0.2;
    // PGA_grid = 0.9 < PGA_rec = 1 ; 1e-12
    const std::vector<double> a = {0.0, 1.0, 0.0};
    const InputMotion m = process_input_motion(a, 0.01, 0.003);
    CHECK(m.Nt == 6);
    const double want[7] = {0.0, 0.3, 0.6, 0.9, 0.8, 0.5, 0.2};
    tf::abs("a_0", m.a[0], 0.0, 1e-12);
    for (int n = 1; n <= 6; ++n) tf::rel("a_n", m.a[n], want[n], 1e-12);
    tf::rel("PGA_grid", m.pga_grid, 0.9, 1e-12);
    tf::rel("PGA_rec", m.pga_rec, 1.0, 1e-12);
    CHECK(m.pga_grid < m.pga_rec);
}

TEST("10-k") {  // a_i = 0.3, a_{i+1} = 2.1, dt_r = 0.01: e_v,max = 1.8*0.01/8 = 0.00225 m/s ; 1e-12 relative
    tf::rel("e_v,max", velocity_interp_error_bound(0.3, 2.1, 0.01), 0.00225, 1e-12);
}

TEST_NOTE("10-s2.1", "validation of 10 §2.1 and the CSV splitter") {
    bool t1 = false, t2 = false, t3 = false;
    try { record_to_si({0.1}, 1.0); } catch (const std::invalid_argument&) { t1 = true; }
    try { record_to_si({0.1, std::nan("")}, 1.0); } catch (const std::invalid_argument&) { t2 = true; }
    try { record_time_step({0.0, 0.01, 0.021}); } catch (const std::invalid_argument&) { t3 = true; }
    CHECK(t1 && t2 && t3);
    const std::vector<std::string> f = split_csv_line("a,\"b, c\",\"d\"\"e\",3\r");
    CHECK(f.size() == 4 && f[1] == "b, c" && f[2] == "d\"e" && f[3] == "3");
}

int main() { return tf::run_all(); }
