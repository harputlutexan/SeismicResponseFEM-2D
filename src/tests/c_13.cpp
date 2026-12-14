// Test c_13 (stage 13): rows 1-7: R1 and R2 guards of ColumnPeaks (S13.1), rigid-flag runs, the gate-check rule of the
// Makefile, the output-path helper (R5).
// Source of all values and limits: docs/math/13_system_verification.md, Part A, A3 (meshes C, U of stage 8, tied).
// Synthetic values, not project inputs. Limit: relative 1e-12 for AF. Quoted text of A3 is the start of the message.
// Run from the project root: c_13-5 and c_13-6 call `make gate-check` on invented GATE and LOG files that are written to
// output/build/c13_<case>.gate, .log and .out; nothing of those runs reaches this program's output except the obs lines.
#include <sys/wait.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../assembly.hpp"
#include "../boundary.hpp"
#include "../input_motion.hpp"
#include "../mesh.hpp"
#include "../newmark2d.hpp"
#include "../runs13.hpp"
#include "../site2d.hpp"
#include "../skyline.hpp"
#include "run_rows.hpp"
#include "testfw.hpp"

using namespace seis2d;

namespace {
const char* g_row = "";
int g_soft_failed = 0;

template <class F>
void soft(F f) {
    try {
        f();
    } catch (const tf::Failure& e) {
        ++g_soft_failed;
        std::printf("  obs %s sub-case FAILED: %s\n", g_row, e.what());
    } catch (const std::exception& e) {
        ++g_soft_failed;
        std::printf("  obs %s sub-case FAILED: unexpected exception: %s\n", g_row, e.what());
    }
}
void soft_finish() {
    if (g_soft_failed > 0) {
        const int n = g_soft_failed;
        g_soft_failed = 0;
        throw tf::Failure(std::to_string(n) + " sub-case(s) not met (see obs lines above)");
    }
}
void begin(const char* row) {
    g_row = row;
    g_soft_failed = 0;
}
void orel(const std::string& what, double got, double want, double tol) {
    std::printf("  obs %s %s observed %.15g expected %.15g limit %.3g rel (err %.3g)\n", g_row, what.c_str(), got, want, tol,
                std::fabs(got - want) / std::fabs(want));
    tf::rel(what.c_str(), got, want, tol);
}
void ocheck(const std::string& what, bool ok, const char* limit) {
    std::printf("  obs %s %s observed %s limit %s\n", g_row, what.c_str(), ok ? "true" : "false", limit);
    if (!ok) throw tf::Failure(what + ": condition not met (" + limit + ")");
}
void oint(const std::string& what, long long got, long long want) {
    std::printf("  obs %s %s observed %lld expected %lld limit exact\n", g_row, what.c_str(), got, want);
    if (got != want)
        throw tf::Failure(what + ": got " + std::to_string(got) + " want " + std::to_string(want) + " (exact)");
}
// Sub-case: f must throw an E whose message begins with prefix.
template <class E, class F>
void throws_as(const std::string& what, const std::string& prefix, F f) {
    soft([&] {
        std::string msg;
        bool thrown = false;
        try {
            f();
        } catch (const E& ex) {
            thrown = true;
            msg = ex.what();
        }
        std::printf("  obs %s %s message \"%s\"\n", g_row, what.c_str(), msg.c_str());
        ocheck(what + " throws, message begins \"" + prefix + "\"", thrown && msg.rfind(prefix, 0) == 0, "exact");
    });
}
template <class F>
void bad_arg(const std::string& what, const std::string& prefix, F f) {
    throws_as<std::invalid_argument>(what, prefix, f);
}
// Sub-case: f must not throw.
template <class F>
void constructs(const std::string& what, F f) {
    soft([&] {
        std::string msg;
        bool thrown = false;
        try {
            f();
        } catch (const std::exception& ex) {
            thrown = true;
            msg = ex.what();
        }
        if (thrown) std::printf("  obs %s %s unexpected message \"%s\"\n", g_row, what.c_str(), msg.c_str());
        ocheck(what + " constructs", !thrown, "no exception");
    });
}

MeshSettings settings(double f_max, int n_lambda, double b, int nx0, double a_max) {
    MeshSettings s{};
    s.f_max = f_max;
    s.n_lambda = n_lambda;
    s.s = 1;
    s.b = b;
    s.nx0 = nx0;
    s.a_max = a_max;
    return s;
}
std::vector<SoilLayer> layersP() { return {{1.0, 36.0, 36.0, 0.3}, {1.0, 144.0, 576.0, 0.25}}; }
Mesh meshC() { return build_mesh(layersP(), settings(1.0, 1, 2.0, 1, 5.0)); }
Mesh meshU() { return build_mesh({layersP()[0]}, settings(1.0, 1, 1.0, 1, 5.0)); }

Skyline zero_like(Skyline A) {
    for (double& x : A.val) x = 0.0;
    return A;
}
// The system of c_11-5 and c_12-3: U tied rigid, C_R = 0, c_b = 0, g_d = -m_d (S8.9).
NewmarkSystem system_rigid_U() {
    const Mesh m = meshU();
    const EquationMap map = build_equation_map(m, true, true);
    const Assembly A = assemble(m, map);
    const auto md = rigid_base_load(A, map);
    const std::vector<double> z(A.M.first.size(), 0.0);
    NewmarkSystem s{A.M, A.K, zero_like(A.M), z, z, z};
    for (std::size_t I = 0; I < z.size(); ++I) {
        s.g0.at(I) = -md[0].at(I);
        s.g1.at(I) = -md[1].at(I);
    }
    return s;
}

const std::vector<seis::RayleighCoef> kZero2 = {{0.0, 0.0}, {0.0, 0.0}};
const std::vector<seis::RayleighCoef> kZero1 = {{0.0, 0.0}};

// ---- gate-check runs (c_13-5, c_13-6) ----
struct GateRun {
    int exit_code = -1;
    std::string out;
};
void write_text(const std::string& path, const std::string& text) {
    std::ofstream f(path, std::ios::binary);
    f << text;
    f.close();
    if (!f) throw tf::Failure("cannot write " + path);
}
// Writes output/build/c13_<tag>.gate and .log, runs `make gate-check N=<n> GATE=.. LOG=..` with stdout and stderr in
// output/build/c13_<tag>.out, and returns the exit code and that file. The GATE and LOG are asserted to differ from the
// real ones, so the nested run can never read or write the stage gate or the stage log.
GateRun run_gate(const std::string& tag, const std::string& gate_text, const std::string& log_text, int n = 13) {
    const std::string base = "output/build/c13_" + tag;
    const std::string gate = base + ".gate", log = base + ".log", out = base + ".out";
    ocheck(tag + ": GATE differs from src/tests/stage_gate.txt", gate != "src/tests/stage_gate.txt", "exact");
    ocheck(tag + ": LOG differs from output/build/test_log.txt", log != "output/build/test_log.txt", "exact");
    write_text(gate, gate_text);
    write_text(log, log_text);
    // The parent make (when run by make stage) exports MAKEFLAGS; the nested run starts clean.
    const std::string cmd = "env -u MAKEFLAGS -u MFLAGS -u MAKELEVEL make --no-print-directory gate-check N=" +
                            std::to_string(n) + " GATE=" + gate + " LOG=" + log + " > " + out + " 2>&1";
    const int status = std::system(cmd.c_str());
    GateRun r;
    r.exit_code = WIFEXITED(status) ? WEXITSTATUS(status) : -1;
    std::ifstream in(out, std::ios::binary);
    std::ostringstream ss;
    ss << in.rdbuf();
    r.out = ss.str();
    return r;
}
bool has(const std::string& s, const std::string& part) { return s.find(part) != std::string::npos; }
void expect_exit(const std::string& what, const GateRun& r, int want) {
    std::printf("  obs %s %s exit code %d expected %d limit exact\n", g_row, what.c_str(), r.exit_code, want);
    if (r.exit_code != want) throw tf::Failure(what + ": exit code " + std::to_string(r.exit_code) + ", expected " +
                                               std::to_string(want));
}
void expect_text(const std::string& what, const GateRun& r, const std::string& part) {
    const bool ok = has(r.out, part);
    std::printf("  obs %s %s output contains \"%s\": %s\n", g_row, what.c_str(), part.c_str(), ok ? "true" : "false");
    if (!ok) throw tf::Failure(what + ": output does not contain \"" + part + "\"");
}
// ---- 13 A2 step 3: NaN and Inf give FAIL (c_13-4) ----
// Sub-case: f must throw (run_all turns any exception of a row into a FAIL line).
template <class F>
void fails(const std::string& what, F f) {
    soft([&] {
        bool thrown = false;
        try {
            f();
        } catch (const std::exception&) {
            thrown = true;
        }
        if (!thrown) ocheck(what + " gives FAIL", false, "an exception");
    });
}

// A pulse with finite, nonzero samples in both windows of (S13.7) (invented; only finiteness is tested).
runs13::PulseRun small_pulse() {
    runs13::PulseRun p;
    p.T = 1.0;
    p.Z = 1.0;
    p.c_b = 3.0;
    p.t = {1.25, 3.25, 4.0};
    p.vout = {1.0, 0.5, 0.25};
    p.u0dot = {2.0, -1.0, 0.5};
    return p;
}

void non_finite_fails() {
    using namespace runs13;
    const std::vector<double> ok = {1.0, 2.0};
    soft([&] {  // the same inputs with finite values do not throw
        metric_ra(ok, ok);
        metric_rS(ok, ok);
        metric_rgamma(ok, ok);
        const PulseRun p = small_pulse();
        delay_error(p);
        amplitude_ratio(p);
        reflection(p, 3.0);
        observed_rate(2.0, 1.0);
        rows::le(g_row, "finite", 1.0, 2.0);
        rows::ge(g_row, "finite", 2.0, 1.0);
    });
    const std::string ref = "output/build/c13_ref.csv";
    const double inf = std::numeric_limits<double>::infinity();
    for (const double x : {std::numeric_limits<double>::quiet_NaN(), inf, -inf}) {
        const std::string t = std::to_string(x) + ": ";
        const std::vector<double> bad = {1.0, x};  // not first: std::max would swallow it
        fails(t + "r_a, 2D", [&] { metric_ra(bad, ok); });
        fails(t + "r_a, reference", [&] { metric_ra(ok, bad); });
        fails(t + "r_S, 2D", [&] { metric_rS(bad, ok); });
        fails(t + "r_S, reference", [&] { metric_rS(ok, bad); });
        fails(t + "r_gamma, 2D", [&] { metric_rgamma(bad, ok); });
        fails(t + "r_gamma, reference", [&] { metric_rgamma(ok, bad); });
        fails(t + "centroid, t", [&] { centroid(bad, ok); });
        fails(t + "centroid, y", [&] { centroid(ok, bad); });
        for (int which = 0; which < 3; ++which) {
            PulseRun p = small_pulse();
            if (which == 0) p.u0dot[2] = x;
            if (which == 1) p.vout[2] = x;
            if (which == 2) p.T = x;
            const std::string w = t + (which == 0 ? "u0dot" : which == 1 ? "vout" : "T") + ", ";
            fails(w + "e_s", [&] { delay_error(p); });
            if (which < 2) fails(w + "q", [&] { amplitude_ratio(p); });
            if (which != 1) fails(w + "Gamma", [&] { reflection(p, 3.0); });
        }
        fails(t + "rate, coarse", [&] { observed_rate(x, 1.0); });
        fails(t + "rate, fine", [&] { observed_rate(1.0, x); });
        fails(t + "value <= limit", [&] { rows::le(g_row, "value", x, 1.0); });
        fails(t + "value >= limit", [&] { rows::ge(g_row, "value", x, 1.0); });
        fails(t + "2D frequency", [&] {
            write_text(ref, "f_Hz,SA_g\n1,1\n2,1\n");
            read_spectrum_reference(ref, {1.0, x});
        });
        const std::string token = std::to_string(x);  // "nan", "inf", "-inf"
        fails(t + "reference SA", [&] {
            write_text(ref, "f_Hz,SA_g\n1,1\n2," + token + "\n");
            read_spectrum_reference(ref, ok);
        });
        fails(t + "reference history", [&] {
            write_text(ref, "t_s,a0_mps2\n0,1\n1," + token + "\n");
            read_history_reference(ref, 1.0, 1);
        });
        fails(t + "reference strain", [&] {
            write_text(ref, "gamma_max\n1\n" + token + "\n");
            read_layer_reference(ref, 2);
        });
        const Mesh m = meshU();  // peaks: a NaN must not be skipped by the running maximum
        const EquationMap map = build_equation_map(m, true, true);
        const std::size_t n = static_cast<std::size_t>(map.n_eq);
        fails(t + "state in ColumnPeaks", [&] {
            ColumnPeaks p(m, map, kZero1, true, 0);
            std::vector<double> u(n, 0.0);
            u.back() = x;
            p.record(u, std::vector<double>(n, 0.0), std::vector<double>(n, 0.0), {0.0, 0.0, 0.0});
        });
    }
    // Zero denominators and a zero error (rate +Inf would pass ">= limit").
    const std::vector<double> zero = {0.0, 0.0};
    fails("r_a, zero reference", [&] { metric_ra(zero, zero); });
    fails("r_S, zero reference", [&] { metric_rS(zero, zero); });
    fails("r_gamma, zero reference", [&] { metric_rgamma(zero, zero); });
    fails("centroid, zero series", [&] { centroid(ok, zero); });
    fails("rate, fine error 0", [&] { observed_rate(1.0, 0.0); });
    fails("rate, coarse error 0", [&] { observed_rate(0.0, 1.0); });
    fails("rate, 0 / 0", [&] { observed_rate(0.0, 0.0); });
}
}  // namespace

TEST_NOTE("c_13-1", "R1: ColumnPeaks checks the mesh and the equation map") {
    begin("c_13-1");
    const Mesh m = meshC();
    const EquationMap map = build_equation_map(m, true, true);
    soft([&] { oint("n_eq", map.n_eq, 4); });
    constructs("(a) as is", [&] { ColumnPeaks p(m, map, kZero2, true, 0); });
    bad_arg("(b) element_layer[1] = 99", "element 1:", [&] {
        Mesh mb = m;
        mb.element_layer.at(1) = 99;
        ColumnPeaks p(mb, map, kZero2, true, 0);
    });
    bad_arg("(c) map cut to 10 entries", "", [&] {
        EquationMap mc = map;
        mc.eq.resize(10);
        ColumnPeaks p(m, mc, kZero2, true, 0);
    });
    bad_arg("(d) eq[3] = n_eq", "", [&] {
        EquationMap md = map;
        md.eq.at(3) = md.n_eq;
        ColumnPeaks p(m, md, kZero2, true, 0);
    });
    bad_arg("(e) eq[0] = -2", "", [&] {
        EquationMap me = map;
        me.eq.at(0) = -2;
        ColumnPeaks p(m, me, kZero2, true, 0);
    });
    soft_finish();
}

TEST_NOTE("c_13-2", "R2 (S13.1): rigid flag against the equation map, U, both d") {
    begin("c_13-2");
    const Mesh m = meshU();
    const EquationMap viscous = build_equation_map(m, true, false);
    const EquationMap rigid = build_equation_map(m, true, true);
    for (int d = 0; d < 2; ++d) {
        const std::string t = "d=" + std::to_string(d) + " ";
        constructs(t + "(viscous map, rigid false)", [&] { ColumnPeaks p(m, viscous, kZero1, false, d); });
        constructs(t + "(rigid map, rigid true)", [&] { ColumnPeaks p(m, rigid, kZero1, true, d); });
        bad_arg(t + "(viscous map, rigid true)", "site: rigid flag", [&] { ColumnPeaks p(m, viscous, kZero1, true, d); });
        bad_arg(t + "(rigid map, rigid false)", "site: rigid flag", [&] { ColumnPeaks p(m, rigid, kZero1, false, d); });
    }
    soft_finish();
}

TEST_NOTE("c_13-3", "R2 (S13.1): hand map, x fixed and z free at the base, U") {
    begin("c_13-3");
    const Mesh m = meshU();
    EquationMap map;
    map.eq = {0, 1, 0, 1, -1, 2, -1, 2};
    map.n_eq = 3;
    constructs("(rigid true, d=0)", [&] { ColumnPeaks p(m, map, kZero1, true, 0); });
    constructs("(rigid false, d=1)", [&] { ColumnPeaks p(m, map, kZero1, false, 1); });
    bad_arg("(rigid true, d=1)", "site: rigid flag", [&] { ColumnPeaks p(m, map, kZero1, true, 1); });
    bad_arg("(rigid false, d=0)", "site: rigid flag", [&] { ColumnPeaks p(m, map, kZero1, false, 0); });
    soft_finish();
}

TEST_NOTE("c_13-4", "R2 (S13.1): column_response, motion of c_12-3, rigid flag true and false; non-finite values are not met") {
    begin("c_13-4");
    const Mesh m = meshU();
    const EquationMap map = build_equation_map(m, true, true);
    const seis::InputMotion mo = seis::process_input_motion({1.0, 1.0}, 1.0, 1.0);
    soft([&] {
        const ColumnResponse r = column_response(m, map, system_rigid_U(), mo, {{0.0, 0.5}}, true, 0);
        ocheck("AF defined", r.af_defined, "true");
        orel("AF", r.af, 11.0 / 14.0, 1e-12);
    });
    bad_arg("rigid false on a rigid map", "site: rigid flag", [&] {
        column_response(m, map, system_rigid_U(), mo, {{0.0, 0.5}}, false, 0);
    });
    non_finite_fails();
    soft_finish();
}

TEST_NOTE("c_13-5", "gate-check: a skipped line does not count") {
    begin("c_13-5");
    const std::string gate = "13 s_01 3\n";
    const std::string pass3 = "s_01-1 [x] PASS\ns_01-2 PASS\ns_01-3 PASS\n";
    soft([&] {
        const GateRun r = run_gate("5i", gate, pass3);
        expect_exit("(i) three PASS", r, 0);
        expect_text("(i)", r, "s_01 PASS (3 of 3");
    });
    soft([&] {
        const GateRun r = run_gate("5ii", gate, "s_01-1 PASS\ns_01-2 PASS\ns_01-3 SKIPPED (x)\n");
        expect_exit("(ii) -3 SKIPPED", r, 2);
        expect_text("(ii)", r, "s_01 NOT PASS");
        expect_text("(ii)", r, "1 SKIPPED");
    });
    soft([&] {
        const GateRun r = run_gate("5iii", gate, pass3 + "s_01-4 SKIPPED (x)\n");
        expect_exit("(iii) three PASS plus -4 SKIPPED", r, 2);
        expect_text("(iii)", r, "s_01 NOT PASS");
        expect_text("(iii)", r, "1 SKIPPED");
    });
    soft_finish();
}

TEST_NOTE("c_13-6", "gate-check: hardening of the gate file (a)-(d)") {
    begin("c_13-6");
    const std::string pass3 = "s_01-1 PASS\ns_01-2 PASS\ns_01-3 PASS\n";
    soft([&] {
        const GateRun r = run_gate("6i", "13 s_01\n", pass3);
        expect_exit("(i) `13 s_01` without n", r, 2);
        expect_text("(i)", r, "NOT PASS");
    });
    soft([&] {
        const GateRun r = run_gate("6ii", "13 file:s_01\n", pass3);
        expect_exit("(ii) `13 file:s_01`", r, 2);
        expect_text("(ii)", r, "NOT PASS");
    });
    const char* bad[3] = {"13 s_01 3 x\n", "13 s_01 three\n", "x s_01 3\n"};
    for (int k = 0; k < 3; ++k)
        soft([&] {
            const GateRun r = run_gate("6iii" + std::string(1, static_cast<char>('a' + k)), bad[k], pass3);
            expect_exit(std::string("(iii) `") + std::string(bad[k], std::string(bad[k]).size() - 1) + "`", r, 2);
            expect_text("(iii)", r, "line 1 NOT PASS");
        });
    soft([&] { expect_exit("(iv) `11 c_11` log `c_11 PASS`", run_gate("6iv", "11 c_11\n", "c_11 PASS\n"), 0); });
    const std::string g2 = "11 c_11 2\n";
    soft([&] { expect_exit("(v) two PASS", run_gate("6va", g2, "c_11-1 PASS\nc_11-2 PASS\n"), 0); });
    soft([&] {
        const GateRun r = run_gate("6vb", g2, "c_11-1 PASS\nc_11-2 FAIL: x\n");
        expect_exit("(v) PASS and FAIL", r, 2);
        expect_text("(v) PASS and FAIL", r, "NOT PASS");
    });
    soft([&] {
        const GateRun r = run_gate("6vc", g2, "c_11-1 PASS\nc_11-2 PASS\nc_11-3 PASS\n");
        expect_exit("(v) three PASS", r, 2);
        expect_text("(v) three PASS", r, "NOT PASS");
    });
    soft([&] {
        expect_exit("(v) two PASS plus s_02-1 SKIPPED", run_gate("6vd", g2, "c_11-1 PASS\nc_11-2 PASS\ns_02-1 SKIPPED (x)\n"), 0);
    });
    soft_finish();
}

TEST_NOTE("c_13-7", "R5: spectra paths of the four runs") {
    begin("c_13-7");
    for (const char* run : {"s_01_tied_vs_1d", "s_02_tied_run4", "b_01_pwave", "b_04_viscous_boundary"}) {
        const runs13::SpectraPaths p = runs13::spectra_paths(run);
        const std::string r = run;
        soft([&] {
            std::printf("  obs c_13-7 %s: %s | %s\n", run, p.spectra_csv.c_str(), p.table_md.c_str());
            ocheck(r + " spectra csv path", p.spectra_csv == "output/" + r + "/spectra.csv", "exact");
            ocheck(r + " table path", p.table_md == "output/build/" + r + "_spectra_table.md", "exact");
            const std::string folder = "output/" + r + "/";
            const bool md_in_run = (p.spectra_csv.rfind(folder, 0) == 0 && p.spectra_csv.size() >= 3 &&
                                    p.spectra_csv.compare(p.spectra_csv.size() - 3, 3, ".md") == 0) ||
                                   (p.table_md.rfind(folder, 0) == 0);
            ocheck(r + " no .md path in output/<run>/", !md_in_run, "exact");
        });
    }
    soft_finish();
}

int main() { return tf::run_all(); }
