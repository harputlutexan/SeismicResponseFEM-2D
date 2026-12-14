// Test c_12 (stage 12): rows 1-8: input series, centre shear, rigid and viscous column runs, column peaks, R1, R2, R5.
// Source of all values and limits: docs/math/12_input_postprocessing.md, Part A, A3 (meshes U, C of stage 8).
// Synthetic values, not project inputs. Unlisted values are 0. Limit: relative 1e-12 (expected 0: absolute 1e-12)
// unless stated. Quoted text of A3 is the start of the message. Run from the project root (c_12-1 writes a CSV file to
// output/build/).
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "../assembly.hpp"
#include "../boundary.hpp"
#include "../input_motion.hpp"
#include "../mesh.hpp"
#include "../newmark2d.hpp"
#include "../newmark_const.hpp"
#include "../site2d.hpp"
#include "../skyline.hpp"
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
void oabs(const std::string& what, double got, double want, double tol) {
    std::printf("  obs %s %s observed %.15g expected %.15g limit %.3g abs (err %.3g)\n", g_row, what.c_str(), got, want, tol,
                std::fabs(got - want));
    tf::abs(what.c_str(), got, want, tol);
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

const double NaN = std::numeric_limits<double>::quiet_NaN();
const double Inf = std::numeric_limits<double>::infinity();

long long ll(std::size_t n) { return static_cast<long long>(n); }

// The A3 limit: relative 1e-12; an expected 0 is held to the absolute limit 1e-12.
void val(const std::string& what, double got, double want) {
    soft([&] {
        if (want != 0.0)
            orel(what, got, want, 1e-12);
        else
            oabs(what, got, 0.0, 1e-12);
    });
}
void vec(const std::string& name, const std::vector<double>& got, const std::vector<double>& want) {
    soft([&] { oint("size of " + name, ll(got.size()), ll(want.size())); });
    for (std::size_t I = 0; I < want.size(); ++I)
        soft([&] { val(name + "(" + std::to_string(I) + ")", got.at(I), want[I]); });
}
// Peak values and their steps.
template <class P>
void peaks(const std::string& name, const std::vector<P>& got, const std::vector<double>& want) {
    soft([&] { oint("size of " + name, ll(got.size()), ll(want.size())); });
    for (std::size_t I = 0; I < want.size(); ++I)
        soft([&] { val(name + "(" + std::to_string(I) + ")", got.at(I).value, want[I]); });
}
template <class P>
void steps(const std::string& name, const std::vector<P>& got, const std::vector<int>& want) {
    soft([&] { oint("size of " + name, ll(got.size()), ll(want.size())); });
    for (std::size_t I = 0; I < want.size(); ++I)
        soft([&] { oint(name + " step of (" + std::to_string(I) + ")", got.at(I).n, want[I]); });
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
// The system of c_11-5: U tied rigid, C_R = 0, c_b = 0, g_d = -m_d (S8.9).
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
// The system of c_11-6: U tied viscous, C_R = 0, c_b = diagonal of C_b, g_d = P_d (S8.8).
NewmarkSystem system_viscous_U() {
    const Mesh m = meshU();
    const EquationMap map = build_equation_map(m, true, false);
    const Assembly A = assemble(m, map);
    const BaseDashpot bd = base_dashpot(m, map, 3.0, 8.0, 0.4375);
    return NewmarkSystem{A.M, A.K, zero_like(A.M), bd.C, bd.P[0], bd.P[1]};
}
// Element-centre values of nodal fields given as functions of (x, z).
template <class Fu, class Fv>
CentreShear centre(Fu u, Fv v) {
    const std::array<double, 4> xn = {0.0, 4.0, 5.0, 1.0}, zn = {0.0, 0.0, 3.0, 2.0};
    std::array<double, 8> ue{}, ve{};
    for (int i = 0; i < 4; ++i) {
        const std::array<double, 2> a = u(xn[i], zn[i]), b = v(xn[i], zn[i]);
        ue[2 * i] = a[0];
        ue[2 * i + 1] = a[1];
        ve[2 * i] = b[0];
        ve[2 * i + 1] = b[1];
    }
    return q4_centre_shear(xn, zn, ue, ve, 1000.0, 0.1);
}
}  // namespace

TEST_NOTE("c_12-1", "(S12.1)-(S12.4): input motion, input series, CSV with BOM") {
    begin("c_12-1");
    soft([&] {  // (i)
        const seis::InputMotion mo = seis::process_input_motion({0.0, 2.0, -2.0, 0.0}, 0.01, 0.005);
        soft([&] { oint("(i) N_t", mo.Nt, 6); });
        vec("(i) a_n", mo.a, {0.0, 1.0, 2.0, 0.0, -2.0, -1.0, 0.0});
        vec("(i) v_n", mo.v, {0.0, 25e-4, 100e-4, 150e-4, 100e-4, 25e-4, 0.0});
        vec("(i) d_n", mo.d, {0.0, 6.25e-6, 37.5e-6, 100e-6, 162.5e-6, 193.75e-6, 200e-6});
        const std::vector<double> a = {0.0, 1.0, 2.0, 0.0, -2.0, -1.0, 0.0};
        const std::vector<double> v = {0.0, 25e-4, 100e-4, 150e-4, 100e-4, 25e-4, 0.0};
        const std::vector<double> zero(7, 0.0);
        soft([&] {
            const auto s = input_series(mo, true, 0);
            vec("(i) rigid d=0 s_0", s[0], a);
            vec("(i) rigid d=0 s_1", s[1], zero);
        });
        soft([&] {
            const auto s = input_series(mo, false, 1);
            vec("(i) viscous d=1 s_0", s[0], zero);
            vec("(i) viscous d=1 s_1", s[1], v);
        });
        bad_arg("(i) d = 2", "site:", [&] { input_series(mo, false, 2); });
    });
    soft([&] {  // (ii)
        const char* path = "output/build/c_12_record_bom.csv";
        {
            std::ofstream out(path, std::ios::binary);
            out << "\xEF\xBB\xBF" << "time_s,acceleration_g\n0,0\n0.01,0.2\n0.02,-0.2\n0.03,0\n";
            out.close();
            ocheck("(ii) CSV file written", static_cast<bool>(out), "true");
        }
        const seis::RecordFile rf = seis::read_record_csv(path);
        const double dt_r = seis::record_time_step(rf.t);
        const std::vector<double> ai = seis::record_to_si(rf.a_g, 1.0);
        vec("(ii) a_i", ai, {0.0, 1.96133, -1.96133, 0.0});
        const seis::TimeStepRule rule = seis::time_step_rule(25.0, dt_r, 0.0025);
        soft([&] { oint("(ii) R", rule.R, 10); });
        val("(ii) dt", rule.dt, 0.001);
        const seis::InputMotion mo = seis::process_input_motion(ai, dt_r, rule.dt);
        soft([&] { oint("(ii) N_t", mo.Nt, 30); });
        soft([&] { val("(ii) a_5", mo.a.at(5), 0.980665); });
        soft([&] { val("(ii) v_10", mo.v.at(10), 0.00980665); });
    });
    soft_finish();
}

TEST_NOTE("c_12-2", "(S12.7): centre shear strain and stress, distorted element") {
    begin("c_12-2");
    using P = std::array<double, 2>;
    const auto zero = [](double, double) { return P{0.0, 0.0}; };
    soft([&] {  // (i)
        const CentreShear s = centre([](double, double z) { return P{0.002 * z, 0.0}; }, zero);
        val("(i) gamma", s.gamma, 0.002);
        val("(i) tau", s.tau, 2.0);
        val("(i) tau_tot", s.tau_tot, 2.0);
    });
    soft([&] {  // (ii)
        const CentreShear s = centre(
            [](double x, double z) { return P{0.001 + 0.002 * x + 0.003 * z, -0.004 + 0.005 * x - 0.001 * z}; },
            [](double x, double z) { return P{0.02 * z, 0.01 * x}; });
        val("(ii) gamma", s.gamma, 0.008);
        val("(ii) gamma_dot", s.gamma_dot, 0.03);
        val("(ii) tau", s.tau, 8.0);
        val("(ii) tau_tot", s.tau_tot, 11.0);
    });
    soft([&] {  // (iii) rotation
        const CentreShear s = centre([](double x, double z) { return P{0.01 * z, -0.01 * x}; }, zero);
        soft([&] { oabs("(iii) gamma", s.gamma, 0.0, 1e-15); });
    });
    soft_finish();
}

TEST_NOTE("c_12-3", "(S12.4)-(S12.8): rigid run, U tied") {
    begin("c_12-3");
    const Mesh m = meshU();
    const EquationMap map = build_equation_map(m, true, true);
    const seis::InputMotion mo = seis::process_input_motion({1.0, 1.0}, 1.0, 1.0);
    const ColumnResponse r = column_response(m, map, system_rigid_U(), mo, {{0.0, 0.5}}, true, 0);
    const ColumnPeaks& p = r.peaks;
    vec("a_s", p.surface_a(), {-1.0 / 2.0, 11.0 / 14.0});
    vec("surface v_tot", p.surface_v(), {0.0, 1.0 / 7.0});
    vec("surface u_tot", p.surface_u(), {0.0, 1.0 / 14.0});
    val("PGA_s", p.pga_s().value, 11.0 / 14.0);
    soft([&] { oint("PGA_s step", p.pga_s().n, 1); });
    soft([&] { ocheck("AF defined", r.af_defined, "true"); });
    val("AF", r.af, 11.0 / 14.0);
    peaks("A", p.acc(), {11.0 / 14.0, 1.0});
    steps("A", p.acc(), {1, 0});
    peaks("U", p.disp(), {3.0 / 7.0, 0.0});
    peaks("gamma_max_e", p.gamma(), {3.0 / 7.0});
    steps("gamma_max_e", p.gamma(), {1});
    soft([&] { val("gamma_max_e signed", p.gamma().at(0).signed_value, 3.0 / 7.0); });
    soft([&] { val("gamma_max_j", p.layer_gamma().at(0).value, 3.0 / 7.0); });
    peaks("tau_max_e", p.tau(), {108.0 / 7.0});
    peaks("tau_tot_max_e", p.tau_tot(), {216.0 / 7.0});
    soft_finish();
}

TEST_NOTE("c_12-4", "(S12.4)-(S12.8): viscous run, U tied") {
    begin("c_12-4");
    const Mesh m = meshU();
    const EquationMap map = build_equation_map(m, true, false);
    const seis::InputMotion mo = seis::process_input_motion({0.0, 2.0, -2.0}, 1.0, 1.0);
    vec("v", mo.v, {0.0, 1.0, 1.0});
    const ColumnResponse r = column_response(m, map, system_viscous_U(), mo, {{0.0, 0.5}}, false, 0);
    const ColumnPeaks& p = r.peaks;
    vec("a_s", p.surface_a(), {0.0, 2.0 / 19.0, 370.0 / 361.0});
    vec("surface u_tot", p.surface_u(), {0.0, 1.0 / 38.0, 261.0 / 722.0});
    val("PGA_s", p.pga_s().value, 370.0 / 361.0);
    soft([&] { ocheck("AF defined", r.af_defined, "true"); });
    val("AF", r.af, 185.0 / 361.0);
    peaks("A", p.acc(), {370.0 / 361.0, 14.0 / 19.0});
    steps("A", p.acc(), {2, 1});
    peaks("U", p.disp(), {99.0 / 361.0, 0.0});
    peaks("gamma_max_e", p.gamma(), {99.0 / 361.0});
    steps("gamma_max_e", p.gamma(), {2});
    soft([&] { val("gamma_max_j", p.layer_gamma().at(0).value, 99.0 / 361.0); });
    peaks("tau_max_e", p.tau(), {3564.0 / 361.0});
    peaks("tau_tot_max_e", p.tau_tot(), {216.0 / 19.0});
    steps("tau_tot_max_e", p.tau_tot(), {1});
    soft_finish();
}

TEST_NOTE("c_12-5", "(S12.5), (S12.6), (S12.8): column peaks, zero input, guards") {
    begin("c_12-5");
    const Mesh m = meshC();
    const EquationMap map = build_equation_map(m, true, true);
    const std::vector<double> z4(4, 0.0);
    soft([&] {  // (i)
        ColumnPeaks p(m, map, {{0.0, 0.0}, {0.0, 0.0}}, true, 0);
        p.record({3.0, 7.0, 1.0, 9.0}, z4, {1.0, 100.0, -4.0, 100.0}, {0.0, 0.0, 0.5});
        p.record({1.0, -7.0, 3.0, -9.0}, z4, {-3.0, 100.0, 2.0, 100.0}, {0.0, 0.0, 1.0});
        vec("(i) a_s", p.surface_a(), {1.5, -2.0});
        peaks("(i) A", p.acc(), {2.0, 3.5, 1.0});
        steps("(i) A", p.acc(), {1, 0, 1});
        peaks("(i) U", p.disp(), {3.0, 3.0, 0.0});
        steps("(i) U", p.disp(), {0, 1, 0});
        peaks("(i) gamma_max_e", p.gamma(), {2.0, 3.0});
        steps("(i) gamma_max_e", p.gamma(), {0, 1});
        soft([&] { val("(i) gamma_max_e signed (0)", p.gamma().at(0).signed_value, -2.0); });
        soft([&] { val("(i) gamma_max_e signed (1)", p.gamma().at(1).signed_value, -3.0); });
        peaks("(i) tau_max_e", p.tau(), {72.0, 1728.0});
        soft([&] {
            const std::vector<LayerStrainPeak> L = p.layer_gamma();
            peaks("(i) gamma_max_j", L, {2.0, 3.0});
            soft([&] { oint("(i) e of layer 0", L.at(0).e, 0); });
            soft([&] { oint("(i) e of layer 1", L.at(1).e, 1); });
        });
    });
    soft([&] {  // (ii) column_response of c_12-3 with record (0, 0)
        const Mesh u = meshU();
        const EquationMap um = build_equation_map(u, true, true);
        const seis::InputMotion mo = seis::process_input_motion({0.0, 0.0}, 1.0, 1.0);
        const ColumnResponse r = column_response(u, um, system_rigid_U(), mo, {{0.0, 0.5}}, true, 0);
        const ColumnPeaks& p = r.peaks;
        soft([&] { ocheck("(ii) AF undefined", !r.af_defined, "true"); });
        soft([&] { val("(ii) PGA_s", p.pga_s().value, 0.0); });
        soft([&] { oint("(ii) PGA_s step", p.pga_s().n, 0); });
        peaks("(ii) A", p.acc(), {0.0, 0.0});
        steps("(ii) A", p.acc(), {0, 0});
        peaks("(ii) U", p.disp(), {0.0, 0.0});
        steps("(ii) U", p.disp(), {0, 0});
        peaks("(ii) gamma_max_e", p.gamma(), {0.0});
        steps("(ii) gamma_max_e", p.gamma(), {0});
        peaks("(ii) tau_max_e", p.tau(), {0.0});
        steps("(ii) tau_max_e", p.tau(), {0});
        peaks("(ii) tau_tot_max_e", p.tau_tot(), {0.0});
        steps("(ii) tau_tot_max_e", p.tau_tot(), {0});
        soft([&] {
            const std::vector<LayerStrainPeak> L = p.layer_gamma();
            peaks("(ii) gamma_max_j", L, {0.0});
            steps("(ii) gamma_max_j", L, {0});
        });
    });
    // (iii)
    bad_arg("(iii) coef with 1 entry on C", "site:", [&] { ColumnPeaks p(m, map, {{0.0, 0.0}}, true, 0); });
    bad_arg("(iii) u of length 3", "site:", [&] {
        ColumnPeaks p(m, map, {{0.0, 0.0}, {0.0, 0.0}}, true, 0);
        p.record(std::vector<double>(3, 0.0), z4, z4, {0.0, 0.0, 0.0});
    });
    soft_finish();
}

TEST_NOTE("c_12-6", "R1: non-zero initial velocity with damping") {
    begin("c_12-6");
    const Skyline one{{0}, {0, 1}, {1.0}};
    const Skyline c{{0}, {0, 1}, {1.5}};
    const NewmarkSystem sys{one, one, c, {0.5}, {1.0}, {0.0}};
    const std::vector<double> s(3, 0.0);
    const NewmarkHistory h = newmark_run(sys, 1.0, s, s, {1.0}, {3.0}, {0});
    vec("u", h.u.at(0), {1.0, 19.0 / 9.0, 35.0 / 27.0});
    vec("v", h.v.at(0), {3.0, -7.0 / 9.0, -23.0 / 27.0});
    vec("a", h.a.at(0), {-7.0, -5.0 / 9.0, 11.0 / 27.0});
    vec("u_end", h.u_end, {35.0 / 27.0});
    vec("v_end", h.v_end, {-23.0 / 27.0});
    vec("a_end", h.a_end, {11.0 / 27.0});
    soft_finish();
}

TEST_NOTE("c_12-7", "R2: final state, finiteness stop and guards") {
    begin("c_12-7");
    soft([&] {  // (i)
        const std::vector<double> z(2, 0.0);
        const NewmarkHistory h = newmark_run(system_rigid_U(), 1.0, {1.0, 1.0}, {2.0, 2.0}, z, z, {1});
        vec("(i) u_end", h.u_end, {-3.0 / 7.0, -12.0 / 29.0});
        vec("(i) v_end", h.v_end, {-6.0 / 7.0, -24.0 / 29.0});
        vec("(i) a_end", h.a_end, {-3.0 / 14.0, 39.0 / 29.0});
    });
    const Skyline I2{{0, 1}, {0, 1, 2}, {1.0, 1.0}};
    const NewmarkSystem diag{I2, I2, zero_like(I2), {0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}};
    const std::vector<double> s0 = {0.0, 0.0}, s1 = {0.0, NaN}, z2(2, 0.0);
    auto run = [&](const NewmarkSystem& s, double dt, const std::vector<double>& v0) {
        newmark_run(s, dt, s0, s1, z2, v0, {0});
    };
    throws_as<std::runtime_error>("(ii) s_1 entry 1 NaN", "step 1:", [&] { run(diag, 1.0, z2); });
    // (iii)
    bad_arg("(iii) dt = -1", "newmark: dt", [&] { run(diag, -1.0, z2); });
    bad_arg("(iii) c_b = (0, inf)", "newmark: c_b", [&] {
        NewmarkSystem s = diag;
        s.c_b = {0.0, Inf};
        run(s, 1.0, z2);
    });
    bad_arg("(iii) c_b = (0, NaN)", "newmark: c_b", [&] {
        NewmarkSystem s = diag;
        s.c_b = {0.0, NaN};
        run(s, 1.0, z2);
    });
    bad_arg("(iii) g_1 of length 1", "newmark: load", [&] {
        NewmarkSystem s = diag;
        s.g1 = {0.0};
        run(s, 1.0, z2);
    });
    bad_arg("(iii) v_0 of length 1", "newmark: initial", [&] { run(diag, 1.0, {0.0}); });
    bad_arg("(iii) K with first (0, 0)", "newmark: profile", [&] {
        NewmarkSystem s = diag;
        s.K.first = {0, 0};
        run(s, 1.0, z2);
    });
    bad_arg("(iii) K with start (0, 0, 2)", "newmark: profile", [&] {
        NewmarkSystem s = diag;
        s.K.start = {0, 0, 2};
        run(s, 1.0, z2);
    });
    // (iv)
    bad_arg("(iv) total_history lengths 2, 3", "newmark: series",
            [&] { total_history(std::vector<double>(2, 0.0), std::vector<double>(3, 0.0)); });
    const Mesh m = meshU();
    const EquationMap map = build_equation_map(m, true, true);
    const Assembly A = assemble(m, map);
    bad_arg("(iv) rigid_base_load, map with one extra entry", "rigid_base_load: size", [&] {
        EquationMap bad = map;
        bad.eq.push_back(-1);
        rigid_base_load(A, bad);
    });
    bad_arg("(iv) skyline_residual, x of length 1", "skyline_residual:",
            [&] { skyline_residual(A.K, {1.0}, {1.0, 1.0}); });
    bad_arg("(iv) load_vector with eq[0] = n_eq", "", [&] {
        EquationMap bad = map;
        bad.eq.at(0) = bad.n_eq;
        load_vector(m, bad, {});
    });
    soft_finish();
}

TEST_NOTE("c_12-8", "R5: skyline_multiply, output must not be the input") {
    begin("c_12-8");
    const Mesh m = meshU();
    const Assembly A = assemble(m, build_equation_map(m, true, true));
    std::vector<double> x = {1.0, 2.0};
    bad_arg("skyline_multiply(K, x, x)", "skyline_multiply: y must not be u", [&] { skyline_multiply(A.K, x, x); });
    soft([&] { ocheck("x unchanged", x == std::vector<double>{1.0, 2.0}, "exact"); });
    soft([&] {
        std::vector<double> y(2, 999.0);
        skyline_multiply(A.K, x, y);
        ocheck("separate y == skyline_multiply(K, x)", y == skyline_multiply(A.K, x), "exact");
    });
    soft_finish();
}

int main() { return tf::run_all(); }
