// Test c_09 (stage 9): layer-wise Rayleigh damping, rows 1-6 (one PASS line each).
// Source of all values and tolerances: docs/math/09_rayleigh_damping.md, Part A, A3 (meshes C, L, Pd).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "../assembly.hpp"
#include "../boundary.hpp"
#include "../mesh.hpp"
#include "../rayleigh.hpp"
#include "../rayleigh2d.hpp"
#include "testfw.hpp"

using namespace seis2d;
using seis::RayleighCoef;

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
template <class F>
bool throws(F f) {
    try {
        f();
    } catch (const std::invalid_argument& ex) {
        std::printf("  obs %s message \"%s\"\n", g_row, ex.what());
        return true;
    }
    return false;
}

const double pi = tf::kPi;
const double NaN = std::numeric_limits<double>::quiet_NaN();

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
// C: stage-8 mesh C (b = 2; two unit rows).
std::vector<SoilLayer> layersC() { return {{1.0, 36.0, 36.0, 0.3}, {1.0, 144.0, 576.0, 0.25}}; }
Mesh meshC() { return build_mesh(layersC(), settings(1.0, 1, 2.0, 1, 5.0)); }
// L: 1D 07-j layers, G = rho Vs^2.
std::vector<SoilLayer> layersL() { return {{6.0, 1800.0, 1800.0 * 150.0 * 150.0, 0.3}, {4.0, 2000.0, 2000.0 * 400.0 * 400.0, 0.3}}; }
// Pd: distorted stage-7 mesh.
Mesh meshPd() {
    Mesh m = build_mesh(layersC(), settings(1.0, 1, 2.0, 2, 5.0));
    m.x.at(4) = 1.25;
    m.z.at(4) = 1.0;
    return m;
}

// A_IJ read from the skyline arrays as (S7.6); 0 above the profile.
double entry(const Skyline& A, int I, int J) {
    if (I > J) std::swap(I, J);
    if (I < A.first.at(J)) return 0.0;
    return A.val.at(A.start.at(J) + static_cast<std::size_t>(I - A.first.at(J)));
}
double worse(double m, double e) { return std::isnan(e) ? e : std::fmax(m, e); }
long long ll(std::size_t n) { return static_cast<long long>(n); }
// t_d^T A t_d, t_d the unit translation in direction d of a map of (S8.1): even equations x, odd equations z.
double translation_form(const Skyline& A, int d) {
    std::vector<double> t(A.first.size(), 0.0);
    for (std::size_t I = 0; I < t.size(); ++I)
        if (static_cast<int>(I % 2) == d) t[I] = 1.0;
    const std::vector<double> y = skyline_multiply(A, t);
    double s = 0.0;
    for (std::size_t I = 0; I < t.size(); ++I) s += t[I] * y.at(I);
    return s;
}

// Expected nonzero upper-triangle entry (I <= J).
struct E {
    int I, J;
    double v;
};
// Listed entries within abs tol, every other entry of the n x n matrix zero within the same tol.
void check_matrix(const std::string& name, const Skyline& A, int n, const std::vector<E>& listed, double tol) {
    soft([&] { oint("n_eq " + name, ll(A.first.size()), n); });
    for (const E& e : listed)
        soft([&] { oabs(name + "(" + std::to_string(e.I) + "," + std::to_string(e.J) + ")", entry(A, e.I, e.J), e.v, tol); });
    soft([&] {
        double rest = 0.0;
        for (int I = 0; I < n; ++I)
            for (int J = I; J < n; ++J) {
                bool is_listed = false;
                for (const E& e : listed)
                    if (e.I == I && e.J == J) is_listed = true;
                if (!is_listed) rest = worse(rest, std::fabs(entry(A, I, J)));
            }
        oabs("max |unlisted entry of " + name + "|", rest, 0.0, tol);
    });
}
}  // namespace

TEST_NOTE("c_09-1", "(S9.1), (S9.2): rayleigh_layers on L") {
    begin("c_09-1");
    const RayleighLayers r = rayleigh_layers(layersL(), {0.05, 0.02}, 25.0);
    soft([&] { orel("f_A", r.anchors.fA, 5.0, 1e-12); });
    soft([&] { orel("f_B", r.anchors.fB, 25.0, 1e-12); });
    soft([&] { oint("number of coefficient pairs", ll(r.coef.size()), 2); });
    soft([&] { orel("alpha(0)", r.coef.at(0).alpha, 2.617993877991494, 1e-12); });
    soft([&] { orel("alpha(1)", r.coef.at(1).alpha, 1.047197551196598, 1e-12); });
    soft([&] { orel("beta(0)", r.coef.at(0).beta, 5.305164769729845e-4, 1e-12); });
    soft([&] { orel("beta(1)", r.coef.at(1).beta, 2.122065907891938e-4, 1e-12); });
    soft_finish();
}

TEST_NOTE("c_09-2", "(S9.7), (S9.8): C tied, viscous and rigid map") {
    begin("c_09-2");
    const std::vector<RayleighCoef> coef = {{0.5, 0.25}, {2.0, 0.125}};  // top, bottom
    soft([&] {
        const Mesh m = meshC();
        const Skyline C = assemble_rayleigh(m, build_equation_map(m, true, false), coef);
        check_matrix("C_R viscous", C, 6,
                     {{0, 0, 30.0}, {1, 1, 75.0}, {2, 2, 366.0}, {3, 3, 699.0}, {4, 4, 336.0}, {5, 5, 624.0},
                      {0, 2, -12.0}, {1, 3, -57.0}, {2, 4, -48.0}, {3, 5, -336.0}},
                     1e-9);
        soft([&] { oint("viscous stored", ll(C.val.size()), 17); });
        for (int d = 0; d < 2; ++d)
            soft([&] {
                const std::string td = "t" + std::to_string(d);
                oabs(td + "^T C_R " + td, translation_form(C, d), 612.0, 1e-9);
            });
    });
    soft([&] {  // rigid: the leading 4 x 4
        const Mesh m = meshC();
        const Skyline C = assemble_rayleigh(m, build_equation_map(m, true, true), coef);
        check_matrix("C_R rigid", C, 4,
                     {{0, 0, 30.0}, {1, 1, 75.0}, {2, 2, 366.0}, {3, 3, 699.0}, {0, 2, -12.0}, {1, 3, -57.0}}, 1e-9);
        soft([&] { oint("rigid stored", ll(C.val.size()), 10); });
    });
    soft_finish();
}

TEST_NOTE("c_09-3", "whole chain: C tied viscous, xi = (0.05, 0.02), f_max = 1") {
    begin("c_09-3");
    const Mesh m = meshC();
    const RayleighLayers r = rayleigh_layers(m.layers, {0.05, 0.02}, 1.0);
    soft([&] { orel("f_A", r.anchors.fA, 1.0 / 6.0, 1e-12); });
    soft([&] { orel("f_B", r.anchors.fB, 5.0 / 6.0, 1e-12); });
    soft([&] { orel("alpha(0)", r.coef.at(0).alpha, pi / 36.0, 1e-12); });
    soft([&] { orel("alpha(1)", r.coef.at(1).alpha, pi / 90.0, 1e-12); });
    soft([&] { orel("beta(0)", r.coef.at(0).beta, 0.05 / pi, 1e-12); });
    soft([&] { orel("beta(1)", r.coef.at(1).beta, 0.02 / pi, 1e-12); });
    soft([&] {
        const Skyline C = assemble_rayleigh(m, build_equation_map(m, true, false), r.coef);
        const E want[6] = {{0, 0, 3.240310692654842},   {2, 2, 13.92520263415849},  {4, 4, 10.68489194150365},
                           {0, 2, -0.098718039065049},  {2, 4, -5.658343695759982}, {1, 1, 6.105099668308958}};
        for (const E& e : want)
            soft([&] {
                oabs("C_R(" + std::to_string(e.I) + "," + std::to_string(e.J) + ")", entry(C, e.I, e.J), e.v, 1e-11);
            });
        soft([&] { oabs("t0^T C_R t0", translation_form(C, 0), 16.33628179866692, 1e-11); });
    });
    soft_finish();
}

TEST_NOTE("c_09-4", "anchors on modes: one element, tied rigid, S wave 1 Hz, P wave 3 Hz") {
    begin("c_09-4");
    const Mesh m = build_mesh({{1.0, 3.0, 4.0 * pi * pi, 0.4375}}, settings(1.0, 1, 1.0, 1, 5.0));
    const EquationMap map = build_equation_map(m, true, true);
    const Assembly A = assemble(m, map);
    const Skyline C = assemble_rayleigh(m, map, {seis::rayleigh_coefficients(0.05, 1.0, 3.0)});
    soft([&] { oint("number of elements", ll(m.elements.size()), 1); });
    soft([&] { oint("n_eq", map.n_eq, 2); });
    soft([&] { oint("size of C_R", ll(C.first.size()), 2); });
    soft([&] { orel("M(0,0)", entry(A.M, 0, 0), 1.0, 1e-12); });
    soft([&] { orel("M(1,1)", entry(A.M, 1, 1), 1.0, 1e-12); });
    soft([&] { oabs("M(0,1)", entry(A.M, 0, 1), 0.0, 1e-11); });
    soft([&] { orel("K(0,0)", entry(A.K, 0, 0), 4.0 * pi * pi, 1e-12); });
    soft([&] { orel("K(1,1)", entry(A.K, 1, 1), 36.0 * pi * pi, 1e-12); });
    soft([&] { oabs("K(0,1)", entry(A.K, 0, 1), 0.0, 1e-11); });
    soft([&] { orel("C_R(0,0)", entry(C, 0, 0), 0.2 * pi, 1e-12); });
    soft([&] { orel("C_R(1,1)", entry(C, 1, 1), 0.6 * pi, 1e-12); });
    for (int I = 0; I < 2; ++I)
        soft([&] {
            const std::string ii = "(" + std::to_string(I) + ")";
            orel("C_II / (2 sqrt(K_II M_II)) " + ii, entry(C, I, I) / (2.0 * std::sqrt(entry(A.K, I, I) * entry(A.M, I, I))),
                 0.05, 1e-12);
        });
    soft([&] { oabs("C_R(0,1)", entry(C, 0, 1), 0.0, 1e-11); });
    soft_finish();
}

TEST_NOTE("c_09-5", "Pd, identity map: C_R = 0.5 M + 0.001 K") {
    begin("c_09-5");
    const Mesh m = meshPd();
    const Assembly A = assemble(m);
    EquationMap map;  // map of assemble(mesh): l(q) = q
    map.n_eq = 2 * static_cast<int>(m.x.size());
    map.eq.resize(map.n_eq);
    for (int q = 0; q < map.n_eq; ++q) map.eq[q] = q;
    const Skyline C = assemble_rayleigh(m, map, {{0.5, 0.001}, {0.5, 0.001}});
    soft([&] { ocheck("profile first equal to that of K", C.first == A.K.first, "exact"); });
    soft([&] { ocheck("profile start equal to that of K", C.start == A.K.start, "exact"); });
    soft([&] { oint("stored", ll(C.val.size()), ll(A.K.val.size())); });
    soft([&] {
        double cmax = 0.0, err = 0.0;
        for (double v : C.val) cmax = worse(cmax, std::fabs(v));
        for (std::size_t k = 0; k < C.val.size(); ++k)
            err = worse(err, std::fabs(C.val[k] - (0.5 * A.M.val.at(k) + 0.001 * A.K.val.at(k))));
        std::printf("  obs %s max |C_R| %.15g\n", g_row, cmax);
        ocheck("max |C_R| > 0", cmax > 0.0, "nonzero");
        oabs("max |C_R - (0.5 M + 0.001 K)|", err, 0.0, 1e-12 * cmax);
    });
    for (int d = 0; d < 2; ++d)
        soft([&] {
            const std::string td = "t" + std::to_string(d);
            orel(td + "^T C_R " + td, translation_form(C, d), 180.0, 1e-12);
        });
    soft_finish();
}

TEST_NOTE("c_09-6", "zero damping and guards on C, tied viscous") {
    begin("c_09-6");
    const Mesh m = meshC();
    const EquationMap map = build_equation_map(m, true, false);
    soft([&] {
        const Skyline C = assemble_rayleigh(m, map, rayleigh_layers(m.layers, {0.0, 0.0}, 1.0).coef);
        soft([&] { oint("xi=(0,0) stored", ll(C.val.size()), 17); });
        soft([&] {
            double worst = 0.0;
            for (double v : C.val) worst = worse(worst, std::fabs(v));
            oabs("xi=(0,0) max |C_R|", worst, 0.0, 0.0);
        });
    });
    auto xi_throws = [&](const char* what, const std::vector<double>& xi) {
        soft([&] {
            ocheck(std::string("rayleigh_layers throws ") + what, throws([&] { rayleigh_layers(m.layers, xi, 1.0); }),
                   "throws");
        });
    };
    xi_throws("xi of length 1", {0.05});
    xi_throws("xi_1=-0.01", {0.05, -0.01});
    xi_throws("xi_1=NaN", {0.05, NaN});
    auto coef_throws = [&](const char* what, const std::vector<RayleighCoef>& coef) {
        soft([&] {
            ocheck(std::string("assemble_rayleigh throws ") + what, throws([&] { assemble_rayleigh(m, map, coef); }),
                   "throws");
        });
    };
    coef_throws("coef of length 1", {{0.5, 0.25}});
    coef_throws("alpha_1=-1", {{0.5, 0.25}, {-1.0, 0.125}});
    coef_throws("beta_1=NaN", {{0.5, 0.25}, {2.0, NaN}});
    soft([&] {
        ocheck("rayleigh_layers throws L with f_max=5", throws([&] { rayleigh_layers(layersL(), {0.05, 0.02}, 5.0); }),
               "throws");
    });
    soft_finish();
}

int main() { return tf::run_all(); }
