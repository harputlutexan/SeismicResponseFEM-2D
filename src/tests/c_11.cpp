// Test c_11 (stage 11): rows 1-10: Newmark integration, P1/P2 bit-identity, J3, S3/S4 guards.
// Source of all values and limits: docs/math/11_newmark.md, Part A, A3 (meshes U, C, Pd of stages 7, 8).
// "SDOF": 1 x 1 matrices, g_0 = 1, g_1 = 0, c_b = 0 unless stated; unlisted loads and initial values are 0.
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "../assembly.hpp"
#include "../boundary.hpp"
#include "../mesh.hpp"
#include "../newmark2d.hpp"
#include "../q4_locking.hpp"
#include "../rayleigh.hpp"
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
// got <= limit (NaN is not met).
void omax(const std::string& what, double got, double limit) {
    std::printf("  obs %s %s observed %.3g limit <= %.3g\n", g_row, what.c_str(), got, limit);
    if (!(got <= limit)) throw tf::Failure(what + tf::fmt(": got %.15g > limit %.3g", got, limit, 0.0, 0.0));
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
double worse(double m, double e) { return std::isnan(e) ? e : std::fmax(m, e); }

// Relative limit; an expected 0 is held to the absolute limit tol0.
void val_rel(const std::string& what, double got, double want, double tol, double tol0) {
    soft([&] {
        if (want != 0.0)
            orel(what, got, want, tol);
        else
            oabs(what, got, 0.0, tol0);
    });
}
void vec_rel(const std::string& name, const std::vector<double>& got, const std::vector<double>& want, double tol,
             double tol0) {
    soft([&] { oint("size of " + name, ll(got.size()), ll(want.size())); });
    for (std::size_t I = 0; I < want.size(); ++I)
        soft([&] { val_rel(name + "(" + std::to_string(I) + ")", got.at(I), want[I], tol, tol0); });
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
Mesh meshPd() {
    Mesh m = build_mesh(layersP(), settings(1.0, 1, 2.0, 2, 5.0));
    m.x.at(4) = 1.25;
    m.z.at(4) = 1.0;
    return m;
}
Mesh meshC() { return build_mesh(layersP(), settings(1.0, 1, 2.0, 1, 5.0)); }
Mesh meshU() { return build_mesh({layersP()[0]}, settings(1.0, 1, 1.0, 1, 5.0)); }

// A_IJ read from the skyline arrays as (S7.6); 0 above the profile.
double entry(const Skyline& A, int I, int J) {
    if (I > J) std::swap(I, J);
    if (I < A.first.at(J)) return 0.0;
    return A.val.at(A.start.at(J) + static_cast<std::size_t>(I - A.first.at(J)));
}
Skyline zero_like(Skyline A) {
    for (double& x : A.val) x = 0.0;
    return A;
}
Skyline one(double a) { return Skyline{{0}, {0, 1}, {a}}; }
NewmarkSystem sdof(double M, double C_R, double K, double c_b) {
    return NewmarkSystem{one(M), one(K), one(C_R), {c_b}, {1.0}, {0.0}};
}
// System of an assembly with C_R = 0, c_b = 0, no load.
NewmarkSystem undamped(const Assembly& A) {
    const std::size_t n = A.M.first.size();
    const std::vector<double> z(n, 0.0);
    return NewmarkSystem{A.M, A.K, zero_like(A.M), z, z, z};
}
// E = v^T M v / 2 + u^T K u / 2, (S11.14), formed here entry by entry.
double energy(const Skyline& M, const Skyline& K, const std::vector<double>& u, const std::vector<double>& v) {
    const int n = static_cast<int>(u.size());
    double E = 0.0;
    for (int I = 0; I < n; ++I)
        for (int J = 0; J < n; ++J) E += 0.5 * v[I] * entry(M, I, J) * v[J] + 0.5 * u[I] * entry(K, I, J) * u[J];
    return E;
}

// The matrix of c_10a-1.
Skyline matrix3() { return Skyline{{0, 0, 0}, {0, 1, 3, 6}, {4.0, 8.0, 18.0, -4.0, -2.0, 27.0}}; }
// The matrix of c_10a-2 (generated, n = 40).
Skyline matrix40() {
    const int n = 40;
    std::vector<std::vector<double>> D(n, std::vector<double>(n, 0.0));
    std::vector<int> f(n);
    for (int J = 0; J < n; ++J) {
        f[J] = std::max(0, J - ((7 * J) % 11));
        for (int I = f[J]; I < J; ++I) D[I][J] = D[J][I] = (((13 * I + 7 * J) % 19) - 9) / 10.0;
    }
    for (int J = 0; J < n; ++J) {
        double s = 0.0;
        for (int K = 0; K < n; ++K)
            if (K != J) s += std::fabs(D[J][K]);
        D[J][J] = 1.0 + s;
    }
    Skyline A;
    A.first = f;
    A.start.assign(1, 0);
    for (int J = 0; J < n; ++J) {
        for (int I = f[J]; I <= J; ++I) A.val.push_back(D[I][J]);
        A.start.push_back(A.val.size());
    }
    return A;
}
// Reference of c_11-8: the loop of skyline_multiply as it was before P1, copied unchanged.
std::vector<double> multiply_reference(const Skyline& A, const std::vector<double>& u) {
    const int neq = static_cast<int>(A.first.size());
    std::vector<double> y(neq, 0.0);
    for (int J = 0; J < neq; ++J) {
        std::size_t k = A.start[J];
        for (int I = A.first[J]; I < J; ++I, ++k) {
            y[I] += A.val[k] * u[J];  // stored A_IJ
            y[J] += A.val[k] * u[I];  // its mirror A_JI
        }
        y[J] += A.val[k] * u[J];  // diagonal
    }
    return y;
}
}  // namespace

TEST_NOTE("c_11-1", "(S11.2)-(S11.6): SDOF, exact fractions") {
    begin("c_11-1");
    soft([&] {
        Newmark nm(sdof(1.0, 0.0, 1.0, 0.0), 1.0, {1.0}, {0.0}, {0.0, 0.0});
        soft([&] { oabs("a_0", nm.a().at(0), -1.0, 1e-12); });
        const double u[3] = {0.6, -0.28, -0.936};
        const double v[3] = {-0.8, -0.96, -0.352};
        for (int n = 1; n <= 10; ++n) {
            nm.step({0.0, 0.0});
            if (n <= 3) {
                soft([&] { oabs("u_" + std::to_string(n), nm.u().at(0), u[n - 1], 1e-12); });
                soft([&] { oabs("v_" + std::to_string(n), nm.v().at(0), v[n - 1], 1e-12); });
            }
        }
        soft([&] { oint("n", nm.n(), 10); });
        soft([&] { oabs("u_10", nm.u().at(0), -9653287.0 / 9765625.0, 1e-12); });
    });
    soft([&] {
        Newmark nm(sdof(1.0, 0.0, 100.0, 0.0), 1.0, {1.0}, {0.0}, {0.0, 0.0});
        nm.step({0.0, 0.0});
        soft([&] { oabs("K=100 u_1", nm.u().at(0), -12.0 / 13.0, 1e-12); });
        soft([&] { oabs("K=100 v_1", nm.v().at(0), -50.0 / 13.0, 1e-12); });
    });
    soft_finish();
}

TEST_NOTE("c_11-2", "(S11.4), (S11.14): C tied rigid, undamped, energy over 1000 steps") {
    begin("c_11-2");
    const Mesh m = meshC();
    const Assembly A = assemble(m, build_equation_map(m, true, true));
    const std::vector<double> u0 = {1.0, 1.0, 0.0, 0.0}, v0(4, 0.0);
    Newmark nm(undamped(A), 0.1, u0, v0, {0.0, 0.0});
    vec_rel("a_0", nm.a(), {-66.0 / 19.0, -231.0 / 19.0, 18.0 / 19.0, 63.0 / 19.0}, 1e-12, 0.0);
    soft([&] { orel("E_0", energy(A.M, A.K, nm.u(), nm.v()), 162.0, 1e-12); });
    soft([&] {
        double err = 0.0;
        for (int n = 1; n <= 1000; ++n) {
            nm.step({0.0, 0.0});
            err = worse(err, std::fabs(energy(A.M, A.K, nm.u(), nm.v()) - 162.0) / 162.0);
        }
        soft([&] { oint("steps", nm.n(), 1000); });
        soft([&] { omax("max |E_n - E_0| / E_0", err, 1e-10); });
    });
    soft_finish();
}

TEST_NOTE("c_11-3", "(S11.3), (S11.13), (S11.14): damped SDOF") {
    begin("c_11-3");
    soft([&] {  // (i)
        const std::vector<double> s0 = {0.0, 10.0};
        Newmark nm(sdof(1.0, 1.5, 100.0, 0.5), 0.1, {0.0}, {0.0}, {s0[0], 0.0});
        const double a0 = nm.a().at(0);
        soft([&] { oabs("(i) a_0", a0, 0.0, 0.0); });
        nm.step({s0[1], 0.0});
        const double u1 = nm.u().at(0), v1 = nm.v().at(0), a1 = nm.a().at(0);
        // From rest the predictors vanish, so A a_1 = f_1 = 10 by (S11.5).
        soft([&] { orel("(i) A = f_1 / a_1", 10.0 / a1, 1.35, 1e-12); });
        soft([&] { orel("(i) a_1", a1, 200.0 / 27.0, 1e-12); });
        soft([&] { orel("(i) v_1", v1, 10.0 / 27.0, 1e-12); });
        soft([&] { orel("(i) u_1", u1, 1.0 / 54.0, 1e-12); });
        const double E1 = 0.5 * v1 * v1 + 0.5 * 100.0 * u1 * u1;  // (S11.14), E_0 = 0
        soft([&] { orel("(i) E_1", E1, 62.5 / 729.0, 1e-12); });
        const double vbar = 0.5 * v1, fbar = 0.5 * (s0[0] + s0[1]);
        const double work = 0.1 * vbar * fbar, loss = 0.1 * vbar * (1.5 + 0.5) * vbar;
        soft([&] { orel("(i) work term", work, 2.5 / 27.0, 1e-12); });
        soft([&] { orel("(i) damping term", loss, 5.0 / 729.0, 1e-12); });
        soft([&] { orel("(i) E_1 against 2.5/27 - 5/729", E1, 2.5 / 27.0 - 5.0 / 729.0, 1e-12); });
    });
    soft([&] {  // (ii) xi = 0.25
        Newmark nm(sdof(1.0, 0.5, 1.0, 0.0), 1.0, {1.0}, {0.0}, {0.0, 0.0});
        auto Q = [&] {  // (S11.13), 2 xi omega = 0.5
            const double u = nm.u().at(0), v = nm.v().at(0);
            return v * v + 0.5 * u * v + u * u;
        };
        soft([&] { orel("(ii) a_0", nm.a().at(0), -1.0, 1e-12); });
        nm.step({0.0, 0.0});
        soft([&] { orel("(ii) u_1", nm.u().at(0), 2.0 / 3.0, 1e-12); });
        soft([&] { orel("(ii) v_1", nm.v().at(0), -2.0 / 3.0, 1e-12); });
        soft([&] { orel("(ii) Q_1", Q(), 2.0 / 3.0, 1e-12); });
        for (int n = 2; n <= 10; ++n) nm.step({0.0, 0.0});
        soft([&] { orel("(ii) Q_10", Q(), 1024.0 / 59049.0, 1e-12); });
    });
    soft_finish();
}

TEST_NOTE("c_11-4", "(S11.15): tied rigid column, one mode per direction") {
    begin("c_11-4");
    const Mesh m = build_mesh({{4.0, 36.0, 36.0, 0.3}}, settings(1.0, 1, 1.0, 1, 5.0));
    const EquationMap map = build_equation_map(m, true, true);
    const Assembly A = assemble(m, map);
    soft([&] { oint("N_z", m.nz, 4); });
    soft([&] { oint("n_eq", map.n_eq, 8); });
    soft([&] { oabs("G + kappa", 36.0 + 36.0 * kappa_over_G(0.3), 126.0, 1e-11); });
    const double theta = tf::kPi / 8.0;
    const double E[2] = {36.0, 126.0};
    double phase[2];
    for (int d = 0; d < 2; ++d) {
        const double w2 = 6.0 * E[d] * (1.0 - std::cos(theta)) / (36.0 * 1.0 * (2.0 + std::cos(theta)));
        phase[d] = 2.0 * std::atan(std::sqrt(w2) * 1.0 / 2.0);  // (S11.10), dt = 1
    }
    // Equation of level i (from the top), direction d.
    auto eq = [&](int i, int d) { return map.eq.at(2 * static_cast<std::size_t>(i * (m.nx + 1)) + d); };
    std::vector<double> u0(8, 0.0);
    for (int i = 0; i < 4; ++i)
        for (int d = 0; d < 2; ++d) u0.at(eq(i, d)) = std::cos(i * theta);
    Newmark nm(undamped(A), 1.0, u0, std::vector<double>(8, 0.0), {0.0, 0.0});
    double err = 0.0;
    int compared = 0;
    for (int n = 0; n <= 10; ++n) {
        if (n > 0) nm.step({0.0, 0.0});
        for (int i = 0; i < 4; ++i)
            for (int d = 0; d < 2; ++d, ++compared)
                err = worse(err, std::fabs(nm.u().at(eq(i, d)) - std::cos(i * theta) * std::cos(n * phase[d])));
    }
    soft([&] { oint("values compared", compared, 88); });
    soft([&] { omax("max |u - phi_i cos(n phi_d)|", err, 1e-11); });
    soft([&] { oabs("surface x, n = 10", nm.u().at(eq(0, 0)), -0.7246, 1e-4); });
    soft_finish();
}

TEST_NOTE("c_11-5", "(S11.8), (S11.9): U tied rigid, two inputs, total motion") {
    begin("c_11-5");
    const Mesh m = meshU();
    const EquationMap map = build_equation_map(m, true, true);
    const Assembly A = assemble(m, map);
    soft([&] { oint("n_eq", map.n_eq, 2); });
    soft([&] { orel("M(0,0)", entry(A.M, 0, 0), 12.0, 1e-12); });
    soft([&] { orel("M(1,1)", entry(A.M, 1, 1), 12.0, 1e-12); });
    soft([&] { orel("K(0,0)", entry(A.K, 0, 0), 36.0, 1e-12); });
    soft([&] { orel("K(1,1)", entry(A.K, 1, 1), 126.0, 1e-12); });
    vec_rel("ML", A.ML, {18.0, 18.0}, 1e-12, 0.0);
    const auto md = rigid_base_load(A, map);
    NewmarkSystem sys = undamped(A);
    for (std::size_t I = 0; I < 2; ++I) {
        sys.g0.at(I) = -md[0].at(I);
        sys.g1.at(I) = -md[1].at(I);
    }
    const std::vector<double> s0 = {1.0, 1.0}, s1 = {2.0, 2.0}, z(2, 0.0);
    const NewmarkHistory h = newmark_run(sys, 1.0, s0, s1, z, z, {0, 1});
    soft([&] { orel("a_0(0)", h.a.at(0).at(0), -1.5, 1e-12); });
    soft([&] { orel("a_0(1)", h.a.at(1).at(0), -3.0, 1e-12); });
    soft([&] { orel("a_1(0)", h.a.at(0).at(1), -3.0 / 14.0, 1e-12); });
    soft([&] { orel("a_1(1)", h.a.at(1).at(1), 39.0 / 29.0, 1e-12); });
    soft([&] { orel("v_1(0)", h.v.at(0).at(1), -6.0 / 7.0, 1e-12); });
    soft([&] { orel("v_1(1)", h.v.at(1).at(1), -24.0 / 29.0, 1e-12); });
    soft([&] { orel("u_1(0)", h.u.at(0).at(1), -3.0 / 7.0, 1e-12); });
    soft([&] { orel("u_1(1)", h.u.at(1).at(1), -12.0 / 29.0, 1e-12); });
    soft([&] { orel("total u_1(0)", total_history(h.u.at(0), {0.0, 0.5}).at(1), 1.0 / 14.0, 1e-12); });
    soft([&] { orel("total u_1(1)", total_history(h.u.at(1), {0.0, 1.0}).at(1), 17.0 / 29.0, 1e-12); });
    soft([&] { orel("total a_1(0)", total_history(h.a.at(0), s0).at(1), 11.0 / 14.0, 1e-12); });
    soft([&] { orel("total a_1(1)", total_history(h.a.at(1), s1).at(1), 97.0 / 29.0, 1e-12); });
    soft_finish();
}

TEST_NOTE("c_11-6", "(S11.1), viscous base: U tied viscous, two steps") {
    begin("c_11-6");
    const Mesh m = meshU();
    const EquationMap map = build_equation_map(m, true, false);
    const Assembly A = assemble(m, map);
    const BaseDashpot bd = base_dashpot(m, map, 3.0, 8.0, 0.4375);
    vec_rel("c_b", bd.C, {0.0, 0.0, 24.0, 72.0}, 1e-12, 1e-12);
    NewmarkSystem sys{A.M, A.K, zero_like(A.M), bd.C, bd.P[0], bd.P[1]};
    const std::vector<double> s = {0.0, 1.0, 1.0}, z(4, 0.0);
    const NewmarkHistory h = newmark_run(sys, 1.0, s, s, z, z, {0, 1, 2, 3});
    for (int I = 0; I < 4; ++I)
        soft([&] { oabs("a_0(" + std::to_string(I) + ")", h.a.at(I).at(0), 0.0, 1e-12); });
    // x: equations 0, 2
    soft([&] { orel("a_1(0)", h.a.at(0).at(1), 2.0 / 19.0, 1e-12); });
    soft([&] { orel("a_1(2)", h.a.at(2).at(1), 14.0 / 19.0, 1e-12); });
    soft([&] { orel("a_2(0)", h.a.at(0).at(2), 370.0 / 361.0, 1e-12); });
    soft([&] { orel("a_2(2)", h.a.at(2).at(2), -146.0 / 361.0, 1e-12); });
    soft([&] { orel("u_2(0)", h.u.at(0).at(2), 261.0 / 722.0, 1e-12); });
    soft([&] { orel("u_2(2)", h.u.at(2).at(2), 459.0 / 722.0, 1e-12); });
    soft([&] { orel("v_2(0)", h.v.at(0).at(2), 223.0 / 361.0, 1e-12); });
    soft([&] { orel("v_2(2)", h.v.at(2).at(2), 193.0 / 361.0, 1e-12); });
    // z: equations 1, 3
    soft([&] { orel("a_1(1)", h.a.at(1).at(1), 17.0 / 26.0, 1e-12); });
    soft([&] { orel("a_1(3)", h.a.at(3).at(1), 29.0 / 26.0, 1e-12); });
    soft([&] { orel("a_2(1)", h.a.at(1).at(2), 705.0 / 676.0, 1e-12); });
    soft([&] { orel("a_2(3)", h.a.at(3).at(2), -339.0 / 676.0, 1e-12); });
    soft_finish();
}

TEST_NOTE("c_11-7", "(S11.7) finiteness stop and argument guards") {
    begin("c_11-7");
    const NewmarkSystem sys = sdof(1.0, 0.0, 1.0, 0.0);
    const std::vector<double> u0 = {1.0}, v0 = {0.0}, z5(5, 0.0);
    auto run = [&](const NewmarkSystem& s, double dt, const std::vector<double>& s0, const std::vector<double>& s1,
                   const std::vector<double>& ui, const std::vector<int>& rec) {
        newmark_run(s, dt, s0, s1, ui, v0, rec);
    };
    throws_as<std::runtime_error>("s0 entry 2 NaN", "step 2:", [&] {
        std::vector<double> s0 = z5;
        s0[2] = NaN;
        run(sys, 1.0, s0, z5, u0, {0});
    });
    throws_as<std::runtime_error>("s0 entry 0 +inf", "step 0:", [&] {
        std::vector<double> s0 = z5;
        s0[0] = Inf;
        run(sys, 1.0, s0, z5, u0, {0});
    });
    bad_arg("dt = 0", "newmark: dt", [&] { run(sys, 0.0, z5, z5, u0, {0}); });
    bad_arg("dt = NaN", "newmark: dt", [&] { run(sys, NaN, z5, z5, u0, {0}); });
    bad_arg("C_R with 2 values", "newmark: profile", [&] {
        NewmarkSystem s = sys;
        s.C_R.val = {0.0, 0.0};
        run(s, 1.0, z5, z5, u0, {0});
    });
    bad_arg("c_b = (-1)", "newmark: c_b", [&] {
        NewmarkSystem s = sys;
        s.c_b = {-1.0};
        run(s, 1.0, z5, z5, u0, {0});
    });
    bad_arg("g_0 of length 2", "newmark: load", [&] {
        NewmarkSystem s = sys;
        s.g0 = {1.0, 1.0};
        run(s, 1.0, z5, z5, u0, {0});
    });
    bad_arg("u_0 of length 2", "newmark: initial", [&] { run(sys, 1.0, z5, z5, {1.0, 1.0}, {0}); });
    bad_arg("series lengths 5 and 4", "newmark: series",
            [&] { run(sys, 1.0, z5, std::vector<double>(4, 0.0), u0, {0}); });
    bad_arg("series lengths 1 and 1", "newmark: series",
            [&] { run(sys, 1.0, std::vector<double>(1, 0.0), std::vector<double>(1, 0.0), u0, {0}); });
    bad_arg("record entry 1", "newmark: record", [&] { run(sys, 1.0, z5, z5, u0, {1}); });
    bad_arg("M = 0", "equation 0:", [&] { run(sdof(0.0, 0.0, 1.0, 0.0), 1.0, z5, z5, u0, {0}); });
    soft_finish();
}

TEST_NOTE("c_11-8", "P1, P2: bit-identical") {
    begin("c_11-8");
    // P1
    const Skyline mats[2] = {matrix40(), assemble(meshPd()).K};
    const char* names[2] = {"c_10a-2 matrix", "Pd K"};
    for (int c = 0; c < 2; ++c)
        soft([&] {
            const Skyline& A = mats[c];
            const std::string nn = names[c];
            std::vector<double> u(A.first.size());
            for (std::size_t I = 0; I < u.size(); ++I) u[I] = 1.0 / (static_cast<double>(I) + 3.0);
            const std::vector<double> ref = multiply_reference(A, u);
            const std::vector<double> y1 = skyline_multiply(A, u);
            std::vector<double> y2(u.size(), 999.0);
            skyline_multiply(A, u, y2);
            soft([&] { ocheck(nn + ": returning form == reference", y1 == ref, "bit-identical"); });
            soft([&] { ocheck(nn + ": in-place form == reference", y2 == ref, "bit-identical"); });
        });
    // P2
    soft([&] {
        const Mesh m = meshPd();
        const EquationMap map = build_equation_map(m, true, false);
        const Assembly A = assemble(m, map);
        const Skyline Kr = assemble_rayleigh(m, map, {{0.0, 1.0}, {0.0, 1.0}});
        const Skyline Mr = assemble_rayleigh(m, map, {{1.0, 0.0}, {1.0, 0.0}});
        soft([&] { ocheck("K values == assemble_rayleigh (0, 1)", A.K.val == Kr.val, "bit-identical"); });
        soft([&] { ocheck("M values == assemble_rayleigh (1, 0)", A.M.val == Mr.val, "bit-identical"); });
        soft([&] { ocheck("K first, start equal", A.K.first == Kr.first && A.K.start == Kr.start, "bit-identical"); });
        soft([&] { ocheck("M first, start equal", A.M.first == Mr.first && A.M.start == Mr.start, "bit-identical"); });
    });
    soft_finish();
}

TEST_NOTE("c_11-9", "J3 (S11.9): rigid_base_load with the equation map, mesh C") {
    begin("c_11-9");
    const Mesh m = meshC();
    const EquationMap map = build_equation_map(m, true, true);
    const Assembly A = assemble(m, map);
    soft([&] {  // (a)
        const auto md = rigid_base_load(A, map);
        vec_rel("(a) m_0", md[0], {36.0, 0.0, 180.0, 0.0}, 1e-12, 0.0);
        vec_rel("(a) m_1", md[1], {0.0, 36.0, 0.0, 180.0}, 1e-12, 0.0);
    });
    soft([&] {  // (b)
        EquationMap b;
        b.eq = {-1, 0, 1, 2, 3, 4, 5, 6, -1, -1, -1, -1};
        b.n_eq = 7;
        const auto md = rigid_base_load(assemble(m, b), b);
        vec_rel("(b) m_0", md[0], {0.0, 18.0, 0.0, 90.0, 0.0, 90.0, 0.0}, 1e-12, 0.0);
        vec_rel("(b) m_1", md[1], {18.0, 0.0, 18.0, 0.0, 90.0, 0.0, 90.0}, 1e-12, 0.0);
    });
    bad_arg("n_eq = 3", "rigid_base_load: size", [&] {
        EquationMap bad = map;
        bad.n_eq = 3;
        rigid_base_load(A, bad);
    });
    bad_arg("eq[0] = 4", "rigid_base_load: entry", [&] {
        EquationMap bad = map;
        bad.eq.at(0) = 4;
        rigid_base_load(A, bad);
    });
    bad_arg("eq[1] = 0", "rigid_base_load: equation 0", [&] {
        EquationMap bad = map;
        bad.eq.at(1) = 0;
        rigid_base_load(A, bad);
    });
    bad_arg("eq[5] = eq[7] = -1", "rigid_base_load: equation 3", [&] {
        EquationMap bad = map;
        bad.eq.at(5) = -1;
        bad.eq.at(7) = -1;
        rigid_base_load(A, bad);
    });
    soft_finish();
}

TEST_NOTE("c_11-10", "S3 residual value, S4 guards with their messages") {
    begin("c_11-10");
    const Skyline A = matrix3();
    const std::vector<double> b = {8.0, 38.0, 73.0};
    soft([&] { orel("S3 eta", skyline_residual(A, {1.0, 2.0, 4.0}, b), 27.0 / 205.0, 1e-14); });
    soft([&] { ocheck("S3 eta with x_1 = NaN is NaN", std::isnan(skyline_residual(A, {1.0, NaN, 4.0}, b)), "exact"); });
    bad_arg("empty Skyline", "skyline_factor: n must", [] { skyline_factor(Skyline{}); });
    bad_arg("start[0] = 1", "skyline_factor: start[0]", [] {
        Skyline B = matrix3();
        B.start.at(0) = 1;
        skyline_factor(B);
    });
    bad_arg("f_1 = 2", "skyline_factor: need 0", [] {
        Skyline B = matrix3();
        B.first.at(1) = 2;
        skyline_factor(B);
    });
    bad_arg("start[2] = 2", "skyline_factor: start[J+1]", [] {
        Skyline B = matrix3();
        B.start.at(2) = 2;
        skyline_factor(B);
    });
    bad_arg("val of length 5", "skyline_factor: val must", [] {
        Skyline B = matrix3();
        B.val.resize(5);
        skyline_factor(B);
    });
    const Mesh m = meshC();
    const EquationMap map = build_equation_map(m, true, true);
    bad_arg("load on node -1", "load_vector: node", [&] { load_vector(m, map, {{-1, 0, 1.0}}); });
    bad_arg("nodal_vector with eq[0] = -2", "nodal_vector: map entry", [&] {
        EquationMap bad = map;
        bad.eq.at(0) = -2;
        nodal_vector(bad, {1.0, 2.0, 3.0, 4.0});
    });
    soft_finish();
}

int main() { return tf::run_all(); }
