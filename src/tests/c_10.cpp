// Test c_10 (stage 10): gate IDs c_10a (rows 1-5, skyline LDL^T, pivot stop, input checks) and c_10b (rows 1-5,
// 1D recurrence, static solve, J1, F4, guards); one file by the gate-file convention (trailing letter dropped).
// Source of all values and limits: docs/math/10_skyline_solver.md, Part A, A3 (meshes P, Pd, C, U, L).
// Rows c_10b-1 (ii): the 1D recurrences (5.1), (5.2) of input/reference_1d/05_tridiagonal_solvers.md, as A3 states.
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
#include "../rayleigh2d.hpp"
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
// Sub-case: f must throw std::invalid_argument.
template <class F>
void must_throw(const std::string& what, F f) {
    soft([&] {
        bool thrown = false;
        try {
            f();
        } catch (const std::invalid_argument& ex) {
            std::printf("  obs %s message \"%s\"\n", g_row, ex.what());
            thrown = true;
        }
        ocheck("throws " + what, thrown, "throws");
    });
}
// Sub-case: skyline_factor(A) must throw, with a message that begins with prefix and names the pivot (A2 step 1).
void pivot_throw(const std::string& what, const Skyline& A, const std::string& prefix) {
    soft([&] {
        std::string msg;
        try {
            skyline_factor(A);
        } catch (const std::invalid_argument& ex) {
            msg = ex.what();
        }
        std::printf("  obs %s %s message \"%s\"\n", g_row, what.c_str(), msg.c_str());
        ocheck(what + " throws, message begins \"" + prefix + "\"", msg.rfind(prefix, 0) == 0, "throws");
        ocheck(what + " message says the pivot text",
               msg.find("pivot not positive (unused equation or unsupported structure)") != std::string::npos, "exact");
    });
}

const double NaN = std::numeric_limits<double>::quiet_NaN();
const double Inf = std::numeric_limits<double>::infinity();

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
// P, Pd of stage 7; C, U of stage 8.
std::vector<SoilLayer> layersP() { return {{1.0, 36.0, 36.0, 0.3}, {1.0, 144.0, 576.0, 0.25}}; }
Mesh meshPd() {
    Mesh m = build_mesh(layersP(), settings(1.0, 1, 2.0, 2, 5.0));
    m.x.at(4) = 1.25;
    m.z.at(4) = 1.0;
    return m;
}
Mesh meshC() { return build_mesh(layersP(), settings(1.0, 1, 2.0, 1, 5.0)); }
Mesh meshU() { return build_mesh({layersP()[0]}, settings(1.0, 1, 1.0, 1, 5.0)); }
// L: layers of c_09-1.
std::vector<SoilLayer> layersL() { return {{6.0, 1800.0, 1800.0 * 150.0 * 150.0, 0.3}, {4.0, 2000.0, 2000.0 * 400.0 * 400.0, 0.3}}; }

// A_IJ read from the skyline arrays as (S7.6); 0 above the profile.
double entry(const Skyline& A, int I, int J) {
    if (I > J) std::swap(I, J);
    if (I < A.first.at(J)) return 0.0;
    return A.val.at(A.start.at(J) + static_cast<std::size_t>(I - A.first.at(J)));
}
double worse(double m, double e) { return std::isnan(e) ? e : std::fmax(m, e); }
long long ll(std::size_t n) { return static_cast<long long>(n); }

// The matrix of c_10a-1.
Skyline matrix3() { return Skyline{{0, 0, 0}, {0, 1, 3, 6}, {4.0, 8.0, 18.0, -4.0, -2.0, 27.0}}; }
// Symmetric 2 x 2 matrix [a00, a01, a11].
Skyline matrix2(double a00, double a01, double a11) { return Skyline{{0, 0}, {0, 1, 3}, {a00, a01, a11}}; }

// Vector against expected values, absolute limit.
void vec_abs(const std::string& name, const std::vector<double>& got, const std::vector<double>& want, double tol) {
    soft([&] { oint("size of " + name, ll(got.size()), ll(want.size())); });
    for (std::size_t I = 0; I < want.size(); ++I)
        soft([&] { oabs(name + "(" + std::to_string(I) + ")", got.at(I), want[I], tol); });
}
// Vector against expected values, relative limit; an expected 0 must be met exactly.
void vec_rel(const std::string& name, const std::vector<double>& got, const std::vector<double>& want, double tol) {
    soft([&] { oint("size of " + name, ll(got.size()), ll(want.size())); });
    for (std::size_t I = 0; I < want.size(); ++I)
        soft([&] {
            const std::string what = name + "(" + std::to_string(I) + ")";
            if (want[I] != 0.0)
                orel(what, got.at(I), want[I], tol);
            else
                oabs(what, got.at(I), 0.0, 0.0);
        });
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

TEST_NOTE("c_10a-1", "(S10.1)-(S10.7): 3 x 3, factor, y, z, two right sides") {
    begin("c_10a-1");
    const Skyline A = matrix3();
    const SkylineFactor F = skyline_factor(A);
    vec_abs("factor val", F.UD.val, {4.0, 2.0, 2.0, -1.0, 3.0, 5.0}, 1e-13);
    soft([&] { ocheck("factor has the profile of A", F.UD.first == A.first && F.UD.start == A.start, "exact"); });
    const std::vector<double> b = {8.0, 38.0, 73.0};
    soft([&] {  // y, z formed here from the factor by (S10.5)
        std::vector<double> y(3, 0.0), z(3, 0.0);
        for (int J = 0; J < 3; ++J) {
            y[J] = b[J];
            for (int I = F.UD.first.at(J); I < J; ++I) y[J] -= entry(F.UD, I, J) * y[I];
            z[J] = y[J] / entry(F.UD, J, J);
        }
        vec_abs("y", y, {8.0, 22.0, 15.0}, 1e-13);
        vec_abs("z", z, {2.0, 11.0, 3.0}, 1e-13);
    });
    soft([&] {
        const std::vector<double> x = skyline_solve(F, b);
        vec_abs("x", x, {1.0, 2.0, 3.0}, 1e-13);
        soft([&] { omax("eta", skyline_residual(A, x, b), 1e-15); });
    });
    soft([&] {  // same factor
        const std::vector<double> b2 = {4.0, 8.0, -4.0};
        const std::vector<double> x = skyline_solve(F, b2);
        vec_abs("second x", x, {1.0, 0.0, 0.0}, 1e-13);
        soft([&] { omax("second eta", skyline_residual(A, x, b2), 1e-15); });
    });
    soft_finish();
}

TEST_NOTE("c_10a-2", "generated n = 40 against x*, dense Gauss elimination and U^T D U") {
    begin("c_10a-2");
    const int n = 40;
    std::vector<std::vector<double>> D(n, std::vector<double>(n, 0.0));  // dense A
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
    std::vector<double> xs(n), b(n, 0.0);
    for (int I = 0; I < n; ++I) xs[I] = ((5 * I) % 11) - 5;
    for (int I = 0; I < n; ++I)
        for (int J = 0; J < n; ++J) b[I] += D[I][J] * xs[J];
    // Dense Gauss elimination (no pivoting; A is SPD).
    std::vector<std::vector<double>> G = D;
    std::vector<double> g = b;
    for (int K = 0; K < n; ++K)
        for (int I = K + 1; I < n; ++I) {
            const double m = G[I][K] / G[K][K];
            for (int J = K; J < n; ++J) G[I][J] -= m * G[K][J];
            g[I] -= m * g[K];
        }
    std::vector<double> xg(n);
    for (int I = n - 1; I >= 0; --I) {
        double s = g[I];
        for (int J = I + 1; J < n; ++J) s -= G[I][J] * xg[J];
        xg[I] = s / G[I][I];
    }

    const SkylineFactor F = skyline_factor(A);
    const std::vector<double> x = skyline_solve(F, b);
    soft([&] { oint("size of x", ll(x.size()), n); });
    soft([&] {
        double e1 = 0.0, e2 = 0.0;
        for (int I = 0; I < n; ++I) {
            e1 = worse(e1, std::fabs(x.at(I) - xs[I]));
            e2 = worse(e2, std::fabs(x.at(I) - xg[I]));
        }
        soft([&] { omax("max |x - x*|", e1, 1e-11); });
        soft([&] { omax("max |x - dense Gauss|", e2, 1e-11); });
    });
    soft([&] {
        double err = 0.0;
        int count = 0;
        for (int I = 0; I < n; ++I)
            for (int J = 0; J < n; ++J, ++count) {
                double s = 0.0;  // (U^T D U)_IJ = sum_K U_KI D_K U_KJ, U unit upper triangular
                for (int K = 0; K <= std::min(I, J); ++K) {
                    const double uki = (K == I) ? 1.0 : entry(F.UD, K, I);
                    const double ukj = (K == J) ? 1.0 : entry(F.UD, K, J);
                    s += uki * entry(F.UD, K, K) * ukj;
                }
                err = worse(err, std::fabs(s - D[I][J]));
            }
        soft([&] { oint("entries compared", count, 1600); });
        soft([&] { omax("max |U^T D U - A|", err, 1e-11); });
    });
    soft([&] { omax("eta", skyline_residual(A, x, b), 1e-14); });
    soft_finish();
}

TEST_NOTE("c_10a-3", "pivot stop (S10.4)") {
    begin("c_10a-3");
    pivot_throw("(i) [1,1,1]", matrix2(1.0, 1.0, 1.0), "equation 1:");
    pivot_throw("(ii) [1,2,1]", matrix2(1.0, 2.0, 1.0), "equation 1:");
    pivot_throw("(iii) [4,8,NaN]", matrix2(4.0, 8.0, NaN), "equation 1:");
    pivot_throw("(iv) [1,1,1+2^-44]", matrix2(1.0, 1.0, 1.0 + std::ldexp(1.0, -44)), "equation 1:");
    soft([&] {
        const SkylineFactor F = skyline_factor(matrix2(1.0, 1.0, 1.0 + std::ldexp(1.0, -30)));
        orel("(v) D_1", entry(F.UD, 1, 1), std::ldexp(1.0, -30), 1e-12);
    });
    soft([&] {
        const Mesh m = meshU();
        pivot_throw("(vi) U tied viscous", assemble(m, build_equation_map(m, true, false)).K, "equation 2:");
    });
    soft([&] {
        const Mesh m = meshC();
        EquationMap map = build_equation_map(m, true, true);
        map.n_eq = 5;
        pivot_throw("(vii) C tied rigid, n_eq = 5", assemble(m, map).K, "equation 4:");
    });
    soft_finish();
}

TEST_NOTE("c_10a-4", "input checks of A2 steps 1-4") {
    begin("c_10a-4");
    must_throw("start of length 3", [] {
        Skyline A = matrix3();
        A.start.resize(3);
        skyline_factor(A);
    });
    must_throw("f_1 = 2", [] {
        Skyline A = matrix3();
        A.first.at(1) = 2;
        skyline_factor(A);
    });
    must_throw("f_0 = -1", [] {
        Skyline A = matrix3();
        A.first.at(0) = -1;
        skyline_factor(A);
    });
    must_throw("val of length 5", [] {
        Skyline A = matrix3();
        A.val.resize(5);
        skyline_factor(A);
    });
    soft([&] {
        const Skyline A = matrix3();
        const SkylineFactor F = skyline_factor(A);
        must_throw("b of length 2 (solve)", [&] { skyline_solve(F, {1.0, 2.0}); });
        must_throw("b of length 2 (residual)", [&] { skyline_residual(A, {1.0, 2.0, 3.0}, {1.0, 2.0}); });
    });
    soft([&] {
        const Mesh m = meshC();
        const EquationMap map = build_equation_map(m, true, true);
        must_throw("load on node 6", [&] { load_vector(m, map, {{6, 0, 1.0}}); });
        must_throw("load with d = 2", [&] { load_vector(m, map, {{0, 2, 1.0}}); });
        must_throw("load with value NaN", [&] { load_vector(m, map, {{0, 0, NaN}}); });
        must_throw("nodal_vector with 3 entries", [&] { nodal_vector(map, {1.0, 2.0, 3.0}); });
    });
    soft_finish();
}

TEST_NOTE("c_10a-5", "J2: untested input checks, U tied viscous") {
    begin("c_10a-5");
    const Mesh m = meshU();
    const EquationMap map = build_equation_map(m, true, false);
    must_throw("map of length 6", [&] {
        EquationMap bad = map;
        bad.eq.resize(6);
        check_equation_map(m, bad);
    });
    must_throw("map entry 4", [&] {
        EquationMap bad = map;
        bad.eq.at(0) = 4;
        check_equation_map(m, bad);
    });
    must_throw("map entry -2", [&] {
        EquationMap bad = map;
        bad.eq.at(0) = -2;
        check_equation_map(m, bad);
    });
    must_throw("builder with nx = 0", [&] {
        Mesh bad = m;
        bad.nx = 0;
        build_equation_map(bad, true, false);
    });
    must_throw("builder with nz = 0", [&] {
        Mesh bad = m;
        bad.nz = 0;
        build_equation_map(bad, true, false);
    });
    must_throw("builder with nx = 2", [&] {
        Mesh bad = m;
        bad.nx = 2;
        build_equation_map(bad, true, false);
    });
    must_throw("base_dashpot with x_3 = 0 (not increasing)", [&] {
        Mesh bad = m;
        bad.x.at(3) = 0.0;
        base_dashpot(bad, map, 2000.0, 400.0, 0.3);
    });
    must_throw("check_mesh with 3 entries in z", [&] {
        Mesh bad = m;
        bad.z.resize(3);
        check_mesh(bad);
    });
    must_throw("build_mesh on P with n_x0 = 3333333", [] {
        build_mesh(layersP(), settings(1.0, 1, 2.0, 3333333, 5.0));
    });
    soft_finish();
}

TEST_NOTE("c_10b-1", "one entry above the diagonal: 1D 05-b and 1D (5.1), (5.2)") {
    begin("c_10b-1");
    // Skyline of a tridiagonal matrix: diagonal a, off-diagonal c.
    auto tridiag = [](const std::vector<double>& a, const std::vector<double>& c) {
        Skyline A;
        A.start.assign(1, 0);
        for (int J = 0; J < static_cast<int>(a.size()); ++J) {
            A.first.push_back(J == 0 ? 0 : J - 1);
            if (J > 0) A.val.push_back(c[J - 1]);
            A.val.push_back(a[J]);
            A.start.push_back(A.val.size());
        }
        return A;
    };
    soft([&] {  // (i)
        const Skyline A = tridiag({2.0, 2.0, 2.0}, {-1.0, -1.0});
        const SkylineFactor F = skyline_factor(A);
        soft([&] { oabs("(i) D_0", entry(F.UD, 0, 0), 2.0, 1e-15); });
        soft([&] { oabs("(i) D_1", entry(F.UD, 1, 1), 3.0 / 2.0, 1e-15); });
        soft([&] { oabs("(i) D_2", entry(F.UD, 2, 2), 4.0 / 3.0, 1e-15); });
        soft([&] { oabs("(i) U_01", entry(F.UD, 0, 1), -1.0 / 2.0, 1e-15); });
        soft([&] { oabs("(i) U_12", entry(F.UD, 1, 2), -2.0 / 3.0, 1e-15); });
        vec_abs("(i) x", skyline_solve(F, {1.0, 0.0, 0.0}), {3.0 / 4.0, 1.0 / 2.0, 1.0 / 4.0}, 1e-15);
    });
    soft([&] {  // (ii)
        const int n = 50;
        std::vector<double> a(n), c(n - 1), r(n);
        for (int i = 0; i < n; ++i) a[i] = 3.0 + (i % 4);
        for (int i = 0; i < n - 1; ++i) c[i] = -1.0 - (i % 3) / 4.0;
        for (int i = 0; i < n; ++i) r[i] = (i % 7) - 3;
        // 1D (5.1)
        std::vector<double> d(n), l(n - 1);
        d[0] = a[0];
        for (int i = 1; i < n; ++i) {
            l[i - 1] = c[i - 1] / d[i - 1];
            d[i] = a[i] - l[i - 1] * c[i - 1];
        }
        // 1D (5.2)
        std::vector<double> y(n), x(n);
        y[0] = r[0];
        for (int i = 1; i < n; ++i) y[i] = r[i] - l[i - 1] * y[i - 1];
        x[n - 1] = y[n - 1] / d[n - 1];
        for (int i = n - 2; i >= 0; --i) x[i] = y[i] / d[i] - l[i] * x[i + 1];

        const SkylineFactor F = skyline_factor(tridiag(a, c));
        for (int i = 0; i < n; ++i)
            soft([&] { orel("(ii) D_" + std::to_string(i), entry(F.UD, i, i), d[i], 1e-13); });
        for (int i = 0; i < n - 1; ++i)
            soft([&] { orel("(ii) U_" + std::to_string(i) + "," + std::to_string(i + 1), entry(F.UD, i, i + 1), l[i], 1e-13); });
        vec_rel("(ii) x", skyline_solve(F, r), x, 1e-13);
    });
    soft_finish();
}

TEST_NOTE("c_10b-2", "(S10.8), (S10.9): static, C tied rigid") {
    begin("c_10b-2");
    const Mesh m = meshC();
    const EquationMap map = build_equation_map(m, true, true);
    const Assembly A = assemble(m, map);
    const std::vector<double> F =
        load_vector(m, map, {{0, 0, 36.0}, {1, 0, 36.0}, {0, 1, 126.0}, {1, 1, 126.0}, {4, 0, 999.0}});
    vec_abs("F", F, {72.0, 252.0, 0.0, 0.0}, 0.0);
    const std::vector<double> u = skyline_solve(skyline_factor(A.K), F);
    vec_rel("u_hat", u, {17.0 / 16.0, 103.0 / 96.0, 1.0 / 16.0, 7.0 / 96.0}, 1e-12);
    soft([&] {
        vec_rel("nodal u", nodal_vector(map, u),
                {17.0 / 16.0, 103.0 / 96.0, 17.0 / 16.0, 103.0 / 96.0, 1.0 / 16.0, 7.0 / 96.0, 1.0 / 16.0, 7.0 / 96.0, 0.0,
                 0.0, 0.0, 0.0},
                1e-12);
    });
    soft([&] { omax("eta", skyline_residual(A.K, u, F), 1e-14); });
    soft_finish();
}

TEST_NOTE("c_10b-3", "J1: row-side fixed-DOF skip, hand map on C with the top row fixed") {
    begin("c_10b-3");
    const Mesh m = meshC();
    EquationMap map;
    map.eq = {-1, -1, -1, -1, 0, 1, 0, 1, 2, 3, 2, 3};
    map.n_eq = 4;
    const Assembly A = assemble(m, map);
    soft([&] { oint("stored K", ll(A.K.val.size()), 10); });
    soft([&] { oint("stored M", ll(A.M.val.size()), 10); });
    check_matrix("K", A.K, 4,
                 {{0, 0, 1224.0}, {1, 1, 3708.0}, {2, 2, 1152.0}, {3, 3, 3456.0}, {0, 2, -1152.0}, {1, 3, -3456.0}}, 1e-9);
    check_matrix("M", A.M, 4, {{0, 0, 120.0}, {1, 1, 120.0}, {2, 2, 96.0}, {3, 3, 96.0}, {0, 2, 48.0}, {1, 3, 48.0}}, 1e-9);
    vec_abs("ML", A.ML, {180.0, 180.0, 144.0, 144.0}, 1e-9);
    soft([&] {
        const std::vector<double> F = load_vector(m, map, {{4, 0, 36.0}, {5, 0, 36.0}, {4, 1, 126.0}, {5, 1, 126.0}});
        const std::vector<double> u = skyline_solve(skyline_factor(A.K), F);
        vec_rel("u_hat", u, {1.0, 1.0, 17.0 / 16.0, 103.0 / 96.0}, 1e-12);
        soft([&] {
            const std::vector<double> un = nodal_vector(map, u);
            soft([&] { oint("size of nodal u", ll(un.size()), 12); });
            for (int q = 0; q < 4; ++q)  // nodes 0, 1
                soft([&] { oabs("nodal u(" + std::to_string(q) + ")", un.at(q), 0.0, 0.0); });
        });
    });
    soft_finish();
}

TEST_NOTE("c_10b-4", "F4: nearly incompressible Pd, sides free, base rigid") {
    begin("c_10b-4");
    const double nus[2] = {0.4999, 0.4999999};
    for (int c = 0; c < 2; ++c)
        soft([&] {
            const std::string nn = c == 0 ? " nu=0.4999" : " nu=0.4999999";
            Mesh m = meshPd();
            m.layers.at(0).nu = nus[c];
            m.layers.at(1).nu = nus[c];
            const Assembly A = assemble(m, build_equation_map(m, false, true));
            soft([&] { oint("n_eq" + nn, ll(A.K.first.size()), 12); });
            std::vector<double> xs(A.K.first.size());
            for (std::size_t I = 0; I < xs.size(); ++I) xs[I] = static_cast<double>(I) + 1.0;
            const std::vector<double> b = skyline_multiply(A.K, xs);
            const std::vector<double> x = skyline_solve(skyline_factor(A.K), b);
            soft([&] { omax("eta" + nn, skyline_residual(A.K, x, b), 1e-13); });
            double err = 0.0;
            for (std::size_t I = 0; I < xs.size(); ++I) err = worse(err, std::fabs(x.at(I) - xs[I]));
            if (c == 0)
                soft([&] { omax("max |x - x*|" + nn, err, 1e-6); });
            else
                std::printf("  obs %s max |x - x*|%s %.3g (information, no limit)\n", g_row, nn.c_str(), err);
        });
    soft_finish();
}

TEST_NOTE("c_10b-5", "guards J4, R2, R4 and anchor cap R3") {
    begin("c_10b-5");
    // J4
    soft([&] {
        const Mesh m = meshU();
        const EquationMap map = build_equation_map(m, true, false);
        must_throw("J4 base_dashpot with x_3 = +inf", [&] {
            Mesh bad = m;
            bad.x.at(3) = Inf;
            base_dashpot(bad, map, 2000.0, 400.0, 0.3);
        });
        must_throw("J4 base_dashpot with x_2 = -inf", [&] {
            Mesh bad = m;
            bad.x.at(2) = -Inf;
            base_dashpot(bad, map, 2000.0, 400.0, 0.3);
        });
        must_throw("J4 base_dashpot with rho_b = Vs_b = 1e200", [&] { base_dashpot(m, map, 1e200, 1e200, 0.3); });
    });
    // R2
    for (int j = 0; j < 2; ++j)
        must_throw("R2 rayleigh_layers with G, rho of layer " + std::to_string(j) + " negated", [j] {
            std::vector<SoilLayer> L = layersP();
            L.at(j).G = -L.at(j).G;
            L.at(j).rho = -L.at(j).rho;
            rayleigh_layers(L, {0.05, 0.02}, 1.0);
        });
    // R4: layer 0 coefficients (0.5, 0.25), tied viscous map, as in c_09-6.
    soft([&] {
        const Mesh m = meshC();
        const EquationMap map = build_equation_map(m, true, false);
        must_throw("R4 assemble_rayleigh with beta_1 = -0.001",
                   [&] { assemble_rayleigh(m, map, {{0.5, 0.25}, {0.5, -0.001}}); });
        must_throw("R4 assemble_rayleigh with beta_1 = inf", [&] { assemble_rayleigh(m, map, {{0.5, 0.25}, {0.5, Inf}}); });
    });
    // R3
    soft([&] {
        const RayleighLayers r = rayleigh_layers(layersL(), {0.05, 0.02}, 12.0);
        soft([&] { orel("R3 f_A", r.anchors.fA, 5.0, 1e-12); });
        soft([&] { orel("R3 f_B", r.anchors.fB, 12.0, 1e-12); });
        soft([&] { oint("R3 number of coefficient pairs", ll(r.coef.size()), 2); });
        soft([&] { orel("R3 alpha(0)", r.coef.at(0).alpha, 2.217594814298678, 1e-12); });
        soft([&] { orel("R3 alpha(1)", r.coef.at(1).alpha, 0.8870379257194712, 1e-12); });
        soft([&] { orel("R3 beta(0)", r.coef.at(0).beta, 9.362055475993844e-4, 1e-12); });
        soft([&] { orel("R3 beta(1)", r.coef.at(1).beta, 3.744822190397538e-4, 1e-12); });
    });
    soft_finish();
}

int main() { return tf::run_all(); }
