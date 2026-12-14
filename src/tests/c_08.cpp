// Test c_08 (stage 8): gate IDs c_08a (rows 1-7, equation map, tied and fixed assembly, guards G1-G7) and c_08b
// (rows 1-5, viscous base, rigid-base load); one file by the gate-file convention (trailing letter dropped).
// Source of all values and tolerances: docs/math/08_boundary_conditions.md, Part A, A3 (meshes P, Pd, S, C, U, Cd).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "../assembly.hpp"
#include "../boundary.hpp"
#include "../mesh.hpp"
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
template <class F>
bool throws(F f) {
    try {
        f();
    } catch (const std::invalid_argument&) {
        return true;
    }
    return false;
}
// True iff f throws std::invalid_argument whose message begins with prefix (A2 step 5).
template <class F>
bool throws_prefix(F f, const std::string& prefix) {
    try {
        f();
    } catch (const std::invalid_argument& ex) {
        std::printf("  obs %s message \"%s\"\n", g_row, ex.what());
        return std::string(ex.what()).rfind(prefix, 0) == 0;
    }
    return false;
}

const double NaN = std::numeric_limits<double>::quiet_NaN();
const double Inf = std::numeric_limits<double>::infinity();

// Meshes P, Pd, S of stage 7.
std::vector<SoilLayer> layersP() { return {{1.0, 36.0, 36.0, 0.3}, {1.0, 144.0, 576.0, 0.25}}; }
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
MeshSettings settingsP() { return settings(1.0, 1, 2.0, 2, 5.0); }
Mesh meshP() { return build_mesh(layersP(), settingsP()); }
Mesh meshPd() {
    Mesh m = meshP();
    m.x.at(4) = 1.25;
    m.z.at(4) = 1.0;
    return m;
}
Mesh meshS() {
    const std::vector<SoilLayer> L = {{6.7056, 1886.0, 1886.0 * 203.0 * 203.0, 0.3},
                                      {7.62, 1937.0, 1937.0 * 276.8 * 276.8, 0.3},
                                      {5.4864, 1835.0, 1835.0 * 303.3 * 303.3, 0.3},
                                      {10.668, 2039.0, 2039.0 * 679.4 * 679.4, 0.3}};
    return build_mesh(L, settings(25.0, 10, 1.0, 1, 5.0));
}
// C: layers of P, b = 2. U: layer 0 of P, b = 1. Both f_max = n_lambda = n_x0 = s = 1, a_max = 5.
Mesh meshC() { return build_mesh(layersP(), settings(1.0, 1, 2.0, 1, 5.0)); }
Mesh meshU() { return build_mesh({layersP()[0]}, settings(1.0, 1, 1.0, 1, 5.0)); }
// Cd: C with node 3 at (2.5, 1.25).
Mesh meshCd() {
    Mesh m = meshC();
    m.x.at(3) = 2.5;
    m.z.at(3) = 1.25;
    return m;
}

// A_IJ read from the skyline arrays as (S7.6); 0 above the profile.
double entry(const Skyline& A, int I, int J) {
    if (I > J) std::swap(I, J);
    if (I < A.first.at(J)) return 0.0;
    return A.val.at(A.start.at(J) + static_cast<std::size_t>(I - A.first.at(J)));
}
double worse(double m, double e) { return std::isnan(e) ? e : std::fmax(m, e); }
double dot(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b.at(i);
    return s;
}
long long ll(std::size_t n) { return static_cast<long long>(n); }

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

// diag within rel tol on the listed entries (from index first_listed); unlisted entries exactly 0 (A3 gives no
// absolute limit for this row).
void check_diag(const std::string& name, const std::vector<double>& got, int n, int first_listed,
                const std::vector<double>& want) {
    soft([&] { oint("size of " + name, ll(got.size()), n); });
    for (int I = 0; I < n; ++I) {
        const int k = I - first_listed;
        const std::string what = name + "(" + std::to_string(I) + ")";
        if (k >= 0 && k < static_cast<int>(want.size()))
            soft([&] { orel(what, got.at(I), want[k], 1e-12); });
        else
            soft([&] { oabs(what + " (unlisted)", got.at(I), 0.0, 0.0); });
    }
}
}  // namespace

TEST_NOTE("c_08a-1", "equation map (S8.1): P, S") {
    begin("c_08a-1");
    soft([&] {  // P tied viscous
        const Mesh m = meshP();
        const EquationMap map = build_equation_map(m, true, false);
        soft([&] { oint("P tied n_eq", map.n_eq, 12); });
        soft([&] { oint("P tied map length", ll(map.eq.size()), 18); });
        const int want[18] = {0, 1, 2, 3, 0, 1, 4, 5, 6, 7, 4, 5, 8, 9, 10, 11, 8, 9};
        for (int q = 0; q < 18; ++q) soft([&] { oint("P tied l(" + std::to_string(q) + ")", map.eq.at(q), want[q]); });
        soft([&] {
            const std::array<int, 8> g = element_equations(m, 3);
            const int l3[8] = {6, 7, 4, 5, 8, 9, 10, 11};
            for (int a = 0; a < 8; ++a) soft([&] { oint("P tied l_3(" + std::to_string(a) + ")", map.eq.at(g[a]), l3[a]); });
        });
    });
    soft([&] {  // P tied rigid
        const EquationMap map = build_equation_map(meshP(), true, true);
        soft([&] { oint("P rigid n_eq", map.n_eq, 8); });
        soft([&] { oint("P rigid map length", ll(map.eq.size()), 18); });
        const int want[18] = {0, 1, 2, 3, 0, 1, 4, 5, 6, 7, 4, 5, -1, -1, -1, -1, -1, -1};
        for (int q = 0; q < 18; ++q) soft([&] { oint("P rigid l(" + std::to_string(q) + ")", map.eq.at(q), want[q]); });
    });
    soft([&] {  // P free viscous: l = q
        const EquationMap map = build_equation_map(meshP(), false, false);
        soft([&] { oint("P free n_eq", map.n_eq, 18); });
        soft([&] { oint("P free map length", ll(map.eq.size()), 18); });
        for (int q = 0; q < 18; ++q) soft([&] { oint("P free l(" + std::to_string(q) + ")", map.eq.at(q), q); });
    });
    for (int rigid = 0; rigid < 2; ++rigid)
        soft([&] {
            const Mesh m = meshS();
            const EquationMap map = build_equation_map(m, true, rigid == 1);
            const Assembly A = assemble(m, map);
            const std::string nn = rigid ? "S tied rigid" : "S tied";
            soft([&] { oint(nn + " n_eq", map.n_eq, rigid ? 50 : 52); });
            soft([&] { oint(nn + " stored K", ll(A.K.val.size()), rigid ? 171 : 178); });
            soft([&] { oint(nn + " stored M", ll(A.M.val.size()), rigid ? 171 : 178); });
        });
    soft_finish();
}

TEST_NOTE("c_08a-2", "G1: U tied viscous, tied pair added twice (S8.2)") {
    begin("c_08a-2");
    const Mesh m = meshU();
    const Assembly A = assemble(m, build_equation_map(m, true, false));
    check_matrix("K", A.K, 4, {{0, 0, 36.0}, {1, 1, 126.0}, {2, 2, 36.0}, {3, 3, 126.0}, {0, 2, -36.0}, {1, 3, -126.0}}, 1e-9);
    check_matrix("M", A.M, 4, {{0, 0, 12.0}, {1, 1, 12.0}, {2, 2, 12.0}, {3, 3, 12.0}, {0, 2, 6.0}, {1, 3, 6.0}}, 1e-9);
    soft_finish();
}

TEST_NOTE("c_08a-3", "(S8.10): C tied, viscous and rigid") {
    begin("c_08a-3");
    soft([&] {
        const Mesh m = meshC();
        const Assembly A = assemble(m, build_equation_map(m, true, false));
        check_matrix("K viscous", A.K, 6,
                     {{0, 0, 72.0}, {1, 1, 252.0}, {2, 2, 1224.0}, {3, 3, 3708.0}, {4, 4, 1152.0}, {5, 5, 3456.0},
                      {0, 2, -72.0}, {1, 3, -252.0}, {2, 4, -1152.0}, {3, 5, -3456.0}},
                     1e-9);
        check_matrix("M viscous", A.M, 6,
                     {{0, 0, 24.0}, {1, 1, 24.0}, {2, 2, 120.0}, {3, 3, 120.0}, {4, 4, 96.0}, {5, 5, 96.0},
                      {0, 2, 12.0}, {1, 3, 12.0}, {2, 4, 48.0}, {3, 5, 48.0}},
                     1e-9);
        soft([&] { oint("viscous stored K", ll(A.K.val.size()), 17); });
        soft([&] { oint("viscous stored M", ll(A.M.val.size()), 17); });
    });
    soft([&] {  // rigid: the leading 4 x 4
        const Mesh m = meshC();
        const Assembly A = assemble(m, build_equation_map(m, true, true));
        check_matrix("K rigid", A.K, 4,
                     {{0, 0, 72.0}, {1, 1, 252.0}, {2, 2, 1224.0}, {3, 3, 3708.0}, {0, 2, -72.0}, {1, 3, -252.0}}, 1e-9);
        check_matrix("M rigid", A.M, 4,
                     {{0, 0, 24.0}, {1, 1, 24.0}, {2, 2, 120.0}, {3, 3, 120.0}, {0, 2, 12.0}, {1, 3, 12.0}}, 1e-9);
        soft([&] { oint("rigid stored K", ll(A.K.val.size()), 10); });
        soft([&] { oint("rigid stored M", ll(A.M.val.size()), 10); });
    });
    soft_finish();
}

TEST_NOTE("c_08a-4", "rigid-body translations: C and Pd tied") {
    begin("c_08a-4");
    for (int c = 0; c < 2; ++c)
        soft([&] {
            const std::string nn = c == 0 ? " C" : " Pd";
            const Mesh m = c == 0 ? meshC() : meshPd();
            const Assembly A = assemble(m, build_equation_map(m, true, false));
            const std::size_t n = A.K.first.size();
            std::vector<double> t[2] = {std::vector<double>(n, 0.0), std::vector<double>(n, 0.0)};
            for (std::size_t I = 0; I < n; ++I) t[I % 2][I] = 1.0;
            for (int d = 0; d < 2; ++d) {
                const std::string td = "t" + std::to_string(d);
                soft([&] {
                    double worst = 0.0;
                    for (double y : skyline_multiply(A.K, t[d])) worst = worse(worst, std::fabs(y));
                    oabs("max |K " + td + "|" + nn, worst, 0.0, 1e-9);
                });
                soft([&] { oabs(td + "^T M " + td + nn, dot(t[d], skyline_multiply(A.M, t[d])), 360.0, 1e-9); });
            }
            soft([&] { oabs("t0^T M t1" + nn, dot(t[0], skyline_multiply(A.M, t[1])), 0.0, 1e-9); });
        });
    soft([&] {  // C rigid
        const Mesh m = meshC();
        const Assembly A = assemble(m, build_equation_map(m, true, true));
        const double want[2][4] = {{0.0, 0.0, 1152.0, 0.0}, {0.0, 0.0, 0.0, 3456.0}};
        const std::vector<double> t[2] = {{1.0, 0.0, 1.0, 0.0}, {0.0, 1.0, 0.0, 1.0}};
        for (int d = 0; d < 2; ++d)
            soft([&] {
                const std::vector<double> y = skyline_multiply(A.K, t[d]);
                soft([&] { oint("C rigid size of K t" + std::to_string(d), ll(y.size()), 4); });
                for (int I = 0; I < 4; ++I)
                    soft([&] {
                        oabs("C rigid (K t" + std::to_string(d) + ")(" + std::to_string(I) + ")", y.at(I), want[d][I], 1e-9);
                    });
            });
    });
    soft_finish();
}

TEST_NOTE("c_08a-5", "against dense T^T A_g T (S8.3): Pd tied viscous, rigid; Cd tied viscous") {
    begin("c_08a-5");
    // l(q) of (S8.1), written out here so that the dense reference does not use build_equation_map.
    const std::vector<int> lPv = {0, 1, 2, 3, 0, 1, 4, 5, 6, 7, 4, 5, 8, 9, 10, 11, 8, 9};
    const std::vector<int> lPr = {0, 1, 2, 3, 0, 1, 4, 5, 6, 7, 4, 5, -1, -1, -1, -1, -1, -1};
    const std::vector<int> lCv = {0, 1, 0, 1, 2, 3, 2, 3, 4, 5, 4, 5};
    const struct {
        const char* name;
        bool deformedP, rigid;
        const std::vector<int>* l;
        int neq, stored;
    } cases[3] = {{"Pd tied viscous", true, false, &lPv, 12, 62},
                  {"Pd tied rigid", true, true, &lPr, 8, 36},
                  {"Cd tied viscous", false, false, &lCv, 6, 17}};
    for (const auto& c : cases)
        soft([&] {
            const Mesh m = c.deformedP ? meshPd() : meshCd();
            const Assembly G = assemble(m);
            const Assembly A = assemble(m, build_equation_map(m, true, c.rigid));
            const std::vector<int>& l = *c.l;
            const int nq = static_cast<int>(l.size());
            const std::string nn = std::string(" ") + c.name;
            soft([&] { oint("global DOF" + nn, ll(G.K.first.size()), nq); });
            soft([&] { oint("n_eq" + nn, ll(A.K.first.size()), c.neq); });
            soft([&] { oint("stored K" + nn, ll(A.K.val.size()), c.stored); });
            soft([&] { oint("stored M" + nn, ll(A.M.val.size()), c.stored); });
            const Skyline* Sg[2] = {&G.K, &G.M};
            const Skyline* S[2] = {&A.K, &A.M};
            const char* sn[2] = {"K", "M"};
            for (int s = 0; s < 2; ++s)
                soft([&] {
                    std::vector<std::vector<double>> D(c.neq, std::vector<double>(c.neq, 0.0));
                    for (int q = 0; q < nq; ++q)
                        for (int p = 0; p < nq; ++p)
                            if (l[q] >= 0 && l[p] >= 0) D[l[q]][l[p]] += entry(*Sg[s], q, p);
                    double dmax = 0.0, emax = 0.0, outside = 0.0;
                    for (int I = 0; I < c.neq; ++I)
                        for (int J = 0; J < c.neq; ++J) {
                            dmax = std::fmax(dmax, std::fabs(D[I][J]));
                            emax = worse(emax, std::fabs(entry(*S[s], I, J) - D[I][J]));
                            if (std::min(I, J) < S[s]->first.at(std::max(I, J)))
                                outside = worse(outside, std::fabs(D[I][J]));
                        }
                    const std::string what = std::string(sn[s]) + nn;
                    soft([&] { oabs("max |skyline - dense| / max |dense| " + what, emax / dmax, 0.0, 1e-12); });
                    soft([&] { oabs("max |dense outside profile| / max |dense| " + what, outside / dmax, 0.0, 1e-12); });
                });
        });
    soft_finish();
}

TEST_NOTE("c_08a-6", "G5: rounding guard of (S7.2); G6: lumped mass of Pd") {
    begin("c_08a-6");
    soft([&] {
        const Mesh m = build_mesh({{2.1, 2000.0, 6.125e7, 0.3}}, settings(25.0, 10, 1.0, 1, 5.0));
        soft([&] { oint("G5 N_z", m.nz, 3); });
        for (int k = 0; k < m.nz; ++k)
            soft([&] {
                orel("G5 height of row " + std::to_string(k), m.z.at((k + 1) * (m.nx + 1)) - m.z.at(k * (m.nx + 1)), 0.7, 1e-12);
            });
    });
    soft([&] {
        const Assembly A = assemble(meshPd());
        soft([&] { oint("G6 n_eq", ll(A.ML.size()), 18); });
        const std::vector<double> Mone = skyline_multiply(A.M, std::vector<double>(18, 1.0));
        for (int q = 0; q < 18; ++q)
            soft([&] { orel("G6 ML(" + std::to_string(q) + ") against (M 1)", A.ML.at(q), Mone.at(q), 1e-12); });
        const struct { int q; double v; } L[5] = {{0, 9.75}, {6, 52.5}, {7, 52.5}, {10, 37.5}, {11, 37.5}};
        for (const auto& e : L) soft([&] { orel("G6 ML(" + std::to_string(e.q) + ")", A.ML.at(e.q), e.v, 1e-12); });
    });
    soft_finish();
}

TEST_NOTE("c_08a-7", "guards G2, G3, G4, G7") {
    begin("c_08a-7");
    auto build_throws = [&](const char* what, void (*change)(std::vector<SoilLayer>&, MeshSettings&)) {
        soft([&] {
            std::vector<SoilLayer> L = layersP();
            MeshSettings s = settingsP();
            change(L, s);
            ocheck(std::string("build_mesh throws ") + what, throws([&] { build_mesh(L, s); }), "throws");
        });
    };
    // G2
    build_throws("G2 f_max=1e12", [](std::vector<SoilLayer>&, MeshSettings& s) { s.f_max = 1e12; });
    build_throws("G2 s=n_x0=1e5", [](std::vector<SoilLayer>&, MeshSettings& s) { s.s = 100000, s.nx0 = 100000; });
    build_throws("G2 all G=1e-300, rho=1e300", [](std::vector<SoilLayer>& L, MeshSettings&) {
        for (SoilLayer& l : L) l.G = 1e-300, l.rho = 1e300;
    });
    // G3
    auto check_throws = [&](const char* what, void (*change)(Mesh&), const std::string& prefix) {
        soft([&] {
            Mesh m = meshP();
            change(m);
            ocheck(std::string("check_mesh throws ") + what, throws_prefix([&] { check_mesh(m); }, prefix), "throws");
        });
    };
    check_throws("G3 node index 99", [](Mesh& m) { m.elements.at(1)[2] = 99; }, "element 1:");
    check_throws("G3 node index -1", [](Mesh& m) { m.elements.at(2)[0] = -1; }, "element 2:");
    check_throws("G3 layer index 7", [](Mesh& m) { m.element_layer.at(3) = 7; }, "element 3:");
    check_throws("G3 layer map of length 3", [](Mesh& m) { m.element_layer.resize(3); }, "");
    check_throws("G3 unused extra node", [](Mesh& m) { m.x.push_back(3.0), m.z.push_back(3.0); }, "node 9:");
    // G4
    soft([&] {
        const Assembly A = assemble(meshP());
        ocheck("skyline_multiply throws G4 u of length 10",
               throws([&] { skyline_multiply(A.K, std::vector<double>(10, 1.0)); }), "throws");
    });
    // G7: layer 1
    build_throws("G7 layer 1 H=0", [](std::vector<SoilLayer>& L, MeshSettings&) { L[1].H = 0.0; });
    build_throws("G7 layer 1 rho=-1", [](std::vector<SoilLayer>& L, MeshSettings&) { L[1].rho = -1.0; });
    build_throws("G7 layer 1 G=NaN", [](std::vector<SoilLayer>& L, MeshSettings&) { L[1].G = NaN; });
    build_throws("G7 layer 1 nu=0.5", [](std::vector<SoilLayer>& L, MeshSettings&) { L[1].nu = 0.5; });
    soft_finish();
}

TEST_NOTE("c_08b-1", "(S8.5): c0, Vp, c1") {
    begin("c_08b-1");
    const struct { double nu, Vp, c1; } L[3] = {{0.3, 748.3314773547883, 1496662.954709577},
                                                {0.25, 692.8203230275509, 1385640.646055102},
                                                {0.0, 565.685424949238, 1131370.849898476}};
    for (const auto& v : L)
        soft([&] {
            const Mesh m = meshU();
            const BaseDashpot b = base_dashpot(m, build_equation_map(m, true, false), 2000.0, 400.0, v.nu);
            const std::string nn = " nu_b=" + std::to_string(v.nu);
            soft([&] { orel("c0" + nn, b.c[0], 800000.0, 1e-12); });
            soft([&] { orel("Vp_b = c1 / rho_b" + nn, b.c[1] / 2000.0, v.Vp, 1e-12); });
            soft([&] { orel("c1" + nn, b.c[1], v.c1, 1e-12); });
        });
    soft_finish();
}

TEST_NOTE("c_08b-2", "(S8.7): diagonal C_b: C tied; P tied; P free with node 7 moved") {
    begin("c_08b-2");
    const double c0 = 800000.0, c1 = 1496662.954709577;
    soft([&] {
        const Mesh m = meshC();
        const BaseDashpot b = base_dashpot(m, build_equation_map(m, true, false), 2000.0, 400.0, 0.3);
        check_diag("C_b C tied", b.C, 6, 4, {1600000.0, 2993325.909419153});
    });
    soft([&] {
        const Mesh m = meshP();
        const BaseDashpot b = base_dashpot(m, build_equation_map(m, true, false), 2000.0, 400.0, 0.3);
        check_diag("C_b P tied", b.C, 12, 8, {c0, c1, c0, c1});
    });
    soft([&] {
        Mesh m = meshP();
        m.x.at(7) = 0.5;
        m.z.at(7) = 2.0;
        const BaseDashpot b = base_dashpot(m, build_equation_map(m, false, false), 2000.0, 400.0, 0.3);
        check_diag("C_b P free", b.C, 18, 12, {0.25 * c0, 0.25 * c1, c0, c1, 0.75 * c0, 0.75 * c1});
    });
    soft_finish();
}

TEST_NOTE("c_08b-3", "load of (S8.8): U tied") {
    begin("c_08b-3");
    const Mesh m = meshU();
    const BaseDashpot b = base_dashpot(m, build_equation_map(m, true, false), 2000.0, 400.0, 0.3);
    const double v[2][2] = {{0.01, 0.0}, {0.0, 0.01}};
    const std::vector<double> want[2] = {{0.0, 0.0, 8000.0, 0.0}, {0.0, 0.0, 0.0, 14966.62954709577}};
    for (int c = 0; c < 2; ++c)
        soft([&] {
            soft([&] { oint("size of P0", ll(b.P[0].size()), 4); });
            soft([&] { oint("size of P1", ll(b.P[1].size()), 4); });
            for (int I = 0; I < 4; ++I)
                soft([&] {
                    const double load = b.P[0].at(I) * v[c][0] + b.P[1].at(I) * v[c][1];
                    const std::string what = "load case " + std::to_string(c) + " (" + std::to_string(I) + ")";
                    if (want[c][I] != 0.0)
                        orel(what, load, want[c][I], 1e-12);
                    else
                        oabs(what, load, 0.0, 0.0);
                });
        });
    soft_finish();
}

TEST_NOTE("c_08b-4", "(S8.9): rigid-base load, C and the 1D column") {
    begin("c_08b-4");
    // rel 1e-12 for nonzero values, abs 1e-9 for zeros.
    auto vec = [&](const std::string& name, const std::vector<double>& got, const std::vector<double>& want) {
        soft([&] { oint("size of " + name, ll(got.size()), ll(want.size())); });
        for (std::size_t I = 0; I < want.size(); ++I)
            soft([&] {
                const std::string what = name + "(" + std::to_string(I) + ")";
                if (want[I] != 0.0)
                    orel(what, got.at(I), want[I], 1e-12);
                else
                    oabs(what, got.at(I), 0.0, 1e-9);
            });
    };
    soft([&] {
        const Mesh m = meshC();
        const auto md = rigid_base_load(assemble(m, build_equation_map(m, true, true)));
        vec("C m0", md[0], {36.0, 0.0, 180.0, 0.0});
        vec("C m1", md[1], {0.0, 36.0, 0.0, 180.0});
    });
    soft([&] {
        const Mesh m = build_mesh({{10.0, 2000.0, 8e7, 0.3}}, settings(4.0, 10, 1.0, 1, 10.0));
        const Assembly A = assemble(m, build_equation_map(m, true, true));
        const auto md = rigid_base_load(A);
        vec("column m0", md[0], {5000.0, 0.0, 10000.0, 0.0});
        vec("column K u", skyline_multiply(A.K, {-1.25e-3, 0.0, -9.375e-4, 0.0}), {-5000.0, 0.0, -10000.0, 0.0});
    });
    soft_finish();
}

TEST_NOTE("c_08b-5", "base_dashpot input checks on U") {
    begin("c_08b-5");
    const Mesh m = meshU();
    const EquationMap map = build_equation_map(m, true, false);
    const struct { const char* what; double rho, Vs, nu; } L[7] = {
        {"rho_b=0", 0.0, 400.0, 0.3},     {"rho_b=NaN", NaN, 400.0, 0.3},    {"Vs_b=-1", 2000.0, -1.0, 0.3},
        {"Vs_b=inf", 2000.0, Inf, 0.3},   {"nu_b=-0.1", 2000.0, 400.0, -0.1}, {"nu_b=0.5", 2000.0, 400.0, 0.5},
        {"nu_b=NaN", 2000.0, 400.0, NaN}};
    for (const auto& c : L)
        soft([&] {
            ocheck(std::string("base_dashpot throws ") + c.what,
                   throws([&] { base_dashpot(m, map, c.rho, c.Vs, c.nu); }), "throws");
        });
    soft([&] {
        const EquationMap rigid = build_equation_map(m, true, true);
        ocheck("base_dashpot throws rigid map", throws([&] { base_dashpot(m, rigid, 2000.0, 400.0, 0.3); }), "throws");
    });
    soft([&] {
        Mesh tilted = meshU();
        tilted.z.at(3) = 1.1;
        ocheck("base_dashpot throws node 3 at z=1.1", throws([&] { base_dashpot(tilted, map, 2000.0, 400.0, 0.3); }),
               "throws");
    });
    soft_finish();
}

int main() { return tf::run_all(); }
