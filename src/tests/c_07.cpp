// Test c_07 (stage 7): gate IDs c_07a (rows 1-6, mesh, element check, identities) and c_07b (rows 1-5, numbering,
// skyline, assembled entries); one file by the gate-file convention (trailing letter dropped).
// Source of all values and tolerances: docs/math/07_mesh_and_assembly.md, Part A, A3 (meshes P, Pd, S; element X).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "../assembly.hpp"
#include "../mesh.hpp"
#include "../q4_element.hpp"
#include "../q4_matrices.hpp"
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
// True iff f throws std::invalid_argument whose message begins "element <e>:" (A2 step 2).
template <class F>
bool throws_element(F f, int e) {
    try {
        f();
    } catch (const std::invalid_argument& ex) {
        std::printf("  obs %s message \"%s\"\n", g_row, ex.what());
        return std::string(ex.what()).rfind("element " + std::to_string(e) + ":", 0) == 0;
    }
    return false;
}

using V4 = std::array<double, 4>;
const double NaN = std::numeric_limits<double>::quiet_NaN();

// Mesh P (A3).
std::vector<SoilLayer> layersP() { return {{1.0, 36.0, 36.0, 0.3}, {1.0, 144.0, 576.0, 0.25}}; }
MeshSettings settingsP() {
    MeshSettings s{};
    s.f_max = 1.0;
    s.n_lambda = 1;
    s.s = 1;
    s.b = 2.0;
    s.nx0 = 2;
    s.a_max = 5.0;
    return s;
}
Mesh meshP() { return build_mesh(layersP(), settingsP()); }
// Mesh Pd (A3): P with node 4 moved to (1.25, 1).
Mesh meshPd() {
    Mesh m = meshP();
    m.x.at(4) = 1.25;
    m.z.at(4) = 1.0;
    return m;
}
// Mesh S (A3, site layers, G = rho Vs^2). A3 gives no a_max for S; 5 (decision D3) is used.
Mesh meshS() {
    const std::vector<SoilLayer> L = {{6.7056, 1886.0, 1886.0 * 203.0 * 203.0, 0.3},
                                      {7.62, 1937.0, 1937.0 * 276.8 * 276.8, 0.3},
                                      {5.4864, 1835.0, 1835.0 * 303.3 * 303.3, 0.3},
                                      {10.668, 2039.0, 2039.0 * 679.4 * 679.4, 0.3}};
    MeshSettings s{};
    s.f_max = 25.0;
    s.n_lambda = 10;
    s.s = 1;
    s.b = 1.0;
    s.nx0 = 1;
    s.a_max = 5.0;
    return build_mesh(L, s);
}

// Number of element rows belonging to layer j.
int rows_in_layer(const Mesh& m, int j) {
    int n = 0;
    for (int k = 0; k < m.nz; ++k)
        if (m.element_layer.at(k * m.nx) == j) ++n;
    return n;
}
double row_depth(const Mesh& m, int k) { return m.z.at(k * (m.nx + 1)); }

// A_IJ read from the skyline arrays as (S7.6); 0 above the profile.
double entry(const Skyline& A, int I, int J) {
    if (I > J) std::swap(I, J);
    if (I < A.first.at(J)) return 0.0;
    return A.val.at(A.start.at(J) + static_cast<std::size_t>(I - A.first.at(J)));
}

double max_abs(const std::vector<double>& v) {
    double m = 0.0;
    for (double x : v) m = std::isnan(x) ? x : std::fmax(m, std::fabs(x));
    return m;
}
double dot(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b.at(i);
    return s;
}

// Hand-built two-element mesh with 8 separate nodes, layer-0 values of P, a_max = 5.
Mesh two_elements(const V4& x0, const V4& z0, const V4& x1, const V4& z1) {
    Mesh m;
    for (int i = 0; i < 4; ++i) m.x.push_back(x0[i]), m.z.push_back(z0[i]);
    for (int i = 0; i < 4; ++i) m.x.push_back(x1[i]), m.z.push_back(z1[i]);
    m.elements = {{0, 1, 2, 3}, {4, 5, 6, 7}};
    m.element_layer = {0, 0};
    m.layers = {{1.0, 36.0, 36.0, 0.3}};
    m.nx = 1;
    m.nz = 2;
    m.a_max = 5.0;
    return m;
}
}  // namespace

TEST_NOTE("c_07a-1", "rows per layer (S7.2), depths, s = 1, 2") {
    begin("c_07a-1");
    const std::vector<SoilLayer> L = {{6.0, 2000.0, 2000.0 * 150.0 * 150.0, 0.3}, {4.0, 2000.0, 2000.0 * 400.0 * 400.0, 0.3}};
    MeshSettings s{};
    s.f_max = 25.0;
    s.n_lambda = 10;
    s.s = 1;
    s.b = 1.0;
    s.nx0 = 1;
    s.a_max = 5.0;  // not given by the row; build_mesh does not use it beyond its range check
    const Mesh m = build_mesh(L, s);
    soft([&] { oint("n_0 s=1", rows_in_layer(m, 0), 10); });
    soft([&] { oint("n_1 s=1", rows_in_layer(m, 1), 3); });
    soft([&] { oint("N_z s=1", m.nz, 13); });
    const double h[2] = {0.6, 1.33333333333333};
    for (int j = 0; j < 2; ++j) {
        soft([&] {
            double worst = 0.0;
            int count = 0;
            for (int k = 0; k < m.nz; ++k)
                if (m.element_layer.at(k * m.nx) == j) {
                    const double e = std::fabs((row_depth(m, k + 1) - row_depth(m, k)) - h[j]);
                    worst = std::fmax(worst, e);
                    ++count;
                }
            CHECK(count > 0);
            oabs("max |row height - h_" + std::to_string(j) + "|", worst, 0.0, 1e-12);
        });
    }
    soft([&] { oabs("interface z (row 10)", row_depth(m, 10), 6.0, 1e-12); });
    soft([&] { oabs("bottom z", row_depth(m, m.nz), 10.0, 1e-12); });
    soft([&] { oabs("z_11", row_depth(m, 11), 7.33333333333333, 1e-12); });
    s.s = 2;
    const Mesh m2 = build_mesh(L, s);
    soft([&] { oint("n_0 s=2", rows_in_layer(m2, 0), 20); });
    soft([&] { oint("n_1 s=2", rows_in_layer(m2, 1), 6); });
    soft([&] { oint("n_x s=2 (= 2 n_x0)", m2.nx, 2); });
    soft_finish();
}

TEST_NOTE("c_07a-2", "S: rows, heights, interfaces, element layers") {
    begin("c_07a-2");
    const Mesh m = meshS();
    const int n[4] = {9, 7, 5, 4};
    for (int j = 0; j < 4; ++j) soft([&] { oint("n_" + std::to_string(j), rows_in_layer(m, j), n[j]); });
    soft([&] { oint("N_z", m.nz, 25); });
    soft([&] { oint("number of nodes", static_cast<long long>(m.x.size()), 52); });
    const double h[4] = {0.745066666666667, 1.08857142857143, 1.09728, 2.667};
    const int first_row[5] = {0, 9, 16, 21, 25};
    for (int j = 0; j < 4; ++j)
        for (int k = first_row[j]; k < first_row[j + 1]; ++k)
            soft([&] { orel("height of row " + std::to_string(k), row_depth(m, k + 1) - row_depth(m, k), h[j], 1e-12); });
    soft([&] { orel("z at row 9", row_depth(m, 9), 6.7056, 1e-12); });
    soft([&] { orel("z at row 16", row_depth(m, 16), 14.3256, 1e-12); });
    soft([&] { orel("z at row 21", row_depth(m, 21), 19.812, 1e-12); });
    soft([&] { orel("bottom z (row 25)", row_depth(m, 25), 30.48, 1e-12); });
    soft([&] { oint("layer of e=8", m.element_layer.at(8), 0); });
    soft([&] { oint("layer of e=9", m.element_layer.at(9), 1); });
    soft([&] { oint("layer of e=24", m.element_layer.at(24), 3); });
    soft_finish();
}

TEST_NOTE("c_07a-3", "P, Pd: K T_x = K T_z = K R = 0, energies (S7.7)") {
    begin("c_07a-3");
    for (int c = 0; c < 2; ++c) {
        const std::string nn = c == 0 ? " P" : " Pd";
        soft([&] {
            const Mesh m = c == 0 ? meshP() : meshPd();
            const Assembly A = assemble(m);
            const std::size_t nn_nodes = m.x.size();
            std::vector<double> Tx(2 * nn_nodes, 0.0), Tz(Tx), R(Tx), shear(Tx), stretch(Tx);
            for (std::size_t n = 0; n < nn_nodes; ++n) {
                Tx[2 * n] = 1.0;
                Tz[2 * n + 1] = 1.0;
                R[2 * n] = -m.z[n];
                R[2 * n + 1] = m.x[n];
                shear[2 * n] = m.z[n];
                stretch[2 * n] = m.x[n];
            }
            const std::vector<double>* u[3] = {&Tx, &Tz, &R};
            const char* un[3] = {"T_x", "T_z", "R"};
            for (int k = 0; k < 3; ++k)
                soft([&] {
                    oabs(std::string("||K ") + un[k] + "||inf" + nn, max_abs(skyline_multiply(A.K, *u[k])), 0.0,
                         1e-12 * 1437.0 * max_abs(*u[k]));
                });
            soft([&] { orel("u^T K u, u=(z,0)" + nn, dot(shear, skyline_multiply(A.K, shear)), 1224.0, 1e-12); });
            soft([&] { orel("u^T K u, u=(x,0)" + nn, dot(stretch, skyline_multiply(A.K, stretch)), 3708.0, 1e-12); });
        });
    }
    soft_finish();
}

TEST_NOTE("c_07a-4", "total mass (S7.7), consistent and lumped: P, Pd, S") {
    begin("c_07a-4");
    const char* name[3] = {"P", "Pd", "S"};
    const double mass[3] = {360.0, 360.0, 59226.2976};
    for (int c = 0; c < 3; ++c) {
        const std::string nn = std::string(" ") + name[c];
        soft([&] {
            const Mesh m = c == 0 ? meshP() : c == 1 ? meshPd() : meshS();
            const Assembly A = assemble(m);
            const std::size_t nodes = m.x.size();
            std::vector<double> ox(2 * nodes, 0.0), oz(ox);
            for (std::size_t n = 0; n < nodes; ++n) ox[2 * n] = 1.0, oz[2 * n + 1] = 1.0;
            const std::vector<double> Mx = skyline_multiply(A.M, ox), Mz = skyline_multiply(A.M, oz);
            soft([&] { orel("1x^T M 1x" + nn, dot(ox, Mx), mass[c], 1e-12); });
            soft([&] { orel("1z^T M 1z" + nn, dot(oz, Mz), mass[c], 1e-12); });
            soft([&] { oabs("1x^T M 1z" + nn, dot(ox, Mz), 0.0, 1e-12); });
            double lx = 0.0, lz = 0.0, lxz = 0.0;
            for (std::size_t q = 0; q < 2 * nodes; ++q) {
                lx += ox[q] * A.ML.at(q) * ox[q];
                lz += oz[q] * A.ML.at(q) * oz[q];
                lxz += ox[q] * A.ML.at(q) * oz[q];
            }
            soft([&] { orel("lumped 1x^T M 1x" + nn, lx, mass[c], 1e-12); });
            soft([&] { orel("lumped 1z^T M 1z" + nn, lz, mass[c], 1e-12); });
            soft([&] { oabs("lumped 1x^T M 1z" + nn, lxz, 0.0, 1e-12); });
        });
    }
    soft_finish();
}

TEST_NOTE("c_07a-5", "element check: X, exchanged nodes, Pd, negative G") {
    begin("c_07a-5");
    const V4 UX = {0, 1, 1, 0}, UZ = {0, 0, 1, 1};
    const V4 XX = {0, 4, 1.6, 0}, XZ = {0, 0, 1.6, 4};  // element X
    // (i)
    soft([&] {
        const V4 d = q4_corner_detJ(XX, XZ);
        const double want[4] = {4.0, 1.6, -0.8, 1.6};
        for (int i = 0; i < 4; ++i) soft([&] { oabs("(i) d_" + std::to_string(i + 1) + " of X", d[i], want[i], 1e-12); });
    });
    soft([&] { oabs("(i) A of X", q4_area(XX, XZ), 6.4, 1e-12); });
    soft([&] { ocheck("(i) q4_stiffness(X) returns", !throws([&] { q4_stiffness(XX, XZ, 36.0, 2.5); }), "no throw"); });
    const Mesh mi = two_elements(UX, UZ, XX, XZ);
    soft([&] { ocheck("(i) check_mesh throws element 1:", throws_element([&] { check_mesh(mi); }, 1), "throws"); });
    soft([&] { ocheck("(i) assemble throws element 1:", throws_element([&] { assemble(mi); }, 1), "throws"); });
    // (ii) unit square with nodes 2 and 4 exchanged.
    const Mesh mii = two_elements(UX, UZ, {0, 0, 1, 1}, {0, 1, 1, 0});
    soft([&] { ocheck("(ii) check_mesh throws element 1:", throws_element([&] { check_mesh(mii); }, 1), "throws"); });
    soft([&] { ocheck("(ii) assemble throws element 1:", throws_element([&] { assemble(mii); }, 1), "throws"); });
    // (iii) Pd passes.
    soft([&] { ocheck("(iii) check_mesh(Pd) passes", !throws([&] { check_mesh(meshPd()); }), "no throw"); });
    soft([&] { ocheck("(iii) assemble(Pd) passes", !throws([&] { assemble(meshPd()); }), "no throw"); });
    soft([&] {
        const Mesh m = meshPd();
        V4 x{}, z{};
        element_coords(m, 0, x, z);
        const V4 d = q4_corner_detJ(x, z);
        const double want[4] = {0.25, 0.25, 0.3125, 0.3125};
        for (int i = 0; i < 4; ++i) soft([&] { oabs("(iii) Pd e=0 d_" + std::to_string(i + 1), d[i], want[i], 1e-12); });
    });
    // (iv) built mesh P, then layer 1 set to G = -1.
    soft([&] {
        Mesh m = meshP();
        m.layers.at(1).G = -1.0;
        ocheck("(iv) assemble throws element 2:", throws_element([&] { assemble(m); }, 2), "throws");
    });
    soft_finish();
}

TEST_NOTE("c_07a-6", "input check and aspect limit") {
    begin("c_07a-6");
    auto bad = [&](const char* what, void (*change)(std::vector<SoilLayer>&, MeshSettings&)) {
        soft([&] {
            std::vector<SoilLayer> L = layersP();
            MeshSettings s = settingsP();
            change(L, s);
            ocheck(std::string("build_mesh throws ") + what, throws([&] { build_mesh(L, s); }), "throws");
        });
    };
    bad("H=0", [](std::vector<SoilLayer>& L, MeshSettings&) { L[0].H = 0.0; });
    bad("rho=-1", [](std::vector<SoilLayer>& L, MeshSettings&) { L[0].rho = -1.0; });
    bad("G=NaN", [](std::vector<SoilLayer>& L, MeshSettings&) { L[0].G = NaN; });
    bad("nu=0.5", [](std::vector<SoilLayer>& L, MeshSettings&) { L[0].nu = 0.5; });
    bad("f_max=0", [](std::vector<SoilLayer>&, MeshSettings& s) { s.f_max = 0.0; });
    bad("n_lambda=0", [](std::vector<SoilLayer>&, MeshSettings& s) { s.n_lambda = 0; });
    bad("s=0", [](std::vector<SoilLayer>&, MeshSettings& s) { s.s = 0; });
    bad("n_x0=0", [](std::vector<SoilLayer>&, MeshSettings& s) { s.nx0 = 0; });
    bad("b=0", [](std::vector<SoilLayer>&, MeshSettings& s) { s.b = 0.0; });
    bad("a_max=0.5", [](std::vector<SoilLayer>&, MeshSettings& s) { s.a_max = 0.5; });
    soft([&] {
        MeshSettings s = settingsP();
        s.b = 24.0;  // element size 12 x 1 on the 2x2 grid
        const Mesh m = build_mesh(layersP(), s);
        ocheck("b=24: assemble throws element 0:", throws_element([&] { assemble(m); }, 0), "throws");
    });
    soft([&] {
        MeshSettings s = settingsP();
        s.b = 8.0;  // element size 4 x 1
        const Mesh m = build_mesh(layersP(), s);
        ocheck("b=8: assemble passes", !throws([&] { assemble(m); }), "no throw");
    });
    soft_finish();
}

TEST_NOTE("c_07b-1", "P: numbering (S7.3)") {
    begin("c_07b-1");
    const Mesh m = meshP();
    soft([&] { oint("number of nodes", static_cast<long long>(m.x.size()), 9); });
    soft([&] { oint("number of elements", static_cast<long long>(m.elements.size()), 4); });
    soft([&] { oabs("x of node 5", m.x.at(5), 2.0, 0.0); });
    soft([&] { oabs("z of node 5", m.z.at(5), 1.0, 0.0); });
    soft([&] { oabs("x of node 7", m.x.at(7), 1.0, 0.0); });
    soft([&] { oabs("z of node 7", m.z.at(7), 2.0, 0.0); });
    const int conn[4][4] = {{0, 1, 4, 3}, {1, 2, 5, 4}, {3, 4, 7, 6}, {4, 5, 8, 7}};
    const int layer[4] = {0, 0, 1, 1};
    for (int e = 0; e < 4; ++e) {
        for (int i = 0; i < 4; ++i)
            soft([&] { oint("element " + std::to_string(e) + " node " + std::to_string(i + 1), m.elements.at(e)[i], conn[e][i]); });
        soft([&] { oint("layer of element " + std::to_string(e), m.element_layer.at(e), layer[e]); });
    }
    soft([&] {
        const std::array<int, 8> l = element_equations(m, 3);
        const int want[8] = {8, 9, 10, 11, 16, 17, 14, 15};
        for (int a = 0; a < 8; ++a) soft([&] { oint("l_3(" + std::to_string(a) + ")", l[a], want[a]); });
    });
    soft_finish();
}

TEST_NOTE("c_07b-2", "P: skyline (S7.6); S: stored count") {
    begin("c_07b-2");
    soft([&] {
        const Assembly A = assemble(meshP());
        const int height[18] = {1, 2, 3, 4, 3, 4, 7, 8, 9, 10, 9, 10, 7, 8, 9, 10, 9, 10};
        const Skyline* S[2] = {&A.K, &A.M};
        const char* sn[2] = {"K", "M"};
        for (int s = 0; s < 2; ++s) {
            const std::string nn = std::string(" ") + sn[s];
            soft([&] { oint("P n_eq" + nn, static_cast<long long>(S[s]->first.size()), 18); });
            for (int J = 0; J < 18; ++J) {
                soft([&] { oint("c_" + std::to_string(J) + nn, J - S[s]->first.at(J) + 1, height[J]); });
                soft([&] {
                    oint("p_" + std::to_string(J + 1) + " - p_" + std::to_string(J) + nn,
                         static_cast<long long>(S[s]->start.at(J + 1)) - static_cast<long long>(S[s]->start.at(J)), height[J]);
                });
            }
            soft([&] { oint("p_0" + nn, static_cast<long long>(S[s]->start.at(0)), 0); });
            soft([&] { oint("stored count p_18" + nn, static_cast<long long>(S[s]->start.at(18)), 123); });
            soft([&] { oint("stored values" + nn, static_cast<long long>(S[s]->val.size()), 123); });
            const int Jd[4] = {0, 5, 8, 17};
            const int pd[4] = {0, 16, 40, 122};
            for (int k = 0; k < 4; ++k)
                soft([&] {
                    oint("diagonal pointer J=" + std::to_string(Jd[k]) + nn, static_cast<long long>(S[s]->start.at(Jd[k] + 1)) - 1, pd[k]);
                });
        }
    });
    soft([&] {
        const Assembly A = assemble(meshS());
        soft([&] { oint("S n_eq", static_cast<long long>(A.K.first.size()), 104); });
        soft([&] { oint("S stored count K", static_cast<long long>(A.K.val.size()), 660); });
        soft([&] { oint("S stored count M", static_cast<long long>(A.M.val.size()), 660); });
    });
    soft_finish();
}

TEST_NOTE("c_07b-3", "P: assembled K entries") {
    begin("c_07b-3");
    const Assembly A = assemble(meshP());
    const struct { int I, J; double v; } L[11] = {{0, 0, 46.5},   {0, 1, 22.5}, {0, 8, -34.5}, {2, 8, 33.0},
                                                  {6, 8, -412.5}, {6, 9, -4.5}, {7, 8, 4.5},   {8, 8, 1437.0},
                                                  {8, 9, 0.0},    {8, 16, -480.0}, {15, 15, 1344.0}};
    for (const auto& e : L)
        soft([&] { oabs("K(" + std::to_string(e.I) + "," + std::to_string(e.J) + ")", entry(A.K, e.I, e.J), e.v, 1e-9); });
    soft_finish();
}

TEST_NOTE("c_07b-4", "P: assembled M entries and lumped") {
    begin("c_07b-4");
    const Assembly A = assemble(meshP());
    const struct { int I, J; double v; } L[9] = {{0, 0, 4.0},  {0, 8, 1.0},  {2, 8, 4.0},  {6, 8, 10.0},  {8, 8, 40.0},
                                                 {8, 9, 0.0},  {8, 14, 16.0}, {8, 16, 4.0}, {16, 16, 16.0}};
    for (const auto& e : L)
        soft([&] { oabs("M(" + std::to_string(e.I) + "," + std::to_string(e.J) + ")", entry(A.M, e.I, e.J), e.v, 1e-11); });
    // (S7.8): vertical block on P, M(2m+1, 2n+1) = Ax_ij Bz_kl, m = 3k + i, n = 3l + j; all 45 pairs m <= n.
    const double Ax[3][3] = {{2.0 / 6, 1.0 / 6, 0.0}, {1.0 / 6, 4.0 / 6, 1.0 / 6}, {0.0, 1.0 / 6, 2.0 / 6}};
    const double Bz[3][3] = {{12, 6, 0}, {6, 60, 24}, {0, 24, 48}};
    for (int m = 0; m < 9; ++m)
        for (int n = m; n < 9; ++n)
            soft([&] {
                oabs("(S7.8) M(" + std::to_string(2 * m + 1) + "," + std::to_string(2 * n + 1) + ")",
                     entry(A.M, 2 * m + 1, 2 * n + 1), Ax[m % 3][n % 3] * Bz[m / 3][n / 3], 1e-11);
            });
    soft([&] { oabs("ML_0", A.ML.at(0), 9.0, 1e-11); });
    soft([&] { oabs("ML_8", A.ML.at(8), 90.0, 1e-11); });
    soft([&] { oabs("ML_16", A.ML.at(16), 36.0, 1e-11); });
    soft_finish();
}

TEST_NOTE("c_07b-5", "Pd: skyline against dense 18x18, skyline_multiply") {
    begin("c_07b-5");
    // Dense reference from (S7.5), built here: Pd coordinates, connectivity and layer values as literals of A3.
    const double X[9] = {0, 1, 2, 0, 1.25, 2, 0, 1, 2};
    const double Z[9] = {0, 0, 0, 1, 1, 1, 2, 2, 2};
    const int conn[4][4] = {{0, 1, 4, 3}, {1, 2, 5, 4}, {3, 4, 7, 6}, {4, 5, 8, 7}};
    const double G[4] = {36, 36, 576, 576}, r[4] = {2.5, 2.5, 2.0, 2.0}, rho[4] = {36, 36, 144, 144};
    std::vector<std::vector<double>> DK(18, std::vector<double>(18, 0.0)), DM(DK);
    for (int e = 0; e < 4; ++e) {
        V4 x{}, z{};
        int l[8];
        for (int i = 0; i < 4; ++i) {
            x[i] = X[conn[e][i]];
            z[i] = Z[conn[e][i]];
            l[2 * i] = 2 * conn[e][i];
            l[2 * i + 1] = 2 * conn[e][i] + 1;
        }
        const Q4K Ke = q4_stiffness(x, z, G[e], r[e]), Me = q4_mass(x, z, rho[e]);
        for (int a = 0; a < 8; ++a)
            for (int b = a; b < 8; ++b) {
                const int I = std::min(l[a], l[b]), J = std::max(l[a], l[b]);
                DK[I][J] += Ke[a][b];
                DM[I][J] += Me[a][b];
            }
    }
    for (int I = 0; I < 18; ++I)
        for (int J = I + 1; J < 18; ++J) DK[J][I] = DK[I][J], DM[J][I] = DM[I][J];

    const Assembly A = assemble(meshPd());
    std::vector<double> u(18);
    for (int q = 0; q < 18; ++q) u[q] = q + 1;
    const Skyline* S[2] = {&A.K, &A.M};
    const std::vector<std::vector<double>>* D[2] = {&DK, &DM};
    const char* sn[2] = {"K", "M"};
    for (int s = 0; s < 2; ++s) {
        soft([&] {
            const std::string nn = std::string(" ") + sn[s];
            double dmax = 0.0, emax = 0.0;
            int compared = 0;
            for (int I = 0; I < 18; ++I)
                for (int J = 0; J < 18; ++J) {
                    dmax = std::fmax(dmax, std::fabs((*D[s])[I][J]));
                    const double e = std::fabs(entry(*S[s], I, J) - (*D[s])[I][J]);
                    emax = std::isnan(e) ? e : std::fmax(emax, e);
                    ++compared;
                }
            soft([&] { oint("entries compared" + nn, compared, 324); });
            soft([&] { oabs("max |skyline - dense| over 324" + nn, emax, 0.0, 1e-12 * dmax); });
            // Product: largest component difference relative to the largest dense component.
            const std::vector<double> y = skyline_multiply(*S[s], u);
            soft([&] { oint("size of product" + nn, static_cast<long long>(y.size()), 18); });
            double ymax = 0.0, perr = 0.0;
            for (int I = 0; I < 18; ++I) {
                double yd = 0.0;
                for (int J = 0; J < 18; ++J) yd += (*D[s])[I][J] * u[J];
                ymax = std::fmax(ymax, std::fabs(yd));
                const double e = std::fabs(y.at(I) - yd);
                perr = std::isnan(e) ? e : std::fmax(perr, e);
            }
            soft([&] { oabs("max |skyline_multiply - dense product| / max |dense product|" + nn, perr / ymax, 0.0, 1e-12); });
        });
    }
    soft_finish();
}

int main() { return tf::run_all(); }
