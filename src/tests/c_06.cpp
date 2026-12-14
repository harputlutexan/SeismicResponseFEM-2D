// Test c_06 (stage 6): gate IDs c_06a (rows 1-9, element stiffness K_e) and c_06b (rows 1-6, mass M_e); one file by the gate-file convention (trailing letter dropped).
// Source of all values and tolerances: docs/math/06_element_matrices.md, Part A, A3 (elements U, Q, R, Q', W, L).
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>

#include "../q4_locking.hpp"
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
    std::printf("  obs %s %s observed %.15g expected %.15g limit %.3g abs\n", g_row, what.c_str(), got, want, tol);
    tf::abs(what.c_str(), got, want, tol);
}
void orel(const std::string& what, double got, double want, double tol) {
    std::printf("  obs %s %s observed %.15g expected %.15g limit %.3g rel\n", g_row, what.c_str(), got, want, tol);
    tf::rel(what.c_str(), got, want, tol);
}
void ocheck(const std::string& what, bool ok, const char* limit) {
    std::printf("  obs %s %s observed %s limit %s\n", g_row, what.c_str(), ok ? "true" : "false", limit);
    if (!ok) throw tf::Failure(what + ": condition not met (" + limit + ")");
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

using V4 = std::array<double, 4>;
using V8 = std::array<double, 8>;
const double NaN = std::numeric_limits<double>::quiet_NaN();
const double INF = std::numeric_limits<double>::infinity();

// Elements (A3 and stage 4).
const V4 UX = {0, 1, 1, 0}, UZ = {0, 0, 1, 1};
const V4 QX = {0, 2, 2.5, 0}, QZ = {0, 0, 1.5, 1};
const V4 RX = {1, 5, 5, 1}, RZ = {3, 3, 5, 5};
const V4 QPX = {0, 0, 2.5, 2}, QPZ = {0, 1, 1.5, 0};   // Q'
const V4 WX = {0, 4, 0.5, 0}, WZ = {0, 0, 0.5, 4};     // W, re-entrant at node 3
const V4 LX = {0, 1, 2, 3}, LZ = {0, 0, 0, 0};         // L

// Modes of U (A3).
const V8 T1 = {1, 0, 1, 0, 1, 0, 1, 0}, T2 = {0, 1, 0, 1, 0, 1, 0, 1}, Rot = {1, -1, 1, 1, -1, 1, -1, -1};
const V8 Dl = {-1, -1, 1, -1, 1, 1, -1, 1}, Ed = {-1, 1, 1, 1, 1, -1, -1, -1}, Ga = {-1, -1, -1, 1, 1, 1, 1, -1};
const V8 H1 = {1, 0, -1, 0, 1, 0, -1, 0}, H2 = {0, 1, 0, -1, 0, 1, 0, -1};
// Fields of stage 4 (c_04b-5) on Q.
const V8 F1 = {0, 0, 2, 0, 2.5, 0, 0, 0}, F2 = {0, 0, 0, 0, 0, 1.5, 0, 1}, F3 = {0, 0, 0, 2, 4.5, 2.5, 3, 0};
const V8 F4 = {2, -3, 2, -2, 1.25, -1.75, 1.5, -3}, F5 = {1, -2, 5, -1, 4.5, 3.75, 0, 1};
const V8 QRot = {0, 0, 0, 2, -1.5, 2.5, -1, 0};
const V8 M1 = {0, 0, 2, 0, 2.5, 1.5, 0, 1};  // mode M1 of stage 5
const V8 cvec = {-2, -4, 3, -5, 2, 4, -3, 5};  // b_v(0,0) = c / 11 on Q

// (S6.4) for U, K/G, entry (row, col) in 0-based DOF numbering; A = Amat/6, Q = Qmat/2, t = r/4.
double k64(int row, int col, double t) {
    static const int A6[4][4] = {{4, -1, -2, -1}, {-1, 4, -1, -2}, {-2, -1, 4, -1}, {-1, -2, -1, 4}};
    static const int Q2[4][4] = {{0, -1, 0, 1}, {1, 0, -1, 0}, {0, 1, 0, -1}, {-1, 0, 1, 0}};
    static const double xi[4] = {-1, 1, 1, -1}, eta[4] = {-1, -1, 1, 1};
    const int i = row / 2, a = row % 2, j = col / 2, b = col % 2;
    const double A = A6[i][j] / 6.0, Q = Q2[i][j] / 2.0;
    if (a == 0 && b == 0) return A + t * xi[i] * xi[j];
    if (a == 1 && b == 1) return A + t * eta[i] * eta[j];
    if (a == 0 && b == 1) return Q * 1.0 + t * xi[i] * eta[j];
    return Q * -1.0 + t * eta[i] * xi[j];
}

V8 mv(const Q4K& K, const V8& u) {
    V8 f{};
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j) f[i] += K[i][j] * u[j];
    return f;
}
double quad(const Q4K& K, const V8& u) {
    const V8 f = mv(K, u);
    double s = 0.0;
    for (int i = 0; i < 8; ++i) s += u[i] * f[i];
    return s;
}

// Symmetric cyclic Jacobi eigenvalue helper (test file only), eigenvalues of an 8x8 symmetric matrix.
V8 jacobi_eigenvalues(const Q4K& K) {
    double a[8][8];
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j) a[i][j] = 0.5 * (K[i][j] + K[j][i]);
    for (int sweep = 0; sweep < 100; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < 8; ++p)
            for (int q = p + 1; q < 8; ++q) off += a[p][q] * a[p][q];
        if (off < 1e-60) break;
        for (int p = 0; p < 8; ++p)
            for (int q = p + 1; q < 8; ++q) {
                if (std::fabs(a[p][q]) < 1e-300) continue;
                const double theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                const double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
                for (int k = 0; k < 8; ++k) {  // columns p, q
                    const double akp = a[k][p], akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for (int k = 0; k < 8; ++k) {  // rows p, q
                    const double apk = a[p][k], aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
            }
    }
    V8 e{};
    for (int i = 0; i < 8; ++i) e[i] = a[i][i];
    return e;
}

const double kR[3] = {2.5, 50.0, 1.0};  // r = 1/(1-2 nu), literal from A3
const char* kNuName[3] = {"nu=0.3", "nu=0.49", "nu=0"};
// Pattern (4, 2, 1, 2 cyclic) of A3 c_06b-1: M_ij / (rho/36) for node numbers i, j (0-based).
const int kPat[4][4] = {{4, 2, 1, 2}, {2, 4, 2, 1}, {1, 2, 4, 2}, {2, 1, 2, 4}};

// Cholesky of a symmetric 8x8, returns the smallest pivot (diagonal of L squared); <= 0 if not positive definite.
double cholesky_min_pivot(const Q4K& M) {
    double L[8][8] = {};
    double minp = 1e300;
    for (int j = 0; j < 8; ++j) {
        double d = M[j][j];
        for (int k = 0; k < j; ++k) d -= L[j][k] * L[j][k];
        minp = std::fmin(minp, d);
        if (!(d > 0.0)) return d;
        L[j][j] = std::sqrt(d);
        for (int i = j + 1; i < 8; ++i) {
            double s = M[i][j];
            for (int k = 0; k < j; ++k) s -= L[i][k] * L[j][k];
            L[i][j] = s / L[j][j];
        }
    }
    return minp;
}
}  // namespace

TEST_NOTE("c_06a-1", "U: entries of (S6.4), symmetry, G scaling") {
    begin("c_06a-1");
    // Listed entries, nu = 0.3 (1-based: K(x1,x1..x4), K(z1,z2), K(x1,z1..z4)).
    {
        const Q4K K = q4_stiffness(UX, UZ, 1.0, 2.5);
        const struct { const char* n; int r, c; double v; } L[9] = {
            {"K(x1,x1)", 0, 0, 1.291666666666667},  {"K(x1,x2)", 0, 2, -0.791666666666667}, {"K(x1,x3)", 0, 4, -0.958333333333333},
            {"K(x1,x4)", 0, 6, 0.458333333333333}, {"K(z1,z2)", 1, 3, 0.458333333333333},  {"K(x1,z1)", 0, 1, 0.625},
            {"K(x1,z2)", 0, 3, 0.125},             {"K(x1,z3)", 0, 5, -0.625},             {"K(x1,z4)", 0, 7, -0.125}};
        for (const auto& e : L) soft([&] { oabs(std::string(e.n) + " nu=0.3", K[e.r][e.c], e.v, 1e-12); });
    }
    // All 64 entries by (S6.4), symmetry, three Poisson ratios.
    for (int m = 0; m < 3; ++m) {
        const Q4K K = q4_stiffness(UX, UZ, 1.0, kR[m]);
        const double t = kR[m] / 4.0;  // t = r/4 (0.625, 12.5, 0.25)
        double emax = 0.0, smax = 0.0;
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 8; ++j) {
                emax = std::fmax(emax, std::fabs(K[i][j] - k64(i, j, t)));
                smax = std::fmax(smax, std::fabs(K[i][j] - K[j][i]));
            }
        soft([&] { oabs(std::string("max |K-(S6.4)| over 64 ") + kNuName[m], emax, 0.0, 1e-12); });
        soft([&] { oabs(std::string("max symmetry ") + kNuName[m], smax, 0.0, 1e-13); });
    }
    soft([&] { oabs("K(x1,x1) nu=0", q4_stiffness(UX, UZ, 1.0, 1.0)[0][0], 0.916666666666667, 1e-12); });
    // G = 8e7, nu = 0.3: scaled.
    {
        const double G = 8e7;
        const Q4K K = q4_stiffness(UX, UZ, G, 2.5);
        soft([&] { orel("K(x1,x1) G=8e7", K[0][0], 1.033333333333333e8, 1e-12); });
        double emax = 0.0;
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 8; ++j) emax = std::fmax(emax, std::fabs(K[i][j] / G - k64(i, j, 0.625)));
        soft([&] { oabs("max |K/G-(S6.4)| over 64, G=8e7", emax, 0.0, 1e-12); });
    }
    soft_finish();
}

TEST_NOTE("c_06a-2", "U: K u = lambda u for the 8 modes, trace") {
    begin("c_06a-2");
    const V8* mode[8] = {&T1, &T2, &Rot, &H1, &H2, &Ed, &Ga, &Dl};
    const char* mn[8] = {"T1", "T2", "Rot", "H1", "H2", "Ed", "Ga", "Dl"};
    for (int m = 0; m < 3; ++m) {
        const Q4K K = q4_stiffness(UX, UZ, 1.0, kR[m]);
        const double lam[8] = {0.0, 0.0, 0.0, 2.0 / 3.0, 2.0 / 3.0, 2.0, 2.0, 2.0 * kR[m]};
        for (int k = 0; k < 8; ++k) {
            const V8 f = mv(K, *mode[k]);
            double emax = 0.0;
            for (int i = 0; i < 8; ++i) emax = std::fmax(emax, std::fabs(f[i] - lam[k] * (*mode[k])[i]));
            soft([&] { oabs(std::string("max |K u - lambda u| ") + mn[k] + " " + kNuName[m], emax, 0.0, 1e-12); });
        }
        double tr = 0.0;
        for (int i = 0; i < 8; ++i) tr += K[i][i];
        soft([&] { oabs(std::string("tr K ") + kNuName[m], tr, 16.0 / 3.0 + 2.0 * kR[m], 1e-12); });
    }
    soft_finish();
}

TEST_NOTE("c_06a-3", "Q: K u = 0 for T1, T2, Rot, F4; symmetry") {
    begin("c_06a-3");
    const V8* mode[4] = {&T1, &T2, &QRot, &F4};
    const char* mn[4] = {"T1", "T2", "Rot", "F4"};
    for (int m = 0; m < 2; ++m) {
        const double r = m == 0 ? 2.5 : 50.0;
        const Q4K K = q4_stiffness(QX, QZ, 1.0, r);
        const std::string nn = m == 0 ? " nu=0.3" : " nu=0.49";
        for (int k = 0; k < 4; ++k) {
            const V8 f = mv(K, *mode[k]);
            double emax = 0.0;
            for (double v : f) emax = std::fmax(emax, std::fabs(v));
            soft([&] { oabs(std::string("max |K u| ") + mn[k] + nn, emax, 0.0, 1e-12); });
        }
        double smax = 0.0;
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 8; ++j) smax = std::fmax(smax, std::fabs(K[i][j] - K[j][i]));
        soft([&] { oabs("max symmetry" + nn, smax, 0.0, 1e-13); });
    }
    soft_finish();
}

TEST_NOTE("c_06a-4", "Q: u^T K u (S6.3) for F1..F5") {
    begin("c_06a-4");
    const V8* f[5] = {&F1, &F2, &F3, &F4, &F5};
    const char* fn[5] = {"F1", "F2", "F3", "F4", "F5"};
    const double w3[5] = {9.625, 9.625, 44.0, 0.0, 175.3125};
    const double w49[5] = {140.25, 140.25, 44.0, 0.0, 3440.9375};
    for (int m = 0; m < 2; ++m) {
        const Q4K K = q4_stiffness(QX, QZ, 1.0, m == 0 ? 2.5 : 50.0);
        const std::string nn = m == 0 ? " nu=0.3" : " nu=0.49";
        for (int k = 0; k < 5; ++k) {
            const double want = m == 0 ? w3[k] : w49[k];
            soft([&] {
                if (want == 0.0)
                    oabs(std::string("u^T K u ") + fn[k] + nn, quad(K, *f[k]), 0.0, 1e-12);
                else
                    orel(std::string("u^T K u ") + fn[k] + nn, quad(K, *f[k]), want, 1e-12);
            });
        }
    }
    soft_finish();
}

TEST_NOTE("c_06a-5", "Q: K(0.49) - K(0.3) = (95/88) c c^T") {
    begin("c_06a-5");
    const Q4K Ka = q4_stiffness(QX, QZ, 1.0, 50.0), Kb = q4_stiffness(QX, QZ, 1.0, 2.5);
    const struct { const char* n; int r, c; double v; } L[4] = {
        {"(1,1)", 0, 0, 4.318181818181818}, {"(1,2)", 0, 1, 8.636363636363636}, {"(3,6)", 2, 5, 12.95454545454545}, {"(8,8)", 7, 7, 26.98863636363636}};
    for (const auto& e : L) soft([&] { oabs(std::string("diff ") + e.n, Ka[e.r][e.c] - Kb[e.r][e.c], e.v, 1e-12); });
    double emax = 0.0;
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j) emax = std::fmax(emax, std::fabs((Ka[i][j] - Kb[i][j]) - 95.0 / 88.0 * cvec[i] * cvec[j]));
    soft([&] { oabs("max |diff - (95/88) c c^T| over 64", emax, 0.0, 1e-12); });
    soft_finish();
}

TEST_NOTE("c_06a-6", "Q: Jacobi eigenvalues, exactly 3 zeros") {
    begin("c_06a-6");
    for (int m = 0; m < 2; ++m) {
        const Q4K K = q4_stiffness(QX, QZ, 1.0, m == 0 ? 2.5 : 50.0);
        const std::string nn = m == 0 ? " nu=0.3" : " nu=0.49";
        const V8 e = jacobi_eigenvalues(K);
        double lmax = 0.0, lmin = e[0];
        for (double v : e) {
            lmax = std::fmax(lmax, v);
            lmin = std::fmin(lmin, v);
        }
        int nzero = 0, nbig = 0;
        for (double v : e) {
            if (v <= 1e-10 * lmax) ++nzero;
            if (v > 1e-3) ++nbig;
        }
        for (int i = 0; i < 8; ++i) std::printf("  obs %s eigenvalue[%d]%s = %.15g\n", g_row, i, nn.c_str(), e[i]);
        soft([&] { oabs("number of eigenvalues <= 1e-10 lambda_max" + nn, nzero, 3, 0.0); });
        soft([&] { oabs("number of eigenvalues > 1e-3" + nn, nbig, 5, 0.0); });
        soft([&] { ocheck("min eigenvalue >= -1e-12" + nn, lmin >= -1e-12, ">= -1e-12"); });
    }
    soft_finish();
}

TEST_NOTE("c_06a-7", "1D link: R, u_x3 = u_x4 = 1") {
    begin("c_06a-7");
    const V8 u = {0, 0, 0, 0, 1, 0, 1, 0};
    for (int m = 0; m < 2; ++m) {
        const Q4K K = q4_stiffness(RX, RZ, 1.0, m == 0 ? 2.5 : 50.0);
        const std::string nn = m == 0 ? " nu=0.3" : " nu=0.49";
        soft([&] { oabs("u^T K u" + nn, quad(K, u), 2.0, 1e-12); });
        const V8 f = mv(K, u);
        const double want[4] = {-1.0, -1.0, 1.0, 1.0};
        for (int k = 0; k < 4; ++k)
            soft([&] { oabs("(K u)_x" + std::to_string(k + 1) + nn, f[2 * k], want[k], 1e-12); });
    }
    soft_finish();
}

TEST_NOTE("c_06a-8", "kappa/G check in q4_stiffness and q4_vol_energy") {
    begin("c_06a-8");
    const double bad[6] = {0.5, 0.0, -1.0, NaN, INF, -INF};
    const char* bn[6] = {"0.5", "0", "-1", "NaN", "+inf", "-inf"};
    for (int i = 0; i < 6; ++i) {
        soft([&] { ocheck(std::string("q4_stiffness throws r=") + bn[i], throws([&] { q4_stiffness(UX, UZ, 1.0, bad[i]); }), "throws"); });
        soft([&] {
            ocheck(std::string("q4_vol_energy throws r=") + bn[i],
                   throws([&] { q4_vol_energy(Q4Variant::selective, QX, QZ, M1, bad[i]); }), "throws");
        });
    }
    soft([&] { oabs("K(x1,x1) r=1", q4_stiffness(UX, UZ, 1.0, 1.0)[0][0], 0.916666666666667, 1e-12); });
    soft([&] { ocheck("q4_stiffness accepts r=50", !throws([&] { q4_stiffness(UX, UZ, 1.0, 50.0); }), "no throw"); });
    soft([&] { ocheck("q4_vol_energy accepts r=1", !throws([&] { q4_vol_energy(Q4Variant::selective, QX, QZ, M1, 1.0); }), "no throw"); });
    soft([&] { ocheck("q4_vol_energy accepts r=50", !throws([&] { q4_vol_energy(Q4Variant::selective, QX, QZ, M1, 50.0); }), "no throw"); });
    soft_finish();
}

TEST_NOTE("c_06a-9", "throws: G, coordinates, Q', W, L") {
    begin("c_06a-9");
    const double badG[4] = {0.0, -1.0, NaN, INF};
    const char* gn[4] = {"0", "-1", "NaN", "+inf"};
    for (int i = 0; i < 4; ++i)
        soft([&] { ocheck(std::string("q4_stiffness throws G=") + gn[i], throws([&] { q4_stiffness(UX, UZ, badG[i], 2.5); }), "throws"); });
    V4 xinf = UX;
    xinf[2] = INF;
    const V4* ex[4] = {&xinf, &QPX, &WX, &LX};
    const V4* ez[4] = {&UZ, &QPZ, &WZ, &LZ};
    const char* en[4] = {"x3=+inf", "Q'", "W (GP3)", "L"};
    for (int g = 0; g < 4; ++g) {
        const V4 &x = *ex[g], &z = *ez[g];
        const std::string n = std::string(" ") + en[g];
        soft([&] { ocheck("q4_stiffness throws" + n, throws([&] { q4_stiffness(x, z, 1.0, 2.5); }), "throws"); });
        soft([&] { ocheck("q4_shear_stiffness throws" + n, throws([&] { q4_shear_stiffness(x, z); }), "throws"); });
        soft([&] { ocheck("q4_vol_stiffness throws" + n, throws([&] { q4_vol_stiffness(x, z); }), "throws"); });
    }
    soft_finish();
}


TEST_NOTE("c_06b-1", "U: M_ij = rho/36 (4,2,1,2), mixed entries 0, direction eigenvalues") {
    begin("c_06b-1");
    const double rhos[2] = {36.0, 2000.0};
    const double v3[3] = {4.0, 2.0, 1.0};
    const double v2000[3] = {222.2222222222222, 111.1111111111111, 55.55555555555556};
    for (int p = 0; p < 2; ++p) {
        const Q4K M = q4_mass(UX, UZ, rhos[p]);
        const std::string nn = p == 0 ? " rho=36" : " rho=2000";
        const double* want = p == 0 ? v3 : v2000;
        const int idx[3] = {0, 1, 2};  // pattern value 4, 2, 1
        const int pv[3] = {4, 2, 1};
        for (int k = 0; k < 3; ++k) {
            double emax = 0.0;
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    if (kPat[i][j] == pv[idx[k]]) {
                        emax = std::fmax(emax, std::fabs(M[2 * i][2 * j] - want[k]) / want[k]);
                        emax = std::fmax(emax, std::fabs(M[2 * i + 1][2 * j + 1] - want[k]) / want[k]);
                    }
            soft([&] { oabs("max rel err of entries with pattern " + std::to_string(pv[k]) + nn, emax, 0.0, 1e-13); });
        }
        double mixed = 0.0;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) mixed = std::fmax(mixed, std::fmax(std::fabs(M[2 * i][2 * j + 1]), std::fabs(M[2 * i + 1][2 * j])));
        soft([&] { oabs("max |mixed (x_i, z_j)|" + nn, mixed, 0.0, 0.0); });
    }
    // Per direction, rho = 36: M v = lambda v on x and on z, lambda = 9, 1, 3, 3.
    {
        const Q4K M = q4_mass(UX, UZ, 36.0);
        const double v[4][4] = {{1, 1, 1, 1}, {1, -1, 1, -1}, {1, 0, -1, 0}, {0, 1, 0, -1}};
        const double lam[4] = {9.0, 1.0, 3.0, 3.0};
        const char* vn[4] = {"(1,1,1,1)", "(1,-1,1,-1)", "(1,0,-1,0)", "(0,1,0,-1)"};
        for (int k = 0; k < 4; ++k)
            for (int dir = 0; dir < 2; ++dir) {
                V8 u{};
                for (int i = 0; i < 4; ++i) u[2 * i + dir] = v[k][i];
                double emax = 0.0;
                for (int i = 0; i < 8; ++i) {
                    double f = 0.0;
                    for (int j = 0; j < 8; ++j) f += M[i][j] * u[j];
                    emax = std::fmax(emax, std::fabs(f - lam[k] * u[i]) / lam[k]);
                }
                soft([&] { oabs(std::string("max rel |M v - lambda v| ") + vn[k] + (dir == 0 ? " x" : " z"), emax, 0.0, 1e-13); });
            }
    }
    soft_finish();
}

TEST_NOTE("c_06b-2", "Q: rho = 144 entries") {
    begin("c_06b-2");
    const Q4K M = q4_mass(QX, QZ, 144.0);
    const double diag[4] = {38, 46, 50, 42};
    for (int dir = 0; dir < 2; ++dir) {
        const std::string d = dir == 0 ? " xx" : " zz";
        for (int i = 0; i < 4; ++i)
            soft([&] { orel("M_" + std::to_string(i + 1) + std::to_string(i + 1) + d, M[2 * i + dir][2 * i + dir], diag[i], 1e-13); });
        const struct { int i, j; double v; } off[6] = {{0, 1, 21}, {1, 2, 24}, {2, 3, 23}, {3, 0, 20}, {0, 2, 11}, {1, 3, 11}};
        for (const auto& e : off) {
            const std::string n = "M_" + std::to_string(e.i + 1) + std::to_string(e.j + 1) + d;
            soft([&] { orel(n, M[2 * e.i + dir][2 * e.j + dir], e.v, 1e-13); });
            soft([&] { orel(n + " (transposed)", M[2 * e.j + dir][2 * e.i + dir], e.v, 1e-13); });
        }
    }
    soft_finish();
}

TEST_NOTE("c_06b-3", "total mass, symmetry, positivity") {
    begin("c_06b-3");
    struct Case {
        const char* n;
        const V4 *x, *z;
        double rho, rhoA;
    };
    const Case cs[3] = {{"U rho=2000", &UX, &UZ, 2000.0, 2000.0}, {"Q rho=144", &QX, &QZ, 144.0, 396.0}, {"R rho=1", &RX, &RZ, 1.0, 8.0}};
    for (const Case& c : cs) {
        const Q4K M = q4_mass(*c.x, *c.z, c.rho);
        double sx = 0.0, sz = 0.0, sall = 0.0, smax = 0.0;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) sx += M[2 * i][2 * j], sz += M[2 * i + 1][2 * j + 1];
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 8; ++j) {
                sall += M[i][j];
                smax = std::fmax(smax, std::fabs(M[i][j] - M[j][i]));
            }
        const std::string nn = std::string(" ") + c.n;
        soft([&] { orel("sum M_xx" + nn, sx, c.rhoA, 1e-13); });
        soft([&] { orel("sum M_zz" + nn, sz, c.rhoA, 1e-13); });
        soft([&] { orel("sum of all 64 = 2 rho A" + nn, sall, 2.0 * c.rhoA, 1e-13); });
        soft([&] { oabs("max |M_ij - M_ji|" + nn, smax, 0.0, 1e-13 * c.rho); });
        if (c.x != &RX) {
            const double pivot = cholesky_min_pivot(M);
            soft([&] { ocheck("Cholesky smallest pivot > 0" + nn + " (pivot " + std::to_string(pivot) + ")", pivot > 0.0, "> 0"); });
        }
    }
    // Negative control of the helper (07 A2 step 6, F6): identity with last diagonal entry -1 is not positive definite.
    {
        Q4K N{};
        for (int i = 0; i < 8; ++i) N[i][i] = 1.0;
        N[7][7] = -1.0;
        const double pivot = cholesky_min_pivot(N);
        soft([&] { ocheck("control: Cholesky smallest pivot <= 0, identity with last entry -1 (pivot " + std::to_string(pivot) + ")", pivot <= 0.0, "<= 0"); });
    }
    soft_finish();
}

TEST_NOTE("c_06b-4", "lumped mass") {
    begin("c_06b-4");
    {
        const std::array<double, 8> m = q4_mass_lumped(UX, UZ, 2000.0);
        for (int i = 0; i < 8; ++i) soft([&] { orel("U m[" + std::to_string(i) + "]", m[i], 500.0, 1e-13); });
    }
    {
        const double want[8] = {90, 90, 102, 102, 108, 108, 96, 96};
        const std::array<double, 8> m = q4_mass_lumped(QX, QZ, 144.0);
        for (int i = 0; i < 8; ++i) soft([&] { orel("Q m[" + std::to_string(i) + "]", m[i], want[i], 1e-13); });
        double sx = 0.0, sz = 0.0;
        for (int i = 0; i < 4; ++i) sx += m[2 * i], sz += m[2 * i + 1];
        soft([&] { orel("Q sum m_x = rho A", sx, 396.0, 1e-13); });
        soft([&] { orel("Q sum m_z = rho A", sz, 396.0, 1e-13); });
        const Q4K M = q4_mass(QX, QZ, 144.0);
        for (int i = 0; i < 8; ++i) {
            double rs = 0.0;
            for (int j = 0; j < 8; ++j) rs += M[i][j];
            soft([&] { orel("Q row sum of M_e, row " + std::to_string(i + 1), rs, m[i], 1e-13); });
        }
    }
    {
        const std::array<double, 8> m = q4_mass_lumped(RX, RZ, 1.0);
        for (int i = 0; i < 8; ++i) soft([&] { orel("R m[" + std::to_string(i) + "]", m[i], 2.0, 1e-13); });
    }
    soft_finish();
}

TEST_NOTE("c_06b-5", "1D link: R, rho = 1, (S6.5)") {
    begin("c_06b-5");
    const Q4K M = q4_mass(RX, RZ, 1.0);
    soft([&] { oabs("M_11", M[0][0], 8.0 / 9.0, 1e-13); });
    soft([&] { oabs("M_12", M[0][2], 4.0 / 9.0, 1e-13); });
    soft([&] { oabs("M_14", M[0][6], 4.0 / 9.0, 1e-13); });
    soft([&] { oabs("M_13", M[0][4], 2.0 / 9.0, 1e-13); });
    double a = 0.0, b = 0.0;
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) a += M[2 * i][2 * j];
        for (int j = 2; j < 4; ++j) b += M[2 * i][2 * j];
    }
    soft([&] { oabs("sum_{i,j in {1,2}} M_ij", a, 8.0 / 3.0, 1e-13); });
    soft([&] { oabs("sum_{i in {1,2}, j in {3,4}} M_ij", b, 4.0 / 3.0, 1e-13); });
    soft_finish();
}

TEST_NOTE("c_06b-6", "throws in q4_mass, q4_mass_lumped") {
    begin("c_06b-6");
    const double bad[4] = {0.0, -1.0, NaN, INF};
    const char* bn[4] = {"0", "-1", "NaN", "+inf"};
    for (int i = 0; i < 4; ++i) {
        soft([&] { ocheck(std::string("q4_mass throws rho=") + bn[i], throws([&] { q4_mass(UX, UZ, bad[i]); }), "throws"); });
        soft([&] { ocheck(std::string("q4_mass_lumped throws rho=") + bn[i], throws([&] { q4_mass_lumped(UX, UZ, bad[i]); }), "throws"); });
    }
    V4 xinf = UX;
    xinf[2] = INF;
    const V4* ex[4] = {&xinf, &QPX, &WX, &LX};
    const V4* ez[4] = {&UZ, &QPZ, &WZ, &LZ};
    const char* en[4] = {"x3=+inf", "Q'", "W", "L"};
    for (int g = 0; g < 4; ++g) {
        const std::string n = std::string(" ") + en[g];
        soft([&] { ocheck("q4_mass throws" + n, throws([&] { q4_mass(*ex[g], *ez[g], 1.0); }), "throws"); });
        soft([&] { ocheck("q4_mass_lumped throws" + n, throws([&] { q4_mass_lumped(*ex[g], *ez[g], 1.0); }), "throws"); });
    }
    soft_finish();
}

int main() { return tf::run_all(); }
