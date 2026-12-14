// Test c_05 (stage 5): volumetric rows, three variants, indicator S_v, kappa/G, probe. Gate ID c_05, rows 1-6.
// Source of all values and tolerances: docs/math/05_locking_and_q4_variant.md, Part A, A3 (element Q of stage 4).
#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <limits>

#include "../q4_element.hpp"
#include "../q4_locking.hpp"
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

using V4 = std::array<double, 4>;
const V4 QX = {0, 2, 2.5, 0}, QZ = {0, 0, 1.5, 1};  // element Q of stage 4
const Q4Variant kVar[3] = {Q4Variant::plain, Q4Variant::selective, Q4Variant::bbar};
const char* kVarName[3] = {"plain", "selective", "bbar"};

// Modes of A3, DOF order.
const Q4Row M1 = {0, 0, 2, 0, 2.5, 1.5, 0, 1};
const Q4Row M2 = {1, 0, -1, 0, 1, 0, -1, 0};
const Q4Row M3 = {-1, 0, 1, 0, 1, 0, -1, 0};
const Q4Row Mz = {0, -1, 0, -1, 0, 1, 0, 1};

template <class F>
bool throws(F f) {
    try {
        f();
    } catch (const std::invalid_argument&) {
        return true;
    }
    return false;
}
}  // namespace

TEST_NOTE("c_05-1", "Q: point lists, weights, b_v(0,0)") {
    begin("c_05-1");
    const size_t sizes[3] = {4, 1, 1};
    const double bexp[8] = {-0.181818181818182, -0.363636363636364, 0.272727272727273, -0.454545454545455,
                            0.181818181818182,  0.363636363636364,  -0.272727272727273, 0.454545454545455};
    for (int v = 0; v < 3; ++v) {
        const std::vector<VolPoint> pts = q4_vol_points(kVar[v], QX, QZ);
        const std::string n = std::string(" ") + kVarName[v];
        soft([&] { oabs("size" + n, static_cast<double>(pts.size()), static_cast<double>(sizes[v]), 0.0); });
        double sw = 0.0;
        for (const VolPoint& p : pts) sw += p.W;
        soft([&] { oabs("sum W" + n, sw, 2.75, 1e-14); });
        if (v >= 1 && pts.size() == 1)
            for (int i = 0; i < 8; ++i)
                soft([&] { oabs("b[" + std::to_string(i) + "]" + n, pts[0].b[i], bexp[i], 1e-14); });
    }
    soft_finish();
}

TEST_NOTE("c_05-2", "M1: S_v = 11 for the three variants") {
    begin("c_05-2");
    for (int v = 0; v < 3; ++v)
        soft([&] { oabs(std::string("S_v M1 ") + kVarName[v], q4_vol_energy(kVar[v], QX, QZ, M1, 1.0).Sv, 11.0, 1e-13); });
    soft_finish();
}

TEST_NOTE("c_05-3", "M2: S_v plain 25487/32037, selective 0, bbar 0") {
    begin("c_05-3");
    const double want[3] = {0.795548896588319, 0.0, 0.0};
    for (int v = 0; v < 3; ++v)
        soft([&] { oabs(std::string("S_v M2 ") + kVarName[v], q4_vol_energy(kVar[v], QX, QZ, M2, 1.0).Sv, want[v], 1e-13); });
    soft_finish();
}

TEST_NOTE("c_05-4", "M3: S_v plain 73022/32037, selective = bbar = 25/11") {
    begin("c_05-4");
    const double want[3] = {2.279302056996597, 2.272727272727273, 2.272727272727273};
    for (int v = 0; v < 3; ++v)
        soft([&] { oabs(std::string("S_v M3 ") + kVarName[v], q4_vol_energy(kVar[v], QX, QZ, M3, 1.0).Sv, want[v], 1e-13); });
    soft_finish();
}

TEST_NOTE("c_05-5", "kappa/G and U_v/G for nu = 0.49, 0.4999") {
    begin("c_05-5");
    const double nus[2] = {0.49, 0.4999};
    const double kg[2] = {50.0, 5000.0};
    for (int j = 0; j < 2; ++j) {
        const std::string nn = j == 0 ? " nu=0.49" : " nu=0.4999";
        const double k = kappa_over_G(nus[j]);
        soft([&] { orel("kappa/G" + nn, k, kg[j], 1e-11); });
        // Expected U_v/G per mode and variant (plain, selective, bbar), from A3.
        const double m1[3] = {j ? 27500.0 : 275.0, j ? 27500.0 : 275.0, j ? 27500.0 : 275.0};
        const double m2[3] = {j ? 1988.8722414707975 : 19.888722414707975, 0.0, 0.0};
        const double m3[3] = {j ? 5698.2551424914925 : 56.982551424914925, j ? 62500.0 / 11.0 : 625.0 / 11.0,
                              j ? 62500.0 / 11.0 : 625.0 / 11.0};
        const double* want[3] = {m1, m2, m3};
        const Q4Row* mode[3] = {&M1, &M2, &M3};
        const char* mn[3] = {"M1", "M2", "M3"};
        for (int m = 0; m < 3; ++m)
            for (int v = 0; v < 3; ++v) {
                const std::string w = std::string("U_v/G ") + mn[m] + " " + kVarName[v] + nn;
                soft([&] {
                    const double got = q4_vol_energy(kVar[v], QX, QZ, *mode[m], k).UvOverG;
                    if (want[m][v] == 0.0)
                        oabs(w, got, 0.0, 1e-13);
                    else
                        orel(w, got, want[m][v], 1e-12);
                });
            }
    }
    const double bad[4] = {0.5, -0.1, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()};
    const char* bn[4] = {"0.5", "-0.1", "NaN", "+inf"};
    for (int i = 0; i < 4; ++i)
        soft([&] { ocheck(std::string("kappa_over_G throws ") + bn[i], throws([&] { kappa_over_G(bad[i]); }), "throws"); });
    // Review T1/T3: q4_vol_points, q4_vol_energy, q4_vol_probe throw for detJ <= 0 (reversed control Q' of stage 4) and for
    // non-finite node coordinates (header policy).
    const V4 QPX = {0, 0, 2.5, 2}, QPZ = {0, 1, 1.5, 0};
    V4 xinf = QX, xnan = QX, zinf = QZ;
    xinf[0] = std::numeric_limits<double>::infinity();
    xnan[2] = std::numeric_limits<double>::quiet_NaN();
    zinf[1] = -std::numeric_limits<double>::infinity();
    const V4* gx[4] = {&QPX, &xinf, &xnan, &QX};
    const V4* gz[4] = {&QPZ, &QZ, &QZ, &zinf};
    const char* gn[4] = {"detJ<=0 (Q')", "x=+inf", "x=NaN", "z=-inf"};
    for (int g = 0; g < 4; ++g)
        for (int v = 0; v < 3; ++v) {
            const std::string n = std::string(" ") + gn[g] + " " + kVarName[v];
            soft([&] { ocheck("q4_vol_points throws" + n, throws([&] { q4_vol_points(kVar[v], *gx[g], *gz[g]); }), "throws"); });
            soft([&] { ocheck("q4_vol_energy throws" + n, throws([&] { q4_vol_energy(kVar[v], *gx[g], *gz[g], M1, 1.0); }), "throws"); });
            if (v == 0) soft([&] { ocheck("q4_vol_probe throws" + n, throws([&] { q4_vol_probe(*gx[g], *gz[g], M1); }), "throws"); });
        }
    // Non-finite u (coordinator decision 2026-12-08): energy for 3 variants, probe once, +inf and NaN.
    for (double x : {std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
        Q4Row ub = M1;
        ub[3] = x;
        const std::string n = x > 0.0 ? " u=+inf" : " u=NaN";
        for (int v = 0; v < 3; ++v)
            soft([&] { ocheck("q4_vol_energy throws" + n + " " + kVarName[v], throws([&] { q4_vol_energy(kVar[v], QX, QZ, ub, 1.0); }), "throws"); });
        soft([&] { ocheck("q4_vol_probe throws" + n, throws([&] { q4_vol_probe(QX, QZ, ub); }), "throws"); });
    }
    soft_finish();
}

TEST_NOTE("c_05-6", "probe (S5.6) M3, M2, Mz; rank and null dimensions") {
    begin("c_05-6");
    struct Case {
        const char* name;
        const Q4Row* u;
        double c0, cxi, ceta;
    };
    const Case cs[3] = {{"M3", &M3, 0.625, 0.125, 0.0}, {"M2", &M2, 0.0, -0.125, 0.625}, {"Mz", &Mz, 1.125, 0.0, 0.125}};
    for (const Case& c : cs) {
        const VolProbe p = q4_vol_probe(QX, QZ, *c.u);
        const std::string n = std::string(" ") + c.name;
        soft([&] { oabs("c0" + n, p.c0, c.c0, 1e-14); });
        soft([&] { oabs("c_xi" + n, p.c_xi, c.cxi, 1e-14); });
        soft([&] { oabs("c_eta" + n, p.c_eta, c.ceta, 1e-14); });
        soft([&] { oabs("V1+V3-V2-V4" + n, p.V[0] + p.V[2] - p.V[1] - p.V[3], 0.0, 1e-14); });
    }
    // 3x3 matrix of the probes (rows c0, c_xi, c_eta; columns M3, M2, Mz); determinant by cofactor expansion.
    double a[3][3];
    for (int j = 0; j < 3; ++j) {
        const VolProbe p = q4_vol_probe(QX, QZ, *cs[j].u);
        a[0][j] = p.c0;
        a[1][j] = p.c_xi;
        a[2][j] = p.c_eta;
    }
    const double det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) +
                       a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    soft([&] { oabs("det 3x3 = 5/64", det, 0.078125, 1e-14); });
    // Independent volumetric constraints, derived from the computed objects (review T1): plain: the probe matrix has det != 0, so
    // rank 3 (the 4th constraint is dependent by V1+V3 = V2+V4); selective and B-bar: one point whose computed b_v row is
    // non-zero, so rank 1. n = 8 - rank.
    const int rank_plain = std::fabs(det) > 1e-14 ? 3 : 0;
    soft([&] { oabs("n_(1)", 8 - rank_plain, 5, 0.0); });
    for (int v = 1; v < 3; ++v) {
        const std::vector<VolPoint> pts = q4_vol_points(kVar[v], QX, QZ);
        double bmax = 0.0;
        if (pts.size() == 1)  // size checked before pts[0] (S5 follow-up ii)
            for (double bi : pts[0].b) bmax = std::fmax(bmax, std::fabs(bi));
        const int rank_v = (pts.size() == 1 && bmax > 1e-14) ? 1 : 0;
        soft([&] { oabs(std::string("n_(") + std::to_string(v + 1) + ")", 8 - rank_v, 7, 0.0); });
    }
    soft_finish();
}

int main() { return tf::run_all(); }
