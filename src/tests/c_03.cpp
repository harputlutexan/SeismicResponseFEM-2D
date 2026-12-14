// Test c_03 (stage 3): Q4 shape functions. Gate ID c_03, rows c_03-1 ... c_03-8 (one PASS line per row).
// Source of all values and tolerances: docs/math/03_q4_shape_functions.md, Part A, A3 (T1, T2, hand data).
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>

#include "../q4_shape.hpp"
#include "testfw.hpp"

using namespace seis2d;

namespace {
const char* g_row = "";
int g_soft_failed = 0;

// Row-local soft checking: every sub-case runs and prints its observed value; the row fails at the end.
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

// Observed-value lines start with two spaces (not counted by the gate). All limits here are absolute.
void oabs(const std::string& what, double got, double want, double tol) {
    std::printf("  obs %s %s observed %.15g expected %.15g limit %.3g abs\n", g_row, what.c_str(), got, want, tol);
    tf::abs(what.c_str(), got, want, tol);
}
void ocheck(const std::string& what, bool ok, const char* limit) {
    std::printf("  obs %s %s observed %s limit %s\n", g_row, what.c_str(), ok ? "true" : "false", limit);
    if (!ok) throw tf::Failure(what + ": condition not met (" + limit + ")");
}

// Literals from A3 (test uses +-1/sqrt3 as literals).
const double g = 0.5773502691896258;
const double a = 0.622008467928146, b = 0.166666666666667, c = 0.0446581987385205;
const double p = 0.394337567297406, q = 0.105662432702594;

struct Pt {
    const char* name;
    double xi, eta;
};
const Pt kC = {"C", 0.0, 0.0};
const Pt kGP[4] = {{"GP1", -g, -g}, {"GP2", +g, -g}, {"GP3", +g, +g}, {"GP4", -g, +g}};
const Pt kP1 = {"P1", 0.3, -0.7}, kP2 = {"P2", -0.9, 0.55}, kP3 = {"P3", 1.5, -2.0};

std::string lab(const char* quantity, const Pt& pt, int i = 0) {
    std::string s = std::string(quantity) + " @" + pt.name;
    if (i > 0) s += " i=" + std::to_string(i);
    return s;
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

// Kronecker checker: M[i][j] = N_i at point j; returns the number of entries with |M - delta| > tol and
// records them in diff[i][j].
int kronecker(const std::array<std::array<double, 2>, 4>& pts, bool diff[4][4], double tol) {
    int n = 0;
    for (int j = 0; j < 4; ++j) {
        const Q4Shape s = q4_shape(pts[j][0], pts[j][1]);
        for (int i = 0; i < 4; ++i) {
            const double want = (i == j) ? 1.0 : 0.0;
            diff[i][j] = !(std::fabs(s.N[i] - want) <= tol);
            if (diff[i][j]) ++n;
        }
    }
    return n;
}
}  // namespace

TEST_NOTE("c_03-1", "Kronecker at nodes, control node order") {
    begin("c_03-1");
    // Main: nodes in the order of (S3.1).
    for (int j = 0; j < 4; ++j) {
        const Q4Shape s = q4_shape(q4_xi[j], q4_eta[j]);
        for (int i = 0; i < 4; ++i)
            soft([&] {
                oabs("N_" + std::to_string(i + 1) + " at node " + std::to_string(j + 1), s.N[i], i == j ? 1.0 : 0.0,
                     1e-15);
            });
    }
    // Control: wrong order (-1,-1),(-1,1),(1,1),(1,-1); passes only if exactly the 4 entries
    // (2,2),(4,2),(2,4),(4,4) (read as (i,j), 1-based) differ by 1.
    const std::array<std::array<double, 2>, 4> wrong = {{{-1.0, -1.0}, {-1.0, +1.0}, {+1.0, +1.0}, {+1.0, -1.0}}};
    bool diff[4][4];
    const int n = kronecker(wrong, diff, 1e-15);
    soft([&] { ocheck("control: number of differing entries", n == 4, "exactly 4 of 16"); });
    const int want[4][2] = {{2, 2}, {4, 2}, {2, 4}, {4, 4}};
    for (const auto& w : want)
        soft([&] {
            ocheck("control: entry (" + std::to_string(w[0]) + "," + std::to_string(w[1]) + ") differs",
                   diff[w[0] - 1][w[1] - 1], "differs by 1");
        });
    // The differing entries are 1 in size (|N - delta| = 1): checked with the absolute limit.
    {
        const Q4Shape s2 = q4_shape(-1.0, +1.0), s4 = q4_shape(+1.0, -1.0);
        soft([&] { oabs("control: N_2 at point 2 (expected delta 1, got 0)", std::fabs(s2.N[1] - 1.0), 1.0, 1e-15); });
        soft([&] { oabs("control: N_4 at point 2 (expected delta 0, got 1)", std::fabs(s2.N[3] - 0.0), 1.0, 1e-15); });
        soft([&] { oabs("control: N_2 at point 4 (expected delta 0, got 1)", std::fabs(s4.N[1] - 0.0), 1.0, 1e-15); });
        soft([&] { oabs("control: N_4 at point 4 (expected delta 1, got 0)", std::fabs(s4.N[3] - 1.0), 1.0, 1e-15); });
    }
    soft_finish();
}

TEST_NOTE("c_03-2", "partition of unity, derivative sums, P3 values") {
    begin("c_03-2");
    const Pt pts[8] = {kC, kGP[0], kGP[1], kGP[2], kGP[3], kP1, kP2, kP3};
    for (const Pt& pt : pts) {
        const Q4Shape s = q4_shape(pt.xi, pt.eta);
        const double sn = s.N[0] + s.N[1] + s.N[2] + s.N[3];
        const double sx = s.dNdxi[0] + s.dNdxi[1] + s.dNdxi[2] + s.dNdxi[3];
        const double se = s.dNdeta[0] + s.dNdeta[1] + s.dNdeta[2] + s.dNdeta[3];
        soft([&] { oabs(lab("sum N", pt), sn, 1.0, 1e-14); });
        soft([&] { oabs(lab("sum dN/dxi", pt), sx, 0.0, 1e-14); });
        soft([&] { oabs(lab("sum dN/deta", pt), se, 0.0, 1e-14); });
    }
    const double wantN[4] = {-0.375, 1.875, -0.625, 0.125};
    const Q4Shape s = q4_shape(kP3.xi, kP3.eta);
    for (int i = 0; i < 4; ++i) soft([&] { oabs(lab("N", kP3, i + 1), s.N[i], wantN[i], 1e-14); });
    soft_finish();
}

TEST_NOTE("c_03-3", "centre values (S3.7)") {
    begin("c_03-3");
    const Q4Shape s = q4_shape(0.0, 0.0);
    const double dxi[4] = {-0.25, +0.25, +0.25, -0.25};
    const double deta[4] = {-0.25, -0.25, +0.25, +0.25};
    for (int i = 0; i < 4; ++i) {
        soft([&] { oabs(lab("N", kC, i + 1), s.N[i], 0.25, 1e-15); });
        soft([&] { oabs(lab("dN/dxi", kC, i + 1), s.dNdxi[i], dxi[i], 1e-15); });
        soft([&] { oabs(lab("dN/deta", kC, i + 1), s.dNdeta[i], deta[i], 1e-15); });
    }
    soft_finish();
}

TEST_NOTE("c_03-4", "Gauss-point values, table T1 and constants") {
    begin("c_03-4");
    // T1 constants: formulas of (S3.8) from g against the printed digits.
    soft([&] { oabs("a = (1+g)^2/4", (1 + g) * (1 + g) / 4, a, 1e-13); });
    soft([&] { oabs("b = (1-g^2)/4", (1 - g * g) / 4, b, 1e-13); });
    soft([&] { oabs("c = (1-g)^2/4", (1 - g) * (1 - g) / 4, c, 1e-13); });
    soft([&] { oabs("p = (1+g)/4", (1 + g) / 4, p, 1e-13); });
    soft([&] { oabs("q = (1-g)/4", (1 - g) / 4, q, 1e-13); });
    soft([&] { oabs("a+2b+c", a + 2 * b + c, 1.0, 1e-13); });
    soft([&] { oabs("p+q", p + q, 0.5, 1e-13); });
    const double N[4][4] = {{a, b, c, b}, {b, a, b, c}, {c, b, a, b}, {b, c, b, a}};
    const double X[4][4] = {{-p, p, q, -q}, {-p, p, q, -q}, {-q, q, p, -p}, {-q, q, p, -p}};
    const double E[4][4] = {{-p, -q, q, p}, {-q, -p, p, q}, {-q, -p, p, q}, {-p, -q, q, p}};
    for (int k = 0; k < 4; ++k) {
        const Q4Shape s = q4_shape(kGP[k].xi, kGP[k].eta);
        for (int i = 0; i < 4; ++i) {
            soft([&] { oabs(lab("N", kGP[k], i + 1), s.N[i], N[k][i], 1e-13); });
            soft([&] { oabs(lab("dN/dxi", kGP[k], i + 1), s.dNdxi[i], X[k][i], 1e-13); });
            soft([&] { oabs(lab("dN/deta", kGP[k], i + 1), s.dNdeta[i], E[k][i], 1e-13); });
        }
    }
    soft_finish();
}

namespace {
// sum_i (N, dN/dxi, dN/deta)_i f_i at a point.
std::array<double, 3> interp(const Pt& pt, const double f[4]) {
    const Q4Shape s = q4_shape(pt.xi, pt.eta);
    std::array<double, 3> r{0.0, 0.0, 0.0};
    for (int i = 0; i < 4; ++i) {
        r[0] += s.N[i] * f[i];
        r[1] += s.dNdxi[i] * f[i];
        r[2] += s.dNdeta[i] * f[i];
    }
    return r;
}
}  // namespace

TEST_NOTE("c_03-5", "completeness, f = 2 + 3 xi - 5 eta") {
    begin("c_03-5");
    const double fi[4] = {4.0, 10.0, 0.0, -6.0};
    const Pt pts[7] = {kC, kGP[0], kGP[1], kGP[2], kGP[3], kP1, kP3};
    const double want[7] = {2.0, 3.154700538379252, 6.618802153517006, 0.845299461620748,
                            -2.618802153517006, 6.4, 16.5};
    for (int k = 0; k < 7; ++k) {
        const auto r = interp(pts[k], fi);
        soft([&] { oabs(lab("sum N f", pts[k]), r[0], want[k], 1e-13); });
        soft([&] { oabs(lab("sum dN/dxi f", pts[k]), r[1], 3.0, 1e-13); });
        soft([&] { oabs(lab("sum dN/deta f", pts[k]), r[2], -5.0, 1e-13); });
    }
    soft_finish();
}

TEST_NOTE("c_03-6", "completeness, f = xi eta (S3.5)") {
    begin("c_03-6");
    const double fi[4] = {1.0, -1.0, 1.0, -1.0};
    const Pt pts[7] = {kC, kGP[0], kGP[1], kGP[2], kGP[3], kP1, kP3};
    const double third = 0.333333333333333;
    const double wf[7] = {0.0, third, -third, third, -third, -0.21, -3.0};
    const double wx[7] = {0.0, -g, -g, +g, +g, -0.7, -2.0};  // equals eta
    const double we[7] = {0.0, -g, +g, +g, -g, 0.3, 1.5};    // equals xi
    for (int k = 0; k < 7; ++k) {
        const auto r = interp(pts[k], fi);
        soft([&] { oabs(lab("sum N f", pts[k]), r[0], wf[k], 1e-13); });
        soft([&] { oabs(lab("sum dN/dxi f", pts[k]), r[1], wx[k], 1e-13); });
        soft([&] { oabs(lab("sum dN/deta f", pts[k]), r[2], we[k], 1e-13); });
    }
    soft_finish();
}

TEST_NOTE("c_03-7", "orientation D0 and A, accepted iff D0 > 0") {
    begin("c_03-7");
    struct El {
        const char* name;
        double x[4], z[4];
        double D0, A;
        bool accepted;
    };
    const El els[5] = {
        {"E1", {0, 1, 1, 0}, {0, 0, 1, 1}, 0.25, 1.0, true},
        {"E2 (control)", {0, 0, 1, 1}, {0, 1, 1, 0}, -0.25, -1.0, false},
        {"E3", {0, 2, 1, 0}, {0, 0, 1, 1}, 0.375, 1.5, true},
        {"E4 (control)", {0, 0, 1, 2}, {0, 1, 1, 0}, -0.375, -1.5, false},
        {"E5", {0, 3, 4, 1}, {0, 1, 3, 2}, 1.25, 5.0, true},
    };
    const Q4Shape s = q4_shape(0.0, 0.0);
    for (const El& e : els) {
        double xxi = 0, xeta = 0, zxi = 0, zeta = 0;
        for (int i = 0; i < 4; ++i) {
            xxi += s.dNdxi[i] * e.x[i];
            xeta += s.dNdeta[i] * e.x[i];
            zxi += s.dNdxi[i] * e.z[i];
            zeta += s.dNdeta[i] * e.z[i];
        }
        const double D0 = xxi * zeta - xeta * zxi;
        double A = 0.0;
        for (int i = 0; i < 4; ++i) {
            const int j = (i + 1) % 4;
            A += e.x[i] * e.z[j] - e.x[j] * e.z[i];
        }
        A *= 0.5;
        const std::string n = e.name;
        soft([&] { oabs(n + " D0", D0, e.D0, 1e-15); });
        soft([&] { oabs(n + " A", A, e.A, 1e-15); });
        soft([&] { oabs(n + " D0 - A/4", D0 - A / 4.0, 0.0, 1e-15); });
        // The sign check: accepted iff D0 > 0; a control passes only if it is rejected.
        soft([&] { ocheck(n + (e.accepted ? " accepted (D0 > 0)" : " rejected (D0 <= 0)"), (D0 > 0.0) == e.accepted,
                          e.accepted ? "D0 > 0" : "D0 <= 0"); });
    }
    soft_finish();
}

TEST_NOTE("c_03-8", "non-finite input throws") {
    begin("c_03-8");
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const double bad[3] = {nan, inf, -inf};
    const char* nm[3] = {"NaN", "+inf", "-inf"};
    for (int k = 0; k < 3; ++k) {
        soft([&] { ocheck(std::string("xi = ") + nm[k] + " throws", throws([&] { q4_shape(bad[k], 0.0); }), "6 of 6 throw"); });
        soft([&] { ocheck(std::string("eta = ") + nm[k] + " throws", throws([&] { q4_shape(0.0, bad[k]); }), "6 of 6 throw"); });
    }
    soft_finish();
}

int main() { return tf::run_all(); }
