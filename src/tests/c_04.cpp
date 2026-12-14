// Test c_04 (stage 4): Jacobian, B matrix, Gauss rule. Gate IDs c_04a (rows 1-5) and c_04b (rows 1-6).
// Source of all values and tolerances: docs/math/04_jacobian_and_b.md, Part A, A3 (elements R, R', L, Q, Q', W).
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>

#include "../q4_element.hpp"
#include "../q4_shape.hpp"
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

// Observed-value lines start with two spaces (not counted by the gate). All limits are absolute;
// an expected 0 is compared with the absolute limit (tol 0 = exact).
void oabs(const std::string& what, double got, double want, double tol) {
    std::printf("  obs %s %s observed %.15g expected %.15g limit %.3g abs\n", g_row, what.c_str(), got, want, tol);
    tf::abs(what.c_str(), got, want, tol);
}
void ocheck(const std::string& what, bool ok, const char* limit) {
    std::printf("  obs %s %s observed %s limit %s\n", g_row, what.c_str(), ok ? "true" : "false", limit);
    if (!ok) throw tf::Failure(what + ": condition not met (" + limit + ")");
}

using V4 = std::array<double, 4>;

// Literals from A3.
const double g = 0.5773502691896258;
const double p = 0.394337567297406, q = 0.105662432702594;
const double kSqrt3 = 1.7320508075688772;

struct Elem {
    V4 x, z;
};
const Elem R = {{1, 5, 5, 1}, {3, 3, 5, 5}};
const Elem Rp = {{1, 1, 5, 5}, {3, 5, 5, 3}};
const Elem L = {{0, 1, 2, 3}, {0, 0, 0, 0}};
const Elem Q = {{0, 2, 2.5, 0}, {0, 0, 1.5, 1}};
const Elem Qp = {{0, 0, 2.5, 2}, {0, 1, 1.5, 0}};
const Elem W = {{0, 4, 0.5, 0}, {0, 0, 0.5, 4}};

struct Pt {
    const char* name;
    double xi, eta;
};
const Pt kC = {"C", 0.0, 0.0};
const Pt kGP[4] = {{"GP1", -g, -g}, {"GP2", +g, -g}, {"GP3", +g, +g}, {"GP4", -g, +g}};

// det J computed here independently of the module (no sign policy), from (S4.1)-(S4.2) and q4_shape only.
double raw_detJ(const Elem& e, double xi, double eta) {
    const Q4Shape s = q4_shape(xi, eta);
    double xx = 0, xe = 0, zx = 0, ze = 0;
    for (int i = 0; i < 4; ++i) {
        xx += s.dNdxi[i] * e.x[i];
        xe += s.dNdeta[i] * e.x[i];
        zx += s.dNdxi[i] * e.z[i];
        ze += s.dNdeta[i] * e.z[i];
    }
    return xx * ze - zx * xe;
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

// T1 of stage 3 (derivatives of N at the Gauss points, order GP1-4).
const double T1X[4][4] = {{-p, p, q, -q}, {-p, p, q, -q}, {-q, q, p, -p}, {-q, q, p, -p}};
const double T1E[4][4] = {{-p, -q, q, p}, {-q, -p, p, q}, {-q, -p, p, q}, {-p, -q, q, p}};
}  // namespace

TEST_NOTE("c_04a-1", "R: J and det J at C, GP1-4") {
    begin("c_04a-1");
    const Pt pts[5] = {kC, kGP[0], kGP[1], kGP[2], kGP[3]};
    for (const Pt& pt : pts) {
        const Q4Geometry r = q4_geometry(pt.xi, pt.eta, R.x, R.z);
        const std::string n = std::string(" @") + pt.name;
        soft([&] { oabs("x_xi" + n, r.x_xi, 2.0, 1e-14); });
        soft([&] { oabs("z_xi" + n, r.z_xi, 0.0, 1e-14); });
        soft([&] { oabs("x_eta" + n, r.x_eta, 0.0, 1e-14); });
        soft([&] { oabs("z_eta" + n, r.z_eta, 1.0, 1e-14); });
        soft([&] { oabs("detJ" + n, r.detJ, 2.0, 1e-14); });
    }
    soft_finish();
}

TEST_NOTE("c_04a-2", "R: dN/dx, dN/dz at GP1-4, sums") {
    begin("c_04a-2");
    for (int k = 0; k < 4; ++k) {
        const Q4Geometry r = q4_geometry(kGP[k].xi, kGP[k].eta, R.x, R.z);
        double sx = 0, sz = 0;
        for (int i = 0; i < 4; ++i) {
            const std::string n = " i=" + std::to_string(i + 1) + " @" + kGP[k].name;
            soft([&] { oabs("N_x" + n, r.dNdx[i], 0.5 * T1X[k][i], 1e-13); });
            soft([&] { oabs("N_z" + n, r.dNdz[i], T1E[k][i], 1e-13); });
            sx += r.dNdx[i];
            sz += r.dNdz[i];
        }
        soft([&] { oabs(std::string("sum N_x @") + kGP[k].name, sx, 0.0, 1e-13); });
        soft([&] { oabs(std::string("sum N_z @") + kGP[k].name, sz, 0.0, 1e-13); });
    }
    // GP1 printed digits of A3.
    const Q4Geometry r = q4_geometry(-g, -g, R.x, R.z);
    const double nx[4] = {-0.197168783648703, 0.197168783648703, 0.0528312163512968, -0.0528312163512968};
    for (int i = 0; i < 4; ++i)
        soft([&] { oabs("N_x GP1 printed i=" + std::to_string(i + 1), r.dNdx[i], nx[i], 1e-13); });
    soft_finish();
}

TEST_NOTE("c_04a-3", "R: B at GP1") {
    begin("c_04a-3");
    const Q4Geometry r = q4_geometry(-g, -g, R.x, R.z);
    const Q4B B = q4_b_matrix(r.dNdx, r.dNdz);
    const double w1[8] = {-p / 2, 0, p / 2, 0, q / 2, 0, -q / 2, 0};
    const double w2[8] = {0, -p, 0, -q, 0, q, 0, p};
    const double w3[8] = {-p, -p / 2, -q, p / 2, q, q / 2, p, -q / 2};
    const double* w[3] = {w1, w2, w3};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 8; ++j) {
            const bool structural_zero = (i < 2) && w[i][j] == 0.0;
            soft([&] {
                oabs("B(" + std::to_string(i + 1) + "," + std::to_string(j + 1) + ")" + (structural_zero ? " structural zero" : ""),
                     B[i][j], w[i][j], structural_zero ? 0.0 : 1e-13);
            });
        }
    int nz = 0;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 8; ++j)
            if (w[i][j] == 0.0 && B[i][j] == 0.0) ++nz;
    soft([&] { ocheck("exact structural zeros in rows 1 and 2", nz == 8, "8 of 8 (4 each)"); });
    soft_finish();
}

TEST_NOTE("c_04a-4", "q4_gauss; area of R") {
    begin("c_04a-4");
    const auto gp = q4_gauss();
    const double sx[4] = {-g, +g, +g, -g}, se[4] = {-g, -g, +g, +g};
    double sw = 0;
    for (int k = 0; k < 4; ++k) {
        const std::string n = std::string(" ") + kGP[k].name;
        soft([&] { oabs("xi" + n, gp[k].xi, sx[k], 1e-14); });
        soft([&] { oabs("eta" + n, gp[k].eta, se[k], 1e-14); });
        soft([&] { oabs("w" + n, gp[k].w, 1.0, 1e-14); });
        sw += gp[k].w;
    }
    soft([&] { oabs("sum w", sw, 4.0, 1e-14); });
    soft([&] { oabs("q4_area(R)", q4_area(R.x, R.z), 8.0, 1e-14); });
    soft_finish();
}

TEST_NOTE("c_04a-5", "controls: R', L, NaN, inf throw") {
    begin("c_04a-5");
    for (int k = 0; k < 4; ++k) {
        const double d = raw_detJ(Rp, kGP[k].xi, kGP[k].eta);
        soft([&] { oabs(std::string("R' raw detJ @") + kGP[k].name, d, -2.0, 1e-14); });
        soft([&] {
            ocheck(std::string("R' throws @") + kGP[k].name, throws([&] { q4_geometry(kGP[k].xi, kGP[k].eta, Rp.x, Rp.z); }),
                   "throws");
        });
    }
    soft([&] { ocheck("R' q4_area throws", throws([&] { q4_area(Rp.x, Rp.z); }), "throws"); });
    soft([&] { oabs("L raw detJ @GP1", raw_detJ(L, -g, -g), 0.0, 0.0); });
    soft([&] { ocheck("L throws @GP1 (detJ = 0 exactly)", throws([&] { q4_geometry(-g, -g, L.x, L.z); }), "throws"); });
    soft([&] { ocheck("L q4_area throws", throws([&] { q4_area(L.x, L.z); }), "throws"); });
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    soft([&] { ocheck("xi = NaN throws", throws([&] { q4_geometry(nan, 0.0, R.x, R.z); }), "throws"); });
    V4 xb = R.x;
    xb[2] = inf;
    soft([&] { ocheck("x_3 = +inf throws", throws([&] { q4_geometry(0.0, 0.0, xb, R.z); }), "throws"); });
    soft_finish();
}

TEST_NOTE("c_04b-1", "Q: det J at C, GP1-4, area") {
    begin("c_04b-1");
    const Pt pts[5] = {kC, kGP[0], kGP[1], kGP[2], kGP[3]};
    const double want[5] = {0.6875, 0.579246824526945, 0.723584391824352, 0.795753175473055, 0.651415608175648};
    for (int k = 0; k < 5; ++k) {
        const Q4Geometry r = q4_geometry(pts[k].xi, pts[k].eta, Q.x, Q.z);
        soft([&] { oabs(std::string("detJ @") + pts[k].name, r.detJ, want[k], 1e-13); });
        soft([&] { oabs(std::string("detJ @") + pts[k].name + " vs 11/16 + xi/8 + eta/16", r.detJ,
                        11.0 / 16.0 + pts[k].xi / 8.0 + pts[k].eta / 16.0, 1e-13); });
        soft([&] { ocheck(std::string("detJ > 0 @") + pts[k].name, r.detJ > 0.0, "> 0"); });
    }
    soft([&] { oabs("q4_area(Q)", q4_area(Q.x, Q.z), 2.75, 1e-13); });
    soft_finish();
}

TEST_NOTE("c_04b-2", "Q: first moments by Gauss sum") {
    begin("c_04b-2");
    double mx = 0, mz = 0;
    for (const GaussPoint& gp : q4_gauss()) {
        const Q4Shape s = q4_shape(gp.xi, gp.eta);
        double x = 0, z = 0;
        for (int i = 0; i < 4; ++i) {
            x += s.N[i] * Q.x[i];  // (S3.6)
            z += s.N[i] * Q.z[i];
        }
        const double d = q4_geometry(gp.xi, gp.eta, Q.x, Q.z).detJ;
        mx += gp.w * x * d;
        mz += gp.w * z * d;
    }
    soft([&] { oabs("sum w x detJ", mx, 79.0 / 24.0, 1e-13); });
    soft([&] { oabs("sum w z detJ", mz, 43.0 / 24.0, 1e-13); });
    soft([&] { oabs("sum w x detJ vs printed 3.29166666666667", mx, 3.29166666666667, 1e-13); });
    soft([&] { oabs("sum w z detJ vs printed 1.79166666666667", mz, 1.79166666666667, 1e-13); });
    soft_finish();
}

TEST_NOTE("c_04b-3", "Q, GP2: J, dN/dx, dN/dz, transpose control") {
    begin("c_04b-3");
    const Q4Geometry r = q4_geometry(+g, -g, Q.x, Q.z);
    soft([&] { oabs("x_xi", r.x_xi, 1.052831216351297, 1e-12); });
    soft([&] { oabs("z_xi", r.z_xi, 0.052831216351297, 1e-12); });
    soft([&] { oabs("x_eta", r.x_eta, 0.197168783648703, 1e-12); });
    soft([&] { oabs("z_eta", r.z_eta, 0.697168783648703, 1e-12); });
    soft([&] { oabs("detJ", r.detJ, 0.723584391824352, 1e-12); });
    const double s3 = kSqrt3;
    const double nx[4] = {(-31 - 21 * s3) / 181, (48 + 15 * s3) / 181, (34 - 12 * s3) / 181, (-51 + 18 * s3) / 181};
    const double nz[4] = {(-69 + 35 * s3) / 181, (-80 - 25 * s3) / 181, (64 + 20 * s3) / 181, (85 - 30 * s3) / 181};
    const double nxp[4] = {-0.372226889275947, 0.408733492339962, 0.073013206128030, -0.109519809192045};
    const double nzp[4] = {-0.046288517873422, -0.681222487233270, 0.544977989786616, 0.182533015320076};
    for (int i = 0; i < 4; ++i) {
        const std::string n = " i=" + std::to_string(i + 1);
        soft([&] { oabs("N_x" + n + " closed form", r.dNdx[i], nx[i], 1e-12); });
        soft([&] { oabs("N_x" + n + " printed", r.dNdx[i], nxp[i], 1e-12); });
        soft([&] { oabs("N_z" + n + " closed form", r.dNdz[i], nz[i], 1e-12); });
        soft([&] { oabs("N_z" + n + " printed", r.dNdz[i], nzp[i], 1e-12); });
    }
    // Control: J^{-T} version N_{1,x} = (z_eta N_xi - x_eta N_eta)/detJ must differ by more than the limit.
    const Q4Shape s = q4_shape(+g, -g);
    const double wrong = (r.z_eta * s.dNdxi[0] - r.x_eta * s.dNdeta[0]) / r.detJ;
    soft([&] { oabs("control J^-T N_1x vs -(111+46 sqrt3)/543", wrong, -(111 + 46 * s3) / 543, 1e-12); });
    soft([&] { oabs("control J^-T N_1x vs printed -0.35115", wrong, -0.35115, 1e-5); });
    const double diff = std::fabs(wrong - r.dNdx[0]);
    std::printf("  obs %s control difference |wrong - right| observed %.15g (printed 0.021) limit > 1e-12\n", g_row, diff);
    soft([&] { ocheck("control differs by more than the limit 1e-12", diff > 1e-12, "> 1e-12"); });
    soft([&] { oabs("control difference vs printed 0.021", diff, 0.021, 1e-3); });
    soft_finish();
}

TEST_NOTE("c_04b-4", "Q, GP1-4: consistency (S4.8), 24 checks") {
    begin("c_04b-4");
    for (int k = 0; k < 4; ++k) {
        const Q4Geometry r = q4_geometry(kGP[k].xi, kGP[k].eta, Q.x, Q.z);
        double nxx = 0, nxz = 0, nzx = 0, nzz = 0, sx = 0, sz = 0;
        for (int i = 0; i < 4; ++i) {
            nxx += r.dNdx[i] * Q.x[i];
            nxz += r.dNdx[i] * Q.z[i];
            nzx += r.dNdz[i] * Q.x[i];
            nzz += r.dNdz[i] * Q.z[i];
            sx += r.dNdx[i];
            sz += r.dNdz[i];
        }
        const std::string n = std::string(" @") + kGP[k].name;
        soft([&] { oabs("sum N_x x" + n, nxx, 1.0, 1e-13); });
        soft([&] { oabs("sum N_x z" + n, nxz, 0.0, 1e-13); });
        soft([&] { oabs("sum N_z x" + n, nzx, 0.0, 1e-13); });
        soft([&] { oabs("sum N_z z" + n, nzz, 1.0, 1e-13); });
        soft([&] { oabs("sum N_x" + n, sx, 0.0, 1e-13); });
        soft([&] { oabs("sum N_z" + n, sz, 0.0, 1e-13); });
    }
    soft_finish();
}

TEST_NOTE("c_04b-5", "Q, GP1-4: B u_e for linear fields F1-F5") {
    begin("c_04b-5");
    struct F {
        const char* name;
        double u[8];
        double e[3];
    };
    const F fs[5] = {
        {"F1", {0, 0, 2, 0, 2.5, 0, 0, 0}, {1, 0, 0}},
        {"F2", {0, 0, 0, 0, 0, 1.5, 0, 1}, {0, 1, 0}},
        {"F3", {0, 0, 0, 2, 4.5, 2.5, 3, 0}, {0, 0, 4}},
        {"F4", {2, -3, 2, -2, 1.25, -1.75, 1.5, -3}, {0, 0, 0}},
        {"F5", {1, -2, 5, -1, 4.5, 3.75, 0, 1}, {2, 3, -0.5}},
    };
    const char* en[3] = {"eps_xx", "eps_zz", "gamma_xz"};
    for (const F& f : fs)
        for (int k = 0; k < 4; ++k) {
            const Q4Geometry r = q4_geometry(kGP[k].xi, kGP[k].eta, Q.x, Q.z);
            const Q4B B = q4_b_matrix(r.dNdx, r.dNdz);
            for (int i = 0; i < 3; ++i) {
                double e = 0;
                for (int j = 0; j < 8; ++j) e += B[i][j] * f.u[j];
                soft([&] { oabs(std::string(f.name) + " " + en[i] + " @" + kGP[k].name, e, f.e[i], 1e-13); });
            }
        }
    soft_finish();
}

TEST_NOTE("c_04b-6", "controls: Q' and W") {
    begin("c_04b-6");
    const double wq[4] = {-0.579246824526945, -0.651415608175648, -0.795753175473055, -0.723584391824352};
    for (int k = 0; k < 4; ++k) {
        soft([&] { oabs(std::string("Q' raw detJ @") + kGP[k].name, raw_detJ(Qp, kGP[k].xi, kGP[k].eta), wq[k], 1e-13); });
        soft([&] {
            ocheck(std::string("Q' throws @") + kGP[k].name, throws([&] { q4_geometry(kGP[k].xi, kGP[k].eta, Qp.x, Qp.z); }),
                   "throws");
        });
    }
    soft([&] { ocheck("Q' q4_area throws", throws([&] { q4_area(Qp.x, Qp.z); }), "throws"); });
    const double ww[4] = {0.5 + 1.75 * g * 2.0, 0.5, -1.520725942163690, 0.5};
    const double ww_printed[4] = {2.520725942163690, 0.5, -1.520725942163690, 0.5};
    const bool ok[4] = {true, true, false, true};
    for (int k = 0; k < 4; ++k) {
        const std::string n = std::string(" @") + kGP[k].name;
        soft([&] { oabs("W raw detJ" + n, raw_detJ(W, kGP[k].xi, kGP[k].eta), ww_printed[k], 1e-13); });
        if (k == 0) soft([&] { oabs("W detJ GP1 vs 0.5 + 1.75 g 2", raw_detJ(W, kGP[0].xi, kGP[0].eta), ww[0], 1e-13); });
        if (ok[k]) {
            soft([&] {
                ocheck("W returns" + n, !throws([&] { q4_geometry(kGP[k].xi, kGP[k].eta, W.x, W.z); }), "returns");
            });
            soft([&] {
                oabs("W module detJ" + n, q4_geometry(kGP[k].xi, kGP[k].eta, W.x, W.z).detJ, ww_printed[k], 1e-13);
            });
        } else {
            soft([&] { ocheck("W throws" + n, throws([&] { q4_geometry(kGP[k].xi, kGP[k].eta, W.x, W.z); }), "throws"); });
        }
    }
    soft([&] { ocheck("q4_area(W) throws although D0 > 0, A = 2", throws([&] { q4_area(W.x, W.z); }), "throws"); });
    soft_finish();
}

int main() { return tf::run_all(); }
