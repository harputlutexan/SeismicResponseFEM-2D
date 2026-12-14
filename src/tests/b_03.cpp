// Benchmark b_03 (after stage 10): thick cylinder under internal pressure, nearly incompressible, static, rows 1-8.
// Source of geometry, material, meshes, supports, load, reference values and limits:
// docs/plan/acceptance_criteria.md, section b_03 (LOCKED, user, 2026-12-10).
// Chain: docs/math/10_skyline_solver.md, Part A, A2 step 6.
// Each row prints one PASS or FAIL line with the number and the limit; "  obs" lines are not counted by the gate.
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "../assembly.hpp"
#include "../mesh.hpp"
#include "../skyline.hpp"

using namespace seis2d;

namespace {

const double pi = 3.14159265358979323846;
const double a = 1.0, b = 2.0;    // radii
const double G = 1.0, rho = 1.0;  // material
const double p = 1.0;             // internal pressure
const double nu1 = 0.49, nu2 = 0.4999;
const double u_exact1 = 0.67, u_exact2 = 0.6667;  // u_x at (a, 0) for nu1, nu2

// 10 eq (S10.8), (S10.9): static solution on N_r x N_theta elements; returns u_x^h at the node (a, 0).
double inner_displacement(int nr, int nt, double nu) {
    // Quarter ring, node (i, k) numbered as in (S7.3).
    Mesh m;
    m.layers = {{1.0, rho, G, nu}};
    m.nx = nr;
    m.nz = nt;
    m.a_max = 5.0;
    for (int k = 0; k <= nt; ++k)
        for (int i = 0; i <= nr; ++i) {
            const double r = a + (b - a) * i / nr;
            const double th = k * pi / (2.0 * nt);
            m.x.push_back(r * std::cos(th));
            m.z.push_back(r * std::sin(th));
        }
    for (int k = 0; k < nt; ++k)
        for (int i = 0; i < nr; ++i) {
            const int n = k * (nr + 1) + i;
            m.elements.push_back({n, n + 1, n + nr + 2, n + nr + 1});
            m.element_layer.push_back(0);
        }

    // Supports: u_z = 0 on theta = 0; u_x = 0 on theta = pi/2. Free DOF numbered in global DOF order.
    EquationMap map;
    for (int k = 0; k <= nt; ++k)
        for (int i = 0; i <= nr; ++i)
            for (int d = 0; d < 2; ++d) {
                const bool fixed = (k == 0 && d == 1) || (k == nt && d == 0);
                map.eq.push_back(fixed ? -1 : map.n_eq++);
            }

    // Pressure on r = a: each inner chord gives each of its two nodes p/2 (z_{k+1} - z_k, -(x_{k+1} - x_k)).
    std::vector<NodalLoad> loads;
    for (int k = 0; k < nt; ++k) {
        const int n1 = k * (nr + 1), n2 = n1 + nr + 1;
        const double fx = 0.5 * p * (m.z.at(n2) - m.z.at(n1));
        const double fz = -0.5 * p * (m.x.at(n2) - m.x.at(n1));
        for (int n : {n1, n2}) {
            loads.push_back({n, 0, fx});
            loads.push_back({n, 1, fz});
        }
    }

    const Assembly A = assemble(m, map);
    const std::vector<double> F = load_vector(m, map, loads);
    const std::vector<double> u = skyline_solve(skyline_factor(A.K), F);
    const std::vector<double> un = nodal_vector(map, u);
    std::printf("  obs mesh %d x %d nu %.4f n_eq %d stored %zu eta %.3g u_x(a,0) %.15g\n", nr, nt, nu, map.n_eq,
                A.K.val.size(), skyline_residual(A.K, u, F), un.at(0));
    return un.at(0);
}

double error_of(double u, double exact) { return std::fabs(u / exact - 1.0); }

int g_passed = 0, g_failed = 0;

// One row: f returns whether the criterion is met and writes the numbers of the row.
template <class F>
void row(const char* id, F f) {
    std::string text;
    bool met = false;
    try {
        met = f(text);
    } catch (const std::exception& ex) {
        text += std::string("unexpected exception: ") + ex.what();
    }
    (met ? g_passed : g_failed) += 1;
    std::printf("%s [%s, criterion %s] %s\n", id, text.c_str(), met ? "met" : "not met", met ? "PASS" : "FAIL");
}

template <class... T>
std::string fmt(const char* f, T... v) {
    char buf[512];
    std::snprintf(buf, sizeof buf, f, v...);
    return buf;
}

// Rows 1-6.
void error_row(const char* id, int nr, int nt, double nu, double exact, double limit_percent) {
    row(id, [&](std::string& text) {
        const double u = inner_displacement(nr, nt, nu);
        const double e = 100.0 * error_of(u, exact);
        text = fmt("%d x %d nu %.4f: u_x %.15g reference %.4f error %.6f %% limit <= %.3g %%", nr, nt, nu, u, exact, e,
                   limit_percent);
        return e <= limit_percent;
    });
}

const int NR[3] = {4, 8, 16};
const int NT[3] = {8, 16, 32};

}  // namespace

int main() {
    error_row("b_03-1", 4, 8, nu1, u_exact1, 1.0);
    error_row("b_03-2", 8, 16, nu1, u_exact1, 0.25);
    error_row("b_03-3", 16, 32, nu1, u_exact1, 0.065);
    error_row("b_03-4", 4, 8, nu2, u_exact2, 1.0);
    error_row("b_03-5", 8, 16, nu2, u_exact2, 0.25);
    error_row("b_03-6", 16, 32, nu2, u_exact2, 0.065);
    row("b_03-7", [](std::string& text) {  // each mesh on its own
        bool met = true;
        text = "|e(0.4999) - e(0.49)| in percentage points:";
        for (int j = 0; j < 3; ++j) {
            const double e1 = 100.0 * error_of(inner_displacement(NR[j], NT[j], nu1), u_exact1);
            const double e2 = 100.0 * error_of(inner_displacement(NR[j], NT[j], nu2), u_exact2);
            const double diff = std::fabs(e2 - e1);
            text += fmt(" %d x %d %.6f;", NR[j], NT[j], diff);
            met = (diff <= 0.1) && met;
        }
        text += " limit <= 0.1";
        return met;
    });
    row("b_03-8", [](std::string& text) {  // both nu
        bool met = true;
        const double nus[2] = {nu1, nu2};
        const double exact[2] = {u_exact1, u_exact2};
        for (int c = 0; c < 2; ++c) {
            double e[3];
            for (int j = 0; j < 3; ++j) e[j] = error_of(inner_displacement(NR[j], NT[j], nus[c]), exact[c]);
            const double r1 = e[0] / e[1], r2 = e[1] / e[2];
            text += fmt("nu %.4f: e4/e8 %.4f e8/e16 %.4f; ", nus[c], r1, r2);
            met = (r1 >= 3.0 && r2 >= 3.0) && met;
        }
        text += "limit >= 3";
        return met;
    });
    std::printf("-- %d passed, 0 skipped, %d failed\n", g_passed, g_failed);
    return g_failed ? 1 : 0;
}
