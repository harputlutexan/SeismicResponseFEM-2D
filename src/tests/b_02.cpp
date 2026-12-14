// Benchmark b_02 (after stage 10): cantilever in pure bending, static, rows 1-6.
// Source of geometry, material, meshes, supports, load, reference values and limits:
// docs/plan/acceptance_criteria.md, section b_02 (LOCKED, user, 2026-12-10).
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

const double L = 10.0, h = 1.0;               // geometry
const double G = 1000.0, nu = 0.3, rho = 1000.0;  // material
const double M = 1.0;                         // end moment
const double uz_exact = -0.21;                // reference u_z at (L, h/2)

// 10 eq (S10.8), (S10.9): static solution of one mesh (nx0, s); returns u_z^h at the node (L, h/2).
double tip_deflection(int nx0, int s, int nx_want, int nz_want) {
    MeshSettings set{};
    set.f_max = 2.0;
    set.n_lambda = 1;
    set.s = s;
    set.b = L;
    set.nx0 = nx0;
    set.a_max = 5.0;
    const Mesh m = build_mesh({{h, rho, G, nu}}, set);
    if (m.nx != nx_want || m.nz != nz_want || nz_want % 2 != 0)
        throw std::runtime_error("mesh is not " + std::to_string(nx_want) + " x " + std::to_string(nz_want));
    const int row = m.nx + 1;
    const int mid = m.nz / 2;  // row z = h/2

    // Supports: u_x = 0 at all nodes of x = 0; u_z = 0 only at (0, h/2). Free DOF numbered in global DOF order.
    EquationMap map;
    for (int k = 0; k <= m.nz; ++k)
        for (int i = 0; i <= m.nx; ++i)
            for (int d = 0; d < 2; ++d) {
                const bool fixed = i == 0 && (d == 0 || k == mid);
                map.eq.push_back(fixed ? -1 : map.n_eq++);
            }

    // Consistent nodal forces of t_x(z) = M (z - h/2) / I on x = L.
    const double I = h * h * h / 12.0;
    std::vector<NodalLoad> loads;
    for (int k = 0; k < m.nz; ++k) {
        const int n1 = k * row + m.nx, n2 = n1 + row;
        const double c = h / m.nz;
        const double t1 = M * (m.z.at(n1) - h / 2.0) / I;
        const double t2 = M * (m.z.at(n2) - h / 2.0) / I;
        loads.push_back({n1, 0, c * (2.0 * t1 + t2) / 6.0});
        loads.push_back({n2, 0, c * (t1 + 2.0 * t2) / 6.0});
    }

    const Assembly A = assemble(m, map);
    const std::vector<double> F = load_vector(m, map, loads);
    const std::vector<double> u = skyline_solve(skyline_factor(A.K), F);
    const std::vector<double> un = nodal_vector(map, u);
    const int tip = mid * row + m.nx;
    std::printf("  obs mesh %d x %d n_eq %d stored %zu eta %.3g u_z(L,h/2) %.15g\n", m.nx, m.nz, map.n_eq, A.K.val.size(),
                skyline_residual(A.K, u, F), un.at(2 * tip + 1));
    return un.at(2 * tip + 1);
}

double error_of(double uz) { return std::fabs(uz / uz_exact - 1.0); }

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

// Rows 1, 2: exact discrete value, relative limit.
void exact_row(const char* id, int nx0, int nx, double want, double limit) {
    row(id, [&](std::string& text) {
        const double uz = tip_deflection(nx0, 1, nx, 2);
        const double err = std::fabs(uz - want) / std::fabs(want);
        text = fmt("%d x 2: u_z %.15g reference %.15g rel err %.3g limit %.1g (error against exact %.4g: %.4f %%)", nx, uz,
                   want, err, limit, uz_exact, 100.0 * error_of(uz));
        return err <= limit;
    });
}

// Rows 3-5: discretization error against the exact deflection.
void error_row(const char* id, int s, int nx, int nz, double limit_percent) {
    row(id, [&](std::string& text) {
        const double uz = tip_deflection(20, s, nx, nz);
        const double e = 100.0 * error_of(uz);
        text = fmt("%d x %d: u_z %.15g reference %.15g error %.6f %% limit <= %.3g %%", nx, nz, uz, uz_exact, e,
                   limit_percent);
        return e <= limit_percent;
    });
}

}  // namespace

int main() {
    exact_row("b_02-1", 20, 20, -0.227027027027027, 1e-8);
    exact_row("b_02-2", 4, 4, -0.069421487603306, 1e-8);
    error_row("b_02-3", 1, 20, 2, 9.0);
    error_row("b_02-4", 2, 40, 4, 2.5);
    error_row("b_02-5", 4, 80, 8, 0.7);
    row("b_02-6", [](std::string& text) {
        const double e20 = error_of(tip_deflection(20, 1, 20, 2));
        const double e40 = error_of(tip_deflection(20, 2, 40, 4));
        const double e80 = error_of(tip_deflection(20, 4, 80, 8));
        const double r1 = e20 / e40, r2 = e40 / e80;
        text = fmt("e20/e40 %.4f e40/e80 %.4f limit >= 3 (e %.6f %%, %.6f %%, %.6f %%)", r1, r2, 100.0 * e20, 100.0 * e40,
                   100.0 * e80);
        return r1 >= 3.0 && r2 >= 3.0;
    });
    std::printf("-- %d passed, 0 skipped, %d failed\n", g_passed, g_failed);
    return g_failed ? 1 : 0;
}
