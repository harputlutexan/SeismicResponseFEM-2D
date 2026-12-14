// Stage 7: implementation of mesh.hpp.
// Source: docs/math/07_mesh_and_assembly.md, Part A (Status: APPROVED, user, 2026-12-09).
// Guards G2, G3: docs/math/08_boundary_conditions.md, Part A (Status: APPROVED, user, 2026-12-10).
#include "mesh.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "q4_shape.hpp"
#include "validate.hpp"
#include "wave_params.hpp"

namespace seis2d {

namespace {

// 08 eq (S8.11): N_max.
constexpr double max_nodes = 1e7;

// 07 eq (S7.4) with (S4.6): coefficients of det J = D0 + alpha xi + beta eta.
struct DetJCoeffs {
    double D0, alpha, beta;
};

// 07 eq (S7.4) with (S4.6).
DetJCoeffs detj_coeffs(const std::array<double, 4>& xn, const std::array<double, 4>& zn) {
    double X1 = 0.0, X2 = 0.0, X3 = 0.0, Z1 = 0.0, Z2 = 0.0, Z3 = 0.0;
    for (int i = 0; i < 4; ++i) {
        X1 += 0.25 * q4_xi[i] * xn[i];
        X2 += 0.25 * q4_eta[i] * xn[i];
        X3 += 0.25 * q4_xi[i] * q4_eta[i] * xn[i];
        Z1 += 0.25 * q4_xi[i] * zn[i];
        Z2 += 0.25 * q4_eta[i] * zn[i];
        Z3 += 0.25 * q4_xi[i] * q4_eta[i] * zn[i];
    }
    return {X1 * Z2 - X2 * Z1, X1 * Z3 - X3 * Z1, X3 * Z2 - X2 * Z3};
}

// 07 eq (S7.4), A2 step 2: message "element <e>: ...".
[[noreturn]] void bad_element(int e, const char* what) {
    throw std::invalid_argument("element " + std::to_string(e) + ": " + what);
}

}  // namespace

// 07 eq (S7.1)-(S7.3), A2 step 1.
Mesh build_mesh(const std::vector<SoilLayer>& layers, const MeshSettings& settings) {
    if (layers.empty()) throw std::invalid_argument("build_mesh: at least one layer is required");
    for (const SoilLayer& L : layers) {
        check_finite_pos(L.H, "build_mesh: H must be finite and > 0");
        check_finite_pos(L.rho, "build_mesh: rho must be finite and > 0");
        check_finite_pos(L.G, "build_mesh: G must be finite and > 0");
        check_nu(L.nu);
    }
    check_finite_pos(settings.f_max, "build_mesh: f_max must be finite and > 0");
    check_finite_pos(settings.b, "build_mesh: b must be finite and > 0");
    if (settings.n_lambda < 1) throw std::invalid_argument("build_mesh: n_lambda must be >= 1");
    if (settings.s < 1) throw std::invalid_argument("build_mesh: s must be >= 1");
    if (settings.nx0 < 1) throw std::invalid_argument("build_mesh: n_x0 must be >= 1");
    if (!(std::isfinite(settings.a_max) && settings.a_max >= 1.0))
        throw std::invalid_argument("build_mesh: a_max must be finite and >= 1");

    // Column count and rows per layer (S7.1), (S7.2), formed in double so that the size bound (S8.11) is tested
    // before any conversion to int or allocation.
    const double nx_d = static_cast<double>(settings.s) * static_cast<double>(settings.nx0);
    std::vector<double> rows;
    double nz_d = 0.0;
    for (const SoilLayer& L : layers) {
        const double v = std::min(shear_speed(L.rho, L.G), p_speed(L.rho, L.G, L.nu));  // (S7.1)
        const double h_max = v / (settings.n_lambda * settings.f_max);                  // (S7.1)
        // (S7.2); ceil is the first argument of std::max so that a NaN is kept and rejected below.
        const double n = settings.s * std::max(std::ceil(L.H / h_max * (1.0 - 1e-12)), 1.0);
        rows.push_back(n);
        nz_d += n;
    }
    const double nodes = (nx_d + 1.0) * (nz_d + 1.0);  // (S8.11)
    if (!(std::isfinite(nodes) && nodes <= max_nodes))
        throw std::invalid_argument("build_mesh: node count must be finite and <= 1e7");

    Mesh m;
    m.layers = layers;
    m.a_max = settings.a_max;
    m.nx = static_cast<int>(nx_d);

    // Node depths z_k (S7.3).
    std::vector<double> depth = {0.0};
    std::vector<int> row_layer;
    double top = 0.0;  // running sum of H_j
    for (std::size_t j = 0; j < layers.size(); ++j) {
        const SoilLayer& L = layers[j];
        const int n = static_cast<int>(rows[j]);  // (S7.2)
        const double h = L.H / n;                 // (S7.2)
        for (int k = 1; k < n; ++k) depth.push_back(top + k * h);
        top += L.H;
        depth.push_back(top);  // interface exactly at the running sum
        row_layer.insert(row_layer.end(), n, static_cast<int>(j));
    }
    m.nz = static_cast<int>(row_layer.size());

    // Nodes (S7.3): n = k (nx + 1) + i.
    for (int k = 0; k <= m.nz; ++k)
        for (int i = 0; i <= m.nx; ++i) {
            m.x.push_back(i == m.nx ? settings.b : i * settings.b / m.nx);
            m.z.push_back(depth[k]);
        }

    // Elements (S7.3): e = k nx + i, nodes(e) = (n, n+1, n+nx+2, n+nx+1).
    for (int k = 0; k < m.nz; ++k)
        for (int i = 0; i < m.nx; ++i) {
            const int n = k * (m.nx + 1) + i;
            m.elements.push_back({n, n + 1, n + m.nx + 2, n + m.nx + 1});
            m.element_layer.push_back(row_layer[k]);
        }
    return m;
}

// 07 eq (S7.4).
std::array<double, 4> q4_corner_detJ(const std::array<double, 4>& xn, const std::array<double, 4>& zn) {
    const DetJCoeffs c = detj_coeffs(xn, zn);
    return {c.D0 - c.alpha - c.beta, c.D0 + c.alpha - c.beta, c.D0 + c.alpha + c.beta, c.D0 - c.alpha + c.beta};
}

// 07 eq (S7.3).
void element_coords(const Mesh& mesh, int e, std::array<double, 4>& xn, std::array<double, 4>& zn) {
    for (int i = 0; i < 4; ++i) {
        const int n = mesh.elements[e][i];
        xn[i] = mesh.x[n];
        zn[i] = mesh.z[n];
    }
}

// 07 eq (S7.4), A2 step 2; 08 A2 step 5 (G3).
void check_mesh(const Mesh& mesh) {
    if (mesh.z.size() != mesh.x.size()) throw std::invalid_argument("check_mesh: x and z must have the same length");
    if (mesh.element_layer.size() != mesh.elements.size())
        throw std::invalid_argument("check_mesh: element_layer must have one entry per element");
    const int ne = static_cast<int>(mesh.elements.size());
    const int nn = static_cast<int>(mesh.x.size());
    const int nl = static_cast<int>(mesh.layers.size());
    std::vector<bool> used(nn, false);
    for (int e = 0; e < ne; ++e) {
        for (int n : mesh.elements[e]) {
            if (n < 0 || n >= nn) bad_element(e, "node index out of range");
            used[n] = true;
        }
        if (mesh.element_layer[e] < 0 || mesh.element_layer[e] >= nl) bad_element(e, "layer index out of range");
        std::array<double, 4> xn, zn;
        element_coords(mesh, e, xn, zn);
        for (int i = 0; i < 4; ++i)
            if (!std::isfinite(xn[i]) || !std::isfinite(zn[i])) bad_element(e, "node coordinates must be finite");
        for (double d : q4_corner_detJ(xn, zn))
            if (!(d > 0.0)) bad_element(e, "det J must be > 0 at all four corners");
        if (!(4.0 * detj_coeffs(xn, zn).D0 > 0.0)) bad_element(e, "area must be > 0");
        double lmin = 0.0, lmax = 0.0;
        for (int k = 0; k < 4; ++k) {
            const int k1 = (k + 1) % 4;
            const double L = std::hypot(xn[k1] - xn[k], zn[k1] - zn[k]);
            if (k == 0 || L < lmin) lmin = L;
            if (k == 0 || L > lmax) lmax = L;
        }
        if (!(lmax / lmin <= mesh.a_max * (1.0 + 1e-12))) bad_element(e, "aspect ratio exceeds a_max");
    }
    for (int n = 0; n < nn; ++n)
        if (!used[n]) throw std::invalid_argument("node " + std::to_string(n) + ": not used by any element");
}

}  // namespace seis2d
