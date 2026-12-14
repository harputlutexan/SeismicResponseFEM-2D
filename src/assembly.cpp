// Stage 7: implementation of assembly.hpp.
// Source: docs/math/07_mesh_and_assembly.md, Part A (Status: APPROVED, user, 2026-12-09);
// docs/math/08_boundary_conditions.md, Part A (Status: APPROVED, user, 2026-12-10).
// Stage 9: assemble_rayleigh; docs/math/09_rayleigh_damping.md, Part A (Status: APPROVED, user, 2026-12-10).
#include "assembly.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

#include "q4_locking.hpp"
#include "q4_matrices.hpp"

namespace seis2d {

// 07 eq (S7.5) with (S7.3).
std::array<int, 8> element_equations(const Mesh& mesh, int e) {
    std::array<int, 8> l{};
    for (int i = 0; i < 4; ++i)
        for (int a = 0; a < 2; ++a) l[2 * i + a] = 2 * mesh.elements[e][i] + a;
    return l;
}

// 08 eq (S8.1), A2 step 2.
void check_equation_map(const Mesh& mesh, const EquationMap& map) {
    if (map.eq.size() != 2 * mesh.x.size())
        throw std::invalid_argument("equation map: length must be twice the node count");
    for (int l : map.eq)
        if (l < -1 || l >= map.n_eq) throw std::invalid_argument("equation map: entry outside -1..n_eq-1");
}

// 07 eq (S7.5), (S7.6), A2 step 3: the identity map l(q) = q.
Assembly assemble(const Mesh& mesh) {
    EquationMap map;
    map.n_eq = 2 * static_cast<int>(mesh.x.size());
    map.eq.resize(map.n_eq);
    for (int q = 0; q < map.n_eq; ++q) map.eq[q] = q;
    return assemble(mesh, map);
}

namespace {

// The one assembly loop of assemble and assemble_rayleigh: checks, profile (S8.4), element matrices, adding rule (S8.2).
// setup(S) receives the zeroed profile once, before the element loop, may move from it, and returns the profile that
// the loop indexes with (11 A2 step 3, P2); entry(k, w, e, K_e ab, M_e ab) adds the element
// entry of element e to val[k] with the factor w_ab; row(I, m_a) adds the lumped mass of a free local DOF.
template <class Setup, class Entry, class Row>
void assembly_loop(const Mesh& mesh, const EquationMap& map, Setup setup, Entry entry, Row row) {
    check_mesh(mesh);
    check_equation_map(mesh, map);
    const int ne = static_cast<int>(mesh.elements.size());
    const int neq = map.n_eq;

    std::vector<std::array<int, 8>> le(ne);
    for (int e = 0; e < ne; ++e) {
        const std::array<int, 8> q = element_equations(mesh, e);
        for (int a = 0; a < 8; ++a) le[e][a] = map.eq[q[a]];
    }

    // Profile (S8.4): f_J over the free DOF of every element containing J; then p_J of (S7.6).
    Skyline S;
    S.first.resize(neq);
    for (int J = 0; J < neq; ++J) S.first[J] = J;
    for (int e = 0; e < ne; ++e) {
        int lo = neq;
        for (int l : le[e])
            if (l >= 0) lo = std::min(lo, l);
        for (int J : le[e])
            if (J >= 0) S.first[J] = std::min(S.first[J], lo);
    }
    S.start.assign(neq + 1, 0);
    for (int J = 0; J < neq; ++J) S.start[J + 1] = S.start[J] + static_cast<std::size_t>(J - S.first[J] + 1);
    S.val.assign(S.start[neq], 0.0);

    const Skyline& P = setup(S);  // S may have been moved from: only P is read below

    for (int e = 0; e < ne; ++e) {
        std::array<double, 4> xn, zn;
        element_coords(mesh, e, xn, zn);
        const SoilLayer& L = mesh.layers[mesh.element_layer[e]];
        Q4K Ke, Me;
        std::array<double, 8> mL;
        try {
            Ke = q4_stiffness(xn, zn, L.G, kappa_over_G(L.nu));
            Me = q4_mass(xn, zn, L.rho);
            mL = q4_mass_lumped(xn, zn, L.rho);
        } catch (const std::invalid_argument& ex) {
            throw std::invalid_argument("element " + std::to_string(e) + ": " + ex.what());
        }
        // (S8.2): upper triangle b >= a only; fixed DOF (-1) are dropped.
        for (int a = 0; a < 8; ++a) {
            if (le[e][a] < 0) continue;
            for (int b = a; b < 8; ++b) {
                if (le[e][b] < 0) continue;
                const int I = std::min(le[e][a], le[e][b]);
                const int J = std::max(le[e][a], le[e][b]);
                const double w = (a < b && I == J) ? 2.0 : 1.0;                               // (S8.2) w_ab
                const std::size_t k = P.start[J] + static_cast<std::size_t>(I - P.first[J]);  // (S7.6)
                entry(k, w, e, Ke[a][b], Me[a][b]);
            }
            row(le[e][a], mL[a]);
        }
    }
}

}  // namespace

// 08 eq (S8.2)-(S8.4), A2 step 2; 11 A2 step 3 (P2): the profile object is moved into K, K is copied into M.
Assembly assemble(const Mesh& mesh, const EquationMap& map) {
    Assembly A;
    assembly_loop(
        mesh, map,
        [&](Skyline& S) -> const Skyline& {
            A.K = std::move(S);
            A.M = A.K;
            A.ML.assign(map.n_eq, 0.0);
            return A.K;
        },
        [&](std::size_t k, double w, int, double ke, double me) {
            A.K.val[k] += w * ke;
            A.M.val[k] += w * me;
        },
        [&](int I, double m) { A.ML[I] += m; });
    return A;
}

// 09 eq (S9.4), (S9.5), A2 step 4.
Skyline assemble_rayleigh(const Mesh& mesh, const EquationMap& map, const std::vector<seis::RayleighCoef>& coef) {
    if (coef.size() != mesh.layers.size())
        throw std::invalid_argument("assemble_rayleigh: coef must have one entry per layer");
    for (const seis::RayleighCoef& c : coef)
        if (!std::isfinite(c.alpha) || !std::isfinite(c.beta) || !(c.alpha >= 0.0) || !(c.beta >= 0.0))
            throw std::invalid_argument("assemble_rayleigh: need finite alpha >= 0, beta >= 0");
    Skyline C;
    assembly_loop(
        mesh, map,
        [&](Skyline& S) -> const Skyline& {
            C = S;
            return C;
        },
        [&](std::size_t k, double w, int e, double ke, double me) {
            const seis::RayleighCoef& c = coef[mesh.element_layer[e]];  // layer j(e)
            C.val[k] += w * (c.alpha * me + c.beta * ke);               // (S9.4) C_e, (S9.5) w_ab
        },
        [](int, double) {});
    return C;
}

// 07 eq (S7.6), A2 step 4; 08 A2 step 5 (G4), for u of (S8.3); 11 A2 step 3 (P1); 12 A2 step 7 (R5).
// y_J is summed in a local, with the additions in the order of the earlier loop; y_J needs no start value because
// column J writes it before any later column adds to it. Vectorisation is off so that the result is bit-identical.
void skyline_multiply(const Skyline& A, const std::vector<double>& u, std::vector<double>& y) {
    if (&y == &u) throw std::invalid_argument("skyline_multiply: y must not be u");  // 12 A2 step 7
    if (u.size() != A.first.size()) throw std::invalid_argument("skyline_multiply: u must have n_eq entries");
    if (y.size() != A.first.size()) throw std::invalid_argument("skyline_multiply: y must have n_eq entries");
    const int neq = static_cast<int>(A.first.size());
    for (int J = 0; J < neq; ++J) {
        std::size_t k = A.start[J];
        const double uJ = u[J];
        double yJ = 0.0;
#pragma clang loop vectorize(disable) interleave(disable)
        for (int I = A.first[J]; I < J; ++I, ++k) {
            y[I] += A.val[k] * uJ;  // stored A_IJ
            yJ += A.val[k] * u[I];  // its mirror A_JI
        }
        yJ += A.val[k] * uJ;  // diagonal
        y[J] = yJ;
    }
}

// 07 eq (S7.6), A2 step 4.
std::vector<double> skyline_multiply(const Skyline& A, const std::vector<double>& u) {
    std::vector<double> y(A.first.size());
    skyline_multiply(A, u, y);
    return y;
}

}  // namespace seis2d
