// Stage 7: global assembly of K, M (and lumped M, comparison only) in symmetric skyline storage.
// Source: docs/math/07_mesh_and_assembly.md, Part A (Status: APPROVED, user, 2026-12-09), equations (S7.5), (S7.6), A2 steps 3-4.
// Stage 8: element-to-equation map (tied pairs, fixed DOF): docs/math/08_boundary_conditions.md, Part A (Status: APPROVED,
// user, 2026-12-10), equations (S8.2)-(S8.4), A2 steps 2 and 5.
// Stage 9: Rayleigh damping matrix on the same loop: docs/math/09_rayleigh_damping.md, Part A (Status: APPROVED, user,
// 2026-12-10), equations (S9.4), (S9.5), A2 step 4.
// Only the upper triangle b >= a of K_e and M_e is read. No solver.
#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "mesh.hpp"
#include "rayleigh.hpp"

namespace seis2d {

// 07 eq (S7.6): column J holds the rows first[J]..J contiguously, top to bottom, diagonal last, from val[start[J]].
// A_IJ = val[start[J] + I - first[J]]; diagonal at start[J+1] - 1; stored count start[n_eq].
struct Skyline {
    std::vector<int> first;          // f_J, n_eq entries
    std::vector<std::size_t> start;  // p_J, n_eq + 1 entries
    std::vector<double> val;
};

struct Assembly {
    Skyline K, M;            // 07 eq (S7.5), (S7.6): same profile
    std::vector<double> ML;  // 07 eq (S7.5): lumped mass, comparison only
};

// 08 eq (S8.1): equation numbers. eq[2 n + d] = l(n, d), the equation of direction d (0 = x, 1 = z) of node n, or -1 for
// a fixed DOF; 0 <= l < n_eq otherwise. Two DOF with the same number are tied.
struct EquationMap {
    std::vector<int> eq;  // two entries per node
    int n_eq = 0;         // number of equations
};

// 08 eq (S8.1), A2 step 2: throws std::invalid_argument unless eq has two entries per node, each in -1..n_eq-1.
void check_equation_map(const Mesh& mesh, const EquationMap& map);

// 07 eq (S7.5) with (S7.3): global DOF numbers q = 2 n + d of the local DOF a = 0..7 (equal to the equation numbers
// l_e(a) only without boundary conditions).
std::array<int, 8> element_equations(const Mesh& mesh, int e);

// 07 eq (S7.5), (S7.6), A2 step 3: calls check_mesh once; std::invalid_argument of an element function is
// rethrown with "element <e>: " in front. No boundary conditions: identity map, equation = global DOF.
Assembly assemble(const Mesh& mesh);

// 08 eq (S8.2)-(S8.4), A2 step 2: assembly with an equation map; contributions to fixed DOF are dropped and an
// off-diagonal element entry whose two DOF share one equation is added twice to the diagonal.
Assembly assemble(const Mesh& mesh, const EquationMap& map);

// 09 eq (S9.4), (S9.5), A2 step 4: the Rayleigh damping matrix C_R with C_e = alpha_j M_e (consistent) + beta_j K_e
// (full), coef[j] for layer j; same element functions, profile and adding rule as assemble(mesh, map). The viscous base
// C_b of (S8.7) is not included (S9.6). Throws as assemble, and std::invalid_argument unless coef has one entry per
// layer with finite alpha, beta >= 0.
Skyline assemble_rayleigh(const Mesh& mesh, const EquationMap& map, const std::vector<seis::RayleighCoef>& coef);

// 07 eq (S7.6), A2 step 4: y = A u from the stored upper triangle; 08 A2 step 5 (G4), for u of (S8.3): throws
// std::invalid_argument unless u has n_eq entries.
std::vector<double> skyline_multiply(const Skyline& A, const std::vector<double>& u);

// 11 A2 step 3 (P1): the same product written into y (old contents ignored), bit-identical to the form above, without
// allocation. Throws std::invalid_argument unless u and y have n_eq entries.
// 12 A2 step 7 (R5): throws std::invalid_argument "skyline_multiply: y must not be u" if y is the same vector as u.
void skyline_multiply(const Skyline& A, const std::vector<double>& u, std::vector<double>& y);

}  // namespace seis2d
