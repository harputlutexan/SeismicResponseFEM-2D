// Stage 8: boundary conditions: tied sides, rigid base, viscous base.
// Source: docs/math/08_boundary_conditions.md, Part A (Status: APPROVED, user, 2026-12-10), equations (S8.1), (S8.5),
// (S8.7), (S8.9), A2 steps 1, 3, 4.
// SI units; x horizontal, z down; d = 0 (x), 1 (z). Invalid input throws std::invalid_argument.
// No Rayleigh damping, solver or time stepping in this stage.
#pragma once

#include <array>
#include <vector>

#include "assembly.hpp"
#include "mesh.hpp"

namespace seis2d {

// 08 eq (S8.1), A2 step 1: equation map of a structured mesh, nodes n = k (nx + 1) + i. tied: nodes i = 0 and i = nx of a
// row share their equations. rigid: the base row k = N_z is fixed. Throws unless nx, nz >= 1 and the node count is
// (nx + 1)(nz + 1).
// In a map built here, even equations are x and odd equations are z; this does not hold for an arbitrary map.
EquationMap build_equation_map(const Mesh& mesh, bool tied, bool rigid);

// 08 eq (S8.5), (S8.7): viscous base.
struct BaseDashpot {
    std::array<double, 2> c;               // c_0 = rho_b Vs_b, c_1 = rho_b Vp_b, (S8.5)
    std::array<std::vector<double>, 2> P;  // load patterns P_d, n_eq entries, (S8.7)
    std::vector<double> C;                 // diagonal of C_b = diag(P_0 + P_1), n_eq entries, (S8.7)
};

// 08 eq (S8.5), (S8.7), A2 step 3. The loads of (S8.8) are P_0 v_0^out(t) + P_1 v_1^out(t); v^out is not doubled again
// (S8.6). Throws: size conditions of build_equation_map and of check_equation_map; rho_b or Vs_b not finite or <= 0;
// nu_b not in [0, 0.5); a fixed base DOF; base nodes not level (|z_i - z_first| <= 1e-12 |z_first|) or x not increasing;
// 10 A2 step 5 (J4): c_0, c_1 of (S8.5) or an entry of C_b of (S8.7) not finite.
BaseDashpot base_dashpot(const Mesh& mesh, const EquationMap& map, double rho_b, double Vs_b, double nu_b);

// 08 eq (S8.9), A2 step 4: {m_0, m_1}, (m_d)_I = ML_I if I mod 2 = d, else 0. Returned with positive sign: the right
// side of (S8.9) is -m_0 a_g0 - m_1 a_g1, the signs are applied by the caller.
// Only for an assembly made with a map of (S8.1), where even equations are x and odd equations are z.
std::array<std::vector<double>, 2> rigid_base_load(const Assembly& assembly);

// 11 eq (S11.9), A2 step 4 (J3): {m_0, m_1} for any map: (m_d)_I = ML_I if the DOF of equation I have direction d,
// else 0; positive sign as above. assembly must be made with this map. Throws std::invalid_argument, message beginning
// "rigid_base_load: size" (n_eq of assembly and map differ, or odd map length), "rigid_base_load: entry" (map entry
// outside -1..n_eq-1) or "rigid_base_load: equation <I>" (equation I has DOF of both directions, or no DOF).
std::array<std::vector<double>, 2> rigid_base_load(const Assembly& assembly, const EquationMap& map);

}  // namespace seis2d
