// Stage 10: skyline LDL^T solver and static solution.
// Source: docs/math/10_skyline_solver.md, Part A (Status: APPROVED, user, 2026-12-10), equations (S10.1)-(S10.9),
// A2 steps 1-4. Storage of the matrix: Skyline of assembly.hpp, 07 eq (S7.6).
// Invalid input and a failed pivot throw std::invalid_argument. No renumbering, condition estimator or refinement.
#pragma once

#include <vector>

#include "assembly.hpp"
#include "mesh.hpp"

namespace seis2d {

// 10 eq (S10.1): A = U^T D U, in one Skyline with the profile of A: U_IJ (I < J) in place of A_IJ, D_J in place of A_JJ.
struct SkylineFactor {
    Skyline UD;
};

// 10 eq (S10.1)-(S10.4), A2 step 1: factorisation without pivoting; A is unchanged. Throws unless n >= 1, start has
// n + 1 entries with start[0] = 0, 0 <= f_J <= J, p_{J+1} - p_J = J - f_J + 1 and val has p_n entries. A failed pivot
// (S10.4) throws with a message that begins "equation <J>:".
SkylineFactor skyline_factor(const Skyline& A);

// 10 eq (S10.5), (S10.6), A2 step 2: x of A x = b; the factor is unchanged. Throws unless b has n entries.
std::vector<double> skyline_solve(const SkylineFactor& factor, const std::vector<double>& b);

// 10 eq (S10.7), A2 step 3: eta with the unfactored A; 0 if r = 0; NaN if any entry of r or x is not finite.
// Never throws on a large eta; throws unless x and b have n entries.
double skyline_residual(const Skyline& A, const std::vector<double>& x, const std::vector<double>& b);

// 10 eq (S10.8): force `value` on node `node` in direction d (0 = x, 1 = z).
struct NodalLoad {
    int node;
    int d;
    double value;
};

// 10 eq (S10.8), A2 step 4: F on the n_eq equations; forces on fixed DOF are dropped, forces on one equation add up.
// Throws as check_equation_map, and for a node out of range, d not 0 or 1, or a value not finite.
std::vector<double> load_vector(const Mesh& mesh, const EquationMap& map, const std::vector<NodalLoad>& loads);

// 10 eq (S10.9), A2 step 4: the values of all DOF, entry 2 n + d; 0 for a fixed DOF. Throws unless u has n_eq entries
// and every map entry is in -1..n_eq-1.
std::vector<double> nodal_vector(const EquationMap& map, const std::vector<double>& u);

}  // namespace seis2d
