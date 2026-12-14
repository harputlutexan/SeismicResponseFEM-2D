// Stage 9: scalar layer-wise Rayleigh damping, copied from the 1D project (read-only source), 2026-12-10.
// Source: docs/math/09_rayleigh_damping.md, Part A (Status: APPROVED, user, 2026-12-10), A2 step 1, (S9.1)-(S9.3).
// 1D sources, copied verbatim:
//   code/src/mesh_assembly.hpp lines 12-16 (struct Layer)
//     sha256 bd3b69ce43f89e0682f7ee0b8b6be911c3392630c2e8dbd14449cb28af09c969
//   code/src/damping.hpp lines 12-38 (RayleighCoef, Anchors, declarations)
//     sha256 82f647dcbf8692d5e122c0442da3c8001e57230e83c3d9604dc73b68b7290621
// Only this header comment, the include and the namespace lines were added; the equation numbers "07 ..." in the copied
// comments are those of the 1D math file 07_rayleigh_damping.md. Its eq (7.3) is 09 (S9.2), (7.2) and (7.4) are (S9.3);
// the anchor rule is (S9.1).
#pragma once

#include <vector>

namespace seis {

struct Layer {
    double H;    // thickness [m]
    double rho;  // density [kg/m^3]
    double Vs;   // shear-wave velocity [m/s]
};

// 07 eq (7.3): Rayleigh coefficients of one layer; alpha [1/s], beta [s].
struct RayleighCoef {
    double alpha;
    double beta;
};

// 07 §3 option (c) (N3 decision): f0 = 1 / (4 sum_j H_j / Vs_j) [Hz].
double travel_time_f0(const std::vector<Layer>& layers);

// 07 §3 / §5 Step 1: anchors f_A = f0, f_B = min(5 f0, fmax).
struct Anchors {
    double fA;
    double fB;
};
Anchors rayleigh_anchors(const std::vector<Layer>& layers, double fmax);

// 07 §3 guard / §5 Step 2: 0 < fA <= fB <= fmax and fA < fmax; throws otherwise.
void validate_anchors(double fA, double fB, double fmax);

// 07 eq (7.3), Hz form: alpha = 4 pi xi fA fB/(fA+fB), beta = xi/(pi (fA+fB)).
RayleighCoef rayleigh_coefficients(double xi, double fA, double fB);

// 07 eq (7.2): xi(f) = alpha/(2 omega) + beta omega/2, omega = 2 pi f.
double rayleigh_xi(const RayleighCoef& c, double f);

// 07 eq (7.4): xi(f)/xi_j = (fA fB/f + f)/(fA + fB).
double rayleigh_xi_normalized(double f, double fA, double fB);

}  // namespace seis
