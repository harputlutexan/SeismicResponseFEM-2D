// Stage 12: input series, element-centre shear strain and stress, column peaks and the site-response run.
// Source: docs/math/12_input_postprocessing.md, Part A (Status: APPROVED, user, 2026-12-10), equations (S12.4)-(S12.8),
// A2 steps 2-6. The input processing (S12.1)-(S12.3) is input_motion.hpp and the spectrum (S12.9) is
// response_spectrum.hpp, both copied modules (namespace seis), called unchanged.
// SI units; x horizontal, z down; d = 0 (x), 1 (z). The argument errors of A2 step 6 throw std::invalid_argument with a
// message that begins "site:".
#pragma once

#include <array>
#include <vector>

#include "assembly.hpp"
#include "input_motion.hpp"
#include "mesh.hpp"
#include "newmark2d.hpp"
#include "rayleigh.hpp"

namespace seis2d {

// 12 eq (S12.4), A2 step 2: {s_0, s_1} for the integrator (S11.1). s_d = a (rigid base) or v (viscous base, outcrop
// velocity, not doubled), the other series zero. Throws "site:" if d is not 0 or 1, or a, v, d of motion have unequal
// length or fewer than 2 entries.
std::array<std::vector<double>, 2> input_series(const seis::InputMotion& motion, bool rigid, int d);

// 12 eq (S12.7): shear strain, strain rate and shear stresses at the element centre.
struct CentreShear {
    double gamma;      // gamma_e
    double gamma_dot;  // rate of gamma_e
    double tau;        // G gamma_e
    double tau_tot;    // G (gamma_e + beta gamma_dot_e)
};

// 12 eq (S12.7), A2 step 3: derivatives (S4.3) at xi = eta = 0. ue, ve are the nodal displacements and velocities
// (ux1, uz1, ..., ux4, uz4) without ground motion. Throws as q4_geometry.
CentreShear q4_centre_shear(const std::array<double, 4>& xn, const std::array<double, 4>& zn,
                            const std::array<double, 8>& ue, const std::array<double, 8>& ve, double G, double beta);

// 12 eq (S12.6), (S12.8): a peak of an absolute value and the step n of its first occurrence.
struct Peak2d {
    double value = 0.0;
    int n = 0;
};
// 12 eq (S12.8): peak shear strain of an element, with the signed value at step n.
struct StrainPeak {
    double value = 0.0;
    double signed_value = 0.0;
    int n = 0;
};
// 12 eq (S12.8): peak shear strain of a layer and the element e that holds it (ties: smaller n, then smaller e).
struct LayerStrainPeak {
    double value = 0.0;
    double signed_value = 0.0;
    int n = 0;
    int e = -1;  // -1: the layer has no element
};

// 12 eq (S12.5), (S12.6), (S12.8), A2 step 4: running peaks of a column; no full-field history is stored. Profiles are
// taken in direction d at the nodes k (nx + 1), level k = 0..N_z.
class ColumnPeaks {
public:
    // G_j from the mesh layers, beta_j from coef[j]. Throws "site:" if d is not 0 or 1, coef does not have one entry per
    // layer, nx or N_z < 1, or the node count is not (nx + 1)(N_z + 1). mesh and map are copied.
    // 13 A2 step 1 (R1, R2): then check_mesh and check_equation_map (errors pass through) and 13 eq (S13.1): throws
    // "site: rigid flag contradicts the equation map" unless (base DOF of direction d in column 0 is fixed) == rigid.
    ColumnPeaks(const Mesh& mesh, const EquationMap& map, const std::vector<seis::RayleighCoef>& coef, bool rigid, int d);

    // State of step n; called for n = 0, 1, ... in order. u, v, a: the n_eq equation values; ground = {d_n, v_n, a_n} of
    // the input, added to the totals for a rigid base only (S12.5). Throws "site:" unless u, v, a have n_eq entries,
    // and (13 A2 step 3) std::runtime_error on a NaN or Inf in u, v, a, ground or an element strain.
    void record(const std::vector<double>& u, const std::vector<double>& v, const std::vector<double>& a,
                const std::array<double, 3>& ground);

    const std::vector<double>& surface_u() const { return surf_u_; }  // total u of level 0, per step
    const std::vector<double>& surface_v() const { return surf_v_; }  // total u' of level 0, per step
    const std::vector<double>& surface_a() const { return surf_a_; }  // a_s of (S12.6), per step
    const Peak2d& pga_s() const { return pga_s_; }                    // PGA_s of (S12.6)
    const std::vector<Peak2d>& acc() const { return acc_; }           // A_k, k = 0..N_z
    const std::vector<Peak2d>& disp() const { return disp_; }         // U_k, k = 0..N_z
    const std::vector<StrainPeak>& gamma() const { return gamma_; }   // gamma_e^max, per element
    const std::vector<Peak2d>& tau() const { return tau_; }           // tau_e^max, per element
    const std::vector<Peak2d>& tau_tot() const { return tau_tot_; }   // tau_e^tot,max, per element
    // 12 eq (S12.8): gamma_j^max, one per layer, from the element peaks recorded so far.
    std::vector<LayerStrainPeak> layer_gamma() const;

private:
    // 12 eq (S12.5): value of direction dir of a node; 0 for a fixed DOF.
    double hat(const std::vector<double>& q, int node, int dir) const;

    Mesh mesh_;
    EquationMap map_;
    std::vector<double> beta_;  // beta_j, per layer
    bool rigid_;
    int d_;
    int n_ = 0;  // number of the next step
    std::vector<double> surf_u_, surf_v_, surf_a_;
    Peak2d pga_s_;
    std::vector<Peak2d> acc_, disp_;
    std::vector<StrainPeak> gamma_;
    std::vector<Peak2d> tau_, tau_tot_;
};

// 12 A2 step 5: result of a site-response run.
struct ColumnResponse {
    ColumnPeaks peaks;
    bool af_defined;  // false if PGA_grid = max_n |a_n| = 0, (S12.6)
    double af;        // AF = PGA_s / PGA_grid; 0 if not defined
};

// 12 eq (S12.4)-(S12.8), A2 step 5: input_series, Newmark (stage 11) from rest with motion.dt, record at every step of
// the motion. The loads g_0, g_1 of the base type are in system. Throws "site:" as input_series and ColumnPeaks, and as
// Newmark.
ColumnResponse column_response(const Mesh& mesh, const EquationMap& map, const NewmarkSystem& system,
                               const seis::InputMotion& motion, const std::vector<seis::RayleighCoef>& coef, bool rigid,
                               int d);

}  // namespace seis2d
