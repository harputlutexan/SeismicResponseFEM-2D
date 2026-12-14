// Stage 12: implementation of site2d.hpp.
// Source: docs/math/12_input_postprocessing.md, Part A (Status: APPROVED, user, 2026-12-10).
#include "site2d.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>

#include "q4_element.hpp"

namespace seis2d {

namespace {

// 12 eq (S12.8): strict >, so the first occurrence keeps its step.
void update(Peak2d& p, double q, int n) {
    const double m = std::fabs(q);
    if (m > p.value) {
        p.value = m;
        p.n = n;
    }
}

}  // namespace

// 12 eq (S12.4), A2 steps 2 and 6.
std::array<std::vector<double>, 2> input_series(const seis::InputMotion& motion, bool rigid, int d) {
    if (d != 0 && d != 1) throw std::invalid_argument("site: d must be 0 or 1");
    if (motion.v.size() != motion.a.size() || motion.d.size() != motion.a.size() || motion.a.size() < 2)
        throw std::invalid_argument("site: a, v, d of motion must have the same length >= 2");
    std::array<std::vector<double>, 2> s;
    s[d] = rigid ? motion.a : motion.v;
    s[1 - d].assign(motion.a.size(), 0.0);
    return s;
}

// 12 eq (S12.7), A2 step 3.
CentreShear q4_centre_shear(const std::array<double, 4>& xn, const std::array<double, 4>& zn,
                            const std::array<double, 8>& ue, const std::array<double, 8>& ve, double G, double beta) {
    const Q4Geometry g = q4_geometry(0.0, 0.0, xn, zn);  // 04 eq (S4.3) at the centre
    const Q4B B = q4_b_matrix(g.dNdx, g.dNdz);           // 04 eq (S4.4), row 2 is gamma_xz
    CentreShear r{0.0, 0.0, 0.0, 0.0};
    for (int q = 0; q < 8; ++q) {
        r.gamma += B[2][q] * ue[q];
        r.gamma_dot += B[2][q] * ve[q];
    }
    r.tau = G * r.gamma;
    r.tau_tot = G * (r.gamma + beta * r.gamma_dot);
    return r;
}

// 12 A2 steps 4 and 6; 13 A2 step 1 (R1, R2), eq (S13.1).
ColumnPeaks::ColumnPeaks(const Mesh& mesh, const EquationMap& map, const std::vector<seis::RayleighCoef>& coef,
                         bool rigid, int d)
    : mesh_(mesh), map_(map), rigid_(rigid), d_(d) {
    if (d != 0 && d != 1) throw std::invalid_argument("site: d must be 0 or 1");
    if (coef.size() != mesh.layers.size()) throw std::invalid_argument("site: coef must have one entry per layer");
    if (mesh.nx < 1 || mesh.nz < 1 ||
        mesh.x.size() != (static_cast<std::size_t>(mesh.nx) + 1) * (static_cast<std::size_t>(mesh.nz) + 1))
        throw std::invalid_argument("site: need nx, nz >= 1 and (nx + 1)(nz + 1) nodes");
    // 13 A2 step 1 (R1): mesh and equation map checks; errors pass through ("element <e>:", "node <n>:", ...).
    check_mesh(mesh);
    check_equation_map(mesh, map);
    // 13 eq (S13.1) (R2): the base DOF of direction d in column 0 is fixed exactly when the base is rigid.
    const int base_node = mesh.nz * (mesh.nx + 1);
    const int I_b = map.eq[2 * static_cast<std::size_t>(base_node) + d];
    if ((I_b == -1) != rigid) throw std::invalid_argument("site: rigid flag contradicts the equation map");
    for (const seis::RayleighCoef& c : coef) beta_.push_back(c.beta);
    const std::size_t levels = static_cast<std::size_t>(mesh.nz) + 1;
    acc_.resize(levels);
    disp_.resize(levels);
    gamma_.resize(mesh.elements.size());
    tau_.resize(mesh.elements.size());
    tau_tot_.resize(mesh.elements.size());
}

// 12 eq (S12.5).
double ColumnPeaks::hat(const std::vector<double>& q, int node, int dir) const {
    const int I = map_.eq[2 * static_cast<std::size_t>(node) + dir];
    return I >= 0 ? q[I] : 0.0;
}

// 12 eq (S12.5)-(S12.8), A2 steps 4 and 6.
void ColumnPeaks::record(const std::vector<double>& u, const std::vector<double>& v, const std::vector<double>& a,
                         const std::array<double, 3>& ground) {
    const std::size_t neq = static_cast<std::size_t>(map_.n_eq);
    if (u.size() != neq || v.size() != neq || a.size() != neq)
        throw std::invalid_argument("site: state vectors u, v, a must have n_eq entries");
    // 13 A2 step 3: the peaks below are taken with ">", which skips a NaN, so a non-finite value stops the run here.
    for (const std::vector<double>* q : {&u, &v, &a})
        for (double x : *q)
            if (!std::isfinite(x)) throw std::runtime_error("site: NaN or Inf in the state");
    for (double x : ground)
        if (!std::isfinite(x)) throw std::runtime_error("site: NaN or Inf in the ground motion");
    const double r = rigid_ ? 1.0 : 0.0;
    const int row = mesh_.nx + 1;  // node of level k in column 0 is k (nx + 1)

    const int surface = 0;
    surf_u_.push_back(hat(u, surface, d_) + r * ground[0]);  // (S12.5)
    surf_v_.push_back(hat(v, surface, d_) + r * ground[1]);
    surf_a_.push_back(hat(a, surface, d_) + r * ground[2]);  // a_s, (S12.6)
    update(pga_s_, surf_a_.back(), n_);

    const double u_base = hat(u, mesh_.nz * row, d_);
    for (int k = 0; k <= mesh_.nz; ++k) {
        update(acc_[k], hat(a, k * row, d_) + r * ground[2], n_);  // A_k, (S12.8)
        update(disp_[k], hat(u, k * row, d_) - u_base, n_);        // U_k, (S12.8)
    }

    for (std::size_t e = 0; e < mesh_.elements.size(); ++e) {
        std::array<double, 4> xn, zn;
        element_coords(mesh_, static_cast<int>(e), xn, zn);
        std::array<double, 8> ue, ve;
        for (int i = 0; i < 4; ++i)
            for (int dir = 0; dir < 2; ++dir) {
                ue[2 * i + dir] = hat(u, mesh_.elements[e][i], dir);
                ve[2 * i + dir] = hat(v, mesh_.elements[e][i], dir);
            }
        const int j = mesh_.element_layer[e];
        const CentreShear s = q4_centre_shear(xn, zn, ue, ve, mesh_.layers[j].G, beta_[j]);
        if (!std::isfinite(s.gamma)) throw std::runtime_error("site: NaN or Inf in the element strain");
        if (std::fabs(s.gamma) > gamma_[e].value) gamma_[e] = {std::fabs(s.gamma), s.gamma, n_};
        update(tau_[e], s.tau, n_);
        update(tau_tot_[e], s.tau_tot, n_);
    }
    ++n_;
}

// 12 eq (S12.8): gamma_j^max over the elements of j; ties: smaller n, then smaller e (e runs ascending).
std::vector<LayerStrainPeak> ColumnPeaks::layer_gamma() const {
    std::vector<LayerStrainPeak> out(mesh_.layers.size());
    for (std::size_t e = 0; e < gamma_.size(); ++e) {
        LayerStrainPeak& p = out[mesh_.element_layer[e]];
        const StrainPeak& g = gamma_[e];
        if (p.e < 0 || g.value > p.value || (g.value == p.value && g.n < p.n))
            p = {g.value, g.signed_value, g.n, static_cast<int>(e)};
    }
    return out;
}

// 12 eq (S12.4)-(S12.8), A2 step 5.
ColumnResponse column_response(const Mesh& mesh, const EquationMap& map, const NewmarkSystem& system,
                               const seis::InputMotion& motion, const std::vector<seis::RayleighCoef>& coef, bool rigid,
                               int d) {
    const std::array<std::vector<double>, 2> s = input_series(motion, rigid, d);  // (S12.4)
    ColumnPeaks peaks(mesh, map, coef, rigid, d);
    const std::vector<double> rest(system.M.first.size(), 0.0);
    Newmark nm(system, motion.dt, rest, rest, {s[0][0], s[1][0]});
    peaks.record(nm.u(), nm.v(), nm.a(), {motion.d[0], motion.v[0], motion.a[0]});
    for (std::size_t n = 1; n < motion.a.size(); ++n) {
        nm.step({s[0][n], s[1][n]});
        peaks.record(nm.u(), nm.v(), nm.a(), {motion.d[n], motion.v[n], motion.a[n]});
    }
    const double pga_grid = seis::peak_abs(motion.a);  // (S12.6)
    const bool defined = pga_grid != 0.0;
    const double af = defined ? peaks.pga_s().value / pga_grid : 0.0;
    return ColumnResponse{std::move(peaks), defined, af};
}

}  // namespace seis2d
