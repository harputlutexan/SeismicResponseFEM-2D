// Stage 11: implementation of newmark2d.hpp.
// Source: docs/math/11_newmark.md, Part A (Status: APPROVED, user, 2026-12-10).
#include "newmark2d.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>

namespace seis2d {

namespace {

bool same_profile(const Skyline& A, const Skyline& B) {
    return A.first == B.first && A.start == B.start && A.val.size() == B.val.size();
}

// 11 A2 step 5: argument checks, in the order listed there.
void check_arguments(const NewmarkSystem& s, double dt, const std::vector<double>& u0, const std::vector<double>& v0) {
    if (!(std::isfinite(dt) && dt > 0.0)) throw std::invalid_argument("newmark: dt must be finite and > 0");
    if (!same_profile(s.M, s.K) || !same_profile(s.M, s.C_R))
        throw std::invalid_argument("newmark: profile of M, K and C_R must be the same");
    const std::size_t neq = s.M.first.size();
    if (s.c_b.size() != neq) throw std::invalid_argument("newmark: c_b must have n_eq entries");
    for (double c : s.c_b)
        if (!(std::isfinite(c) && c >= 0.0)) throw std::invalid_argument("newmark: c_b must be finite and >= 0");
    if (s.g0.size() != neq || s.g1.size() != neq) throw std::invalid_argument("newmark: load g_d must have n_eq entries");
    if (u0.size() != neq || v0.size() != neq) throw std::invalid_argument("newmark: initial u0, v0 must have n_eq entries");
}

// 11 eq (S11.3): A = M + (dt/2) C + (dt^2/4) K, over val, then (dt/2) c_b on the diagonal.
Skyline effective_matrix(const NewmarkSystem& s, double dt) {
    const double h2 = 0.5 * dt, h4 = 0.25 * dt * dt;
    Skyline A = s.M;
    for (std::size_t k = 0; k < A.val.size(); ++k) A.val[k] = s.M.val[k] + h2 * s.C_R.val[k] + h4 * s.K.val[k];
    for (std::size_t J = 0; J < s.c_b.size() && J + 1 < A.start.size(); ++J) {
        const std::size_t end = A.start[J + 1];  // diagonal of column J at end - 1, (S7.6)
        // A broken profile is not indexed here; skyline_factor throws for it.
        if (end >= 1 && end <= A.val.size()) A.val[end - 1] += h2 * s.c_b[J];
    }
    return A;
}

}  // namespace

// 11 eq (S11.3), (S11.4), (S11.7), A2 steps 5, 6.
Newmark::Newmark(NewmarkSystem system, double dt, const std::vector<double>& u0, const std::vector<double>& v0,
                 std::array<double, 2> s_at_0)
    : sys_(std::move(system)), dt_(dt) {
    check_arguments(sys_, dt, u0, v0);
    A_ = skyline_factor(effective_matrix(sys_, dt));
    const std::size_t neq = sys_.M.first.size();
    u_ = u0;
    v_ = v0;
    ut_.resize(neq);
    vt_.resize(neq);
    rhs_.resize(neq);
    Cv_.resize(neq);
    Ku_.resize(neq);
    const SkylineFactor Mf = skyline_factor(sys_.M);
    right_side(s_at_0, u_, v_);
    a_ = skyline_solve(Mf, rhs_);  // (S11.4)
    check_state();                 // (S11.7) at n = 0
}

// 11 eq (S11.1), (S11.5).
void Newmark::right_side(std::array<double, 2> s, const std::vector<double>& u, const std::vector<double>& v) {
    skyline_multiply(sys_.C_R, v, Cv_);
    skyline_multiply(sys_.K, u, Ku_);
    for (std::size_t I = 0; I < rhs_.size(); ++I) {
        const double f = sys_.g0[I] * s[0] + sys_.g1[I] * s[1];  // (S11.1)
        const double Cv = Cv_[I] + sys_.c_b[I] * v[I];           // C = C_R + diag(c_b)
        rhs_[I] = f - Cv - Ku_[I];
    }
}

// 11 eq (S11.5), (S11.6), (S11.7), A2 step 7.
void Newmark::step(std::array<double, 2> s_next) {
    const double h2 = 0.5 * dt_, h4 = 0.25 * dt_ * dt_;
    for (std::size_t I = 0; I < u_.size(); ++I) {
        ut_[I] = u_[I] + dt_ * v_[I] + h4 * a_[I];  // (S11.5) predictor
        vt_[I] = v_[I] + h2 * a_[I];
    }
    right_side(s_next, ut_, vt_);
    a_ = skyline_solve(A_, rhs_);  // (S11.5)
    for (std::size_t I = 0; I < u_.size(); ++I) {
        u_[I] = ut_[I] + h4 * a_[I];  // (S11.6)
        v_[I] = vt_[I] + h2 * a_[I];
    }
    ++n_;
    check_state();
}

// 11 eq (S11.7).
void Newmark::check_state() const {
    for (std::size_t I = 0; I < u_.size(); ++I)
        if (!(std::isfinite(u_[I]) && std::isfinite(v_[I]) && std::isfinite(a_[I])))
            throw std::runtime_error("step " + std::to_string(n_) + ": state not finite at equation " + std::to_string(I));
}

// 11 A2 step 8.
NewmarkHistory newmark_run(const NewmarkSystem& system, double dt, const std::vector<double>& s0,
                           const std::vector<double>& s1, const std::vector<double>& u0, const std::vector<double>& v0,
                           const std::vector<int>& record) {
    if (s0.size() != s1.size() || s0.size() < 2)
        throw std::invalid_argument("newmark: series s0, s1 must have the same length >= 2");
    const std::size_t neq = system.M.first.size();
    for (int I : record)
        if (I < 0 || static_cast<std::size_t>(I) >= neq)
            throw std::invalid_argument("newmark: record entry outside 0..n_eq-1");

    Newmark nm(system, dt, u0, v0, {s0[0], s1[0]});
    NewmarkHistory h;
    const std::size_t nr = record.size();
    h.u.assign(nr, std::vector<double>(s0.size()));
    h.v = h.u;
    h.a = h.u;
    const auto store = [&](std::size_t n) {
        for (std::size_t r = 0; r < nr; ++r) {
            h.u[r][n] = nm.u()[record[r]];
            h.v[r][n] = nm.v()[record[r]];
            h.a[r][n] = nm.a()[record[r]];
        }
    };
    store(0);
    for (std::size_t n = 1; n < s0.size(); ++n) {
        nm.step({s0[n], s1[n]});
        store(n);
    }
    h.u_end = nm.u();
    h.v_end = nm.v();
    h.a_end = nm.a();
    return h;
}

// 11 eq (S11.8), A2 step 8.
std::vector<double> total_history(const std::vector<double>& rel, const std::vector<double>& ground) {
    if (rel.size() != ground.size())
        throw std::invalid_argument("newmark: series rel and ground must have the same length");
    std::vector<double> tot(rel.size());
    for (std::size_t n = 0; n < rel.size(); ++n) tot[n] = rel[n] + ground[n];
    return tot;
}

}  // namespace seis2d
