// Stage 11: Newmark time integration, average acceleration (beta = 1/4, gamma = 1/2), on skyline matrices.
// Source: docs/math/11_newmark.md, Part A (Status: APPROVED, user, 2026-12-10), equations (S11.1)-(S11.8), A2 steps 5-8.
// Argument errors throw std::invalid_argument with a message that begins "newmark:"; a state that is not finite throws
// std::runtime_error with a message that begins "step <n>:". A failed pivot of skyline_factor passes through
// ("equation <J>:"). Run-time check: finiteness only (decision D2). The input series are arguments and are not checked
// beforehand. The period error and time-step rule (S11.10), (S11.11) are in newmark_const.hpp.
#pragma once

#include <array>
#include <vector>

#include "assembly.hpp"
#include "skyline.hpp"

namespace seis2d {

// 11 eq (S11.1): M u'' + C u' + K u = f(t), C = C_R + diag(c_b), f(t) = g_0 s_0(t) + g_1 s_1(t).
// Viscous base: g_d = P_d, c_b = diagonal of C_b. Rigid base: u relative, g_d = -m_d, c_b = 0.
struct NewmarkSystem {
    Skyline M, K, C_R;        // one profile; M consistent
    std::vector<double> c_b;  // n_eq entries, >= 0
    std::vector<double> g0;   // n_eq entries
    std::vector<double> g1;   // n_eq entries
};

class Newmark {
public:
    // 11 eq (S11.3), (S11.4), (S11.7), A2 steps 5, 6: forms and factorises A once, solves for the initial acceleration.
    // s_at_0 = {s_0(0), s_1(0)}. Throws std::invalid_argument "newmark: dt" (not finite or <= 0), "newmark: profile"
    // (M, K, C_R differ in first, start or val length), "newmark: c_b" (length, negative, not finite), "newmark: load"
    // (g0 or g1 length), "newmark: initial" (u0 or v0 length); std::runtime_error "step 0:".
    Newmark(NewmarkSystem system, double dt, const std::vector<double>& u0, const std::vector<double>& v0,
            std::array<double, 2> s_at_0);

    // 11 eq (S11.5)-(S11.7), A2 step 7: advances by dt with s_next = {s_0, s_1} at the new time; the stored factor is
    // used. Throws std::runtime_error "step <n>:", n the number of the state that is not finite.
    void step(std::array<double, 2> s_next);

    const std::vector<double>& u() const { return u_; }
    const std::vector<double>& v() const { return v_; }
    const std::vector<double>& a() const { return a_; }
    int n() const { return n_; }  // number of steps taken

private:
    // 11 eq (S11.1), (S11.5): rhs_ = f(s) - C v - K u.
    void right_side(std::array<double, 2> s, const std::vector<double>& u, const std::vector<double>& v);
    // 11 eq (S11.7).
    void check_state() const;

    NewmarkSystem sys_;
    double dt_;
    SkylineFactor A_;  // factor of A, (S11.3)
    std::vector<double> u_, v_, a_;
    std::vector<double> ut_, vt_, rhs_, Cv_, Ku_;  // work
    int n_ = 0;
};

// 11 A2 step 8: histories of the recorded equations and the final state.
struct NewmarkHistory {
    std::vector<std::vector<double>> u, v, a;  // [r][n]: equation record[r] at t_n = n dt, n = 0..N_t
    std::vector<double> u_end, v_end, a_end;   // all n_eq equations at n = N_t
};

// 11 A2 step 8: runs N_t = length of s0 - 1 steps from u0, v0. Only the equations in record are stored (24 bytes per
// equation and step). Throws std::invalid_argument "newmark: series" (s0, s1 of unequal length, or length < 2),
// "newmark: record" (entry outside 0..n_eq-1), and as Newmark.
NewmarkHistory newmark_run(const NewmarkSystem& system, double dt, const std::vector<double>& s0,
                           const std::vector<double>& s1, const std::vector<double>& u0, const std::vector<double>& v0,
                           const std::vector<int>& record);

// 11 eq (S11.8), A2 step 8: total motion of one equation, rel_n + ground_n, for u, u' or u''. ground is the history of
// the same quantity in the direction of that equation. Throws std::invalid_argument "newmark: series" unless both have
// the same length.
std::vector<double> total_history(const std::vector<double>& rel, const std::vector<double>& ground);

}  // namespace seis2d
