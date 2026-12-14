// Copied unchanged from the 1D project (read-only source), 2026-12-05.
// Source: code/src/response_spectrum.hpp
// Source sha256: 1b0dddf9608e548664408b46e75d203d7df821f1d4128bab8376c768aa4a6ceb
// Only this header comment was added; the content below is the original.
// 13 Response spectrum and the comparison quantities (docs/math/13_response_spectrum.md).
// Exact piecewise-linear SDOF recurrence (13.4)-(13.6), sub-steps (13.7), end diagnostic
// (13.8), frequency grid (13.9), parabolic peak refinement (13.10), RRS, ZPA_100.
#pragma once

#include <string>
#include <vector>

namespace seis {

// (13.7)
double substep_theta();                // theta_s = arccos(1 - 1e-3)
int substeps(double f, double dt);     // m(f) = max(1, ceil(pi f dt / theta_s))

// (13.5) propagator for one step h, plus the constants of (13.4).
struct SdofCoefficients {
    double f, xi, omega, omega_d, h;
    int m;
    double A11, A12, A21, A22;
    double inv_w2;        // 1 / omega^2
    double two_xi_w3;     // 2 xi / omega^3
};
// m = 0: rule (13.7); m >= 1: given number of sub-steps.
SdofCoefficients sdof_coefficients(double f, double xi, double dt, int m = 0);

struct SdofResult {
    double Sd;          // max |x|
    double PSA;         // omega^2 Sd
    double Sa_abs;      // max |2 xi omega xdot + omega^2 x|
    double t_max;       // time of max |x| (first occurrence)
    double x_end, xd_end;
    double A_end;       // (13.8)
    bool end_flag;      // A_end > Sd
    int m;
};
// §4 steps 4-6 for one frequency. a: a_g(t_n), n = 0..Nt, piecewise linear. Optional:
// x and xdot at the grid times t_n (n = 0..Nt) for tests.
SdofResult sdof_response(const std::vector<double>& a, double dt, double f, double xi, int m = 0,
                         std::vector<double>* x_grid = nullptr, std::vector<double>* xd_grid = nullptr);

// (13.9) grid f_k = 10^(-1 + k/ppd), k = 0..3 ppd, exact decade literals.
std::vector<double> spectrum_grid(int points_per_decade = 200);
// R6 check frequencies and the six added as separate oscillators (§3.1).
std::vector<double> check_frequencies();        // 1, 2, 3, 5, 8, 10, 15, 20
std::vector<double> extra_check_frequencies();  // 2, 3, 5, 8, 15, 20

// (13.10) delta for three values around the maximum; 0 if the denominator is 0.
double parabolic_delta(double y_minus, double y0, double y_plus);

// (13.10) peak with parabolic refinement in ln f over the band [ka, kb].
struct Peak {
    bool defined;     // false: zero or undefined values (13-k)
    int k;            // first index of the maximum
    double f_peak;
    double value;     // grid value y_k (no interpolated amplitude)
    double delta;
    bool at_edge;
};
// y_defined: optional mask (empty = all defined). Undefined if any value in the band is
// undefined or the maximum is 0.
Peak refine_peak(const std::vector<double>& f, const std::vector<double>& y, int ka, int kb, double dlnf,
                 const std::vector<bool>& y_defined = {});
// §3.2 secondary peaks: local maxima that are the largest within +-window points and
// >= 0.5 max y, each refined by (13.10), sorted by value (largest first).
std::vector<Peak> secondary_peaks(const std::vector<double>& f, const std::vector<double>& y, double dlnf,
                                  int window = 20);

struct SpectraResult {
    double xi, dt;
    int ppd;
    double dlnf;
    std::vector<double> f;            // grid (13.9) followed by the extra check frequencies
    int n_grid;                       // number of grid points (601 for ppd = 200)
    std::vector<SdofResult> surf, outc;
    std::vector<double> rrs;          // grid only
    std::vector<bool> rrs_defined;
    Peak peak_s, peak_o, peak_rrs;
    std::vector<Peak> secondary_s;
    double zpa100_s, zpa100_o;        // PSA at 100 Hz
    double pga_s, pga_grid, pga_rec;
    bool zpa_s_ratio_defined, zpa_o_ratio_defined;
    double zpa_s_ratio, zpa_o_ratio;  // ZPA_100 / PGA of the same history
    std::vector<double> check_f, check_psa_s, check_psa_o;
};
// 13 §0 (N19, test 13-w5): ZPA_100 / PGA; "undefined" (defined = false, value 0) if the PGA is
// 0 or not finite.
struct ZpaRatio {
    bool defined;
    double value;
};
ZpaRatio zpa_ratio(double zpa100, double pga);

// §4 steps 1-9. a_s, a_o on the same analysis grid (dt).
SpectraResult compute_spectra(const std::vector<double>& a_s, const std::vector<double>& a_o, double dt, double xi,
                              double pga_s, double pga_grid, double pga_rec, int points_per_decade = 200);
// §4 step 10.
void write_spectra(const SpectraResult& r, const std::string& spectra_path, const std::string& table_path);

}  // namespace seis
