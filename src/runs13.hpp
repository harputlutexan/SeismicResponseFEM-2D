// Stage 13: shared module of the system-verification tests (s_01, s_02, b_01, b_04) and the driver drv_s13.
// Source: docs/math/13_system_verification.md, Part A (Status: APPROVED, user, 2026-12-11), equations (S13.2)-(S13.7),
// A2 steps 3-5, A4. Stages 7 to 12 are called unchanged. SI units; x horizontal, z down; d = 0 (x), 1 (z).
// Data errors (missing or malformed file, missing parameter, failed reference check) throw std::runtime_error with a
// message that names the file; argument errors throw std::invalid_argument.
// Confidential: the site functions touch client-derived data; no record or site value is written in this file.
#pragma once

#include <map>
#include <string>
#include <utility>
#include <vector>

#include "input_motion.hpp"
#include "mesh.hpp"
#include "response_spectrum.hpp"

namespace runs13 {

// ---- fixed paths (13 A4) ----
constexpr const char* kParametersPath = "input/parameters.csv";
constexpr const char* kBaselineSpectrum = "input/reference_1d/case1_spectrum_surface.csv";
constexpr const char* kRun4Spectrum = "input/reference_1d/eql_iter04_spectrum_surface.csv";
constexpr const char* kBaselineLayers = "input/reference_1d/case1_layers.csv";
constexpr const char* kRun4Layers = "input/reference_1d/eql_iter04_layers.csv";

// ---- 13 A2 step 4: parameter reader (input/parameters.csv: parameter, layer, unit, value, source) ----
struct Parameters {
    std::string path;
    std::map<std::pair<std::string, std::string>, double> rows;  // (parameter, layer) -> value
    // Throws std::runtime_error naming the file if the row is absent.
    double get(const std::string& parameter, const std::string& layer) const;
};
// A BOM is removed, the header must begin parameter, layer, unit, value; every row needs a finite number in the value
// column; a duplicate (parameter, layer) row throws.
Parameters read_parameters(const std::string& path);

// ---- 13 A2 step 4: model builders (13 A1 s_01, s_02; layer keys L1..L4 and BASE) ----
struct SiteModel {
    std::vector<seis2d::SoilLayer> layers;  // G_j = rho_j Vs_j^2, (S7.1)
    std::vector<double> xi;                 // damping ratio per layer
    double rho_b = 0.0, vs_b = 0.0, nu_b = 0.0;
    double xi_rs = 0.0;                     // spectrum damping
    double f_max = 0.0, eps_t = 0.0;
    seis2d::MeshSettings settings{};
};
// run4 false: baseline (vs, damping); true: run 4 values (vs_run4, damping_run4) as a plain linear profile.
SiteModel site_model(const Parameters& p, bool run4);

// 10 A1: the project record in SI (scale 1) and its step.
struct Record {
    std::vector<double> a_si;
    double dt_r = 0.0;
};
Record load_record(const std::string& path);

// ---- 13 A1 s_01, s_02: the tied column run ----
struct SiteResult {
    double dt = 0.0;
    int Nt = 0;
    std::vector<double> a_s;          // a_s of (S12.6), n = 0..N_t
    std::vector<double> gamma_layer;  // gamma_j^max of (S12.8), one per layer
    std::vector<double> f;            // 2D spectrum grid f_k, k = 0..600
    std::vector<double> S;            // S_k = PSA(f_k) / g_0, (S13.3)
    seis::SpectraResult spectra{};    // as computed by compute_spectra (S12.9)
};
SiteResult run_site(const SiteModel& m, const Record& rec);

// ---- reference files (13 A4): columns by header name, extras ignored ----
// a0_mps2 of the stored history; checks t_s: |t_n - n dt| <= 1e-9 dt and length N_t + 1.
std::vector<double> read_history_reference(const std::string& path, double dt, int Nt);
// SA_g of the stored spectrum; checks row count and f_Hz equal to f2d, taken at 12 significant digits ("%.12g", 13 A2
// step 3, amendment G1a), to 1e-12 relative, otherwise throws naming the check (row count or grid) and the file.
std::vector<double> read_spectrum_reference(const std::string& path, const std::vector<double>& f2d);
// gamma_max, one row per layer; checks the row count and, if a column `layer` exists, the order 1..n.
std::vector<double> read_layer_reference(const std::string& path, std::size_t n_layers);

// 13 eq (S13.2), (S13.3), (S13.4). Sizes must be equal (std::invalid_argument); gamma1d > 0.
// 13 A2 step 3: these and the S13.6, S13.7 functions below throw std::runtime_error on a NaN or Inf in an argument or
// in the result.
double metric_ra(const std::vector<double>& a2d, const std::vector<double>& a1d);
double metric_rS(const std::vector<double>& S2d, const std::vector<double>& S1d);
double metric_rgamma(const std::vector<double>& g2d, const std::vector<double>& g1d);

// ---- R5 (13 A2 step 5, c_13-7): output paths of the spectra of a run ----
struct SpectraPaths {
    std::string spectra_csv;  // output/<run>/spectra.csv
    std::string table_md;     // output/build/<run>_spectra_table.md
};
SpectraPaths spectra_paths(const std::string& run);

// ---- 13 A1 b_01, b_04: pulse in a homogeneous column ----
// d = 0 (S wave) or 1 (P wave); the base density is rho_b_factor times the layer density, Vs_b and nu_b equal to the layer.
struct PulseCase {
    int d;
    double rho_b_factor;
};
extern const PulseCase kSMatched, kPMatched, kS3rho;

struct PulseRun {
    int d = 0, s = 1;
    double h = 0.0;   // h_s = 0.8 / s
    double dt = 0.0;  // dt_r / (10 s)
    double T = 0.0;   // H / c
    double c = 0.0;   // Vs (d = 0) or Vp (d = 1)
    double Z = 0.0;   // rho c
    double c_b = 0.0; // (S8.5), direction d
    std::vector<double> t, vout, u0dot;  // t_n = n dt; vout = motion.v_n (S12.3); u0dot = total surface velocity
};
// 13 eq (S13.5), A1: the column of the test values, refinement s >= 1.
PulseRun run_pulse(const PulseCase& c, int s);

// 13 eq (S13.6): energy centroid, sums over all n.
double centroid(const std::vector<double>& t, const std::vector<double>& y);
double delay_error(const PulseRun& r);        // e_s
double amplitude_ratio(const PulseRun& r);    // q
double observed_rate(double e_coarse, double e_fine);  // p_k = log2(e_coarse / e_fine)

// 13 eq (S13.7): windows k = 1, 2 at t_0 + (2k - 1) T, half width 3 sigma, grid maximum of |u0dot|.
struct Reflection {
    double Gamma = 0.0;
    double Rb = 0.0;      // (Z - c_b) / (Z + c_b)
    double rel = 0.0;     // |Gamma / Rb - 1|; NaN if matched
    bool matched = false; // rho_b_factor == 1: R_b = 0 by definition
};
Reflection reflection(const PulseRun& r, double rho_b_factor);

}  // namespace runs13
