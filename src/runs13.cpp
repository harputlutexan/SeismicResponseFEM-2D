// Stage 13: implementation of runs13.hpp.
// Source: docs/math/13_system_verification.md, Part A (Status: APPROVED, user, 2026-12-11).
#include "runs13.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <stdexcept>

#include "assembly.hpp"
#include "boundary.hpp"
#include "newmark2d.hpp"
#include "newmark_const.hpp"
#include "rayleigh2d.hpp"
#include "site2d.hpp"
#include "wave_params.hpp"

namespace runs13 {

namespace {

// ---- csv helpers ----
struct CsvTable {
    std::string path;
    std::vector<std::string> header;
    std::vector<std::vector<std::string>> rows;
    std::vector<int> line;  // file line of each row (header = 1)
};

std::string trim(const std::string& s) {
    std::size_t a = 0, b = s.size();
    while (a < b && (s[a] == ' ' || s[a] == '\t' || s[a] == '\r')) ++a;
    while (b > a && (s[b - 1] == ' ' || s[b - 1] == '\t' || s[b - 1] == '\r')) --b;
    return s.substr(a, b - a);
}

CsvTable read_csv_table(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open " + path);
    CsvTable t;
    t.path = path;
    std::string ln;
    if (!std::getline(in, ln)) throw std::runtime_error(path + ": empty file");
    seis::strip_utf8_bom(ln);
    for (const std::string& h : seis::split_csv_line(ln)) t.header.push_back(trim(h));
    int line = 1;
    while (std::getline(in, ln)) {
        ++line;
        if (trim(ln).empty()) continue;
        t.rows.push_back(seis::split_csv_line(ln));
        t.line.push_back(line);
    }
    return t;
}

int column_index(const CsvTable& t, const std::string& name) {
    for (std::size_t k = 0; k < t.header.size(); ++k)
        if (t.header[k] == name) return static_cast<int>(k);
    return -1;
}

double parse_number(const std::string& text, const std::string& path, int line, const std::string& what) {
    const std::string s = trim(text);
    char* end = nullptr;
    const double v = std::strtod(s.c_str(), &end);
    if (s.empty() || end != s.c_str() + s.size() || !std::isfinite(v))
        throw std::runtime_error(path + ": line " + std::to_string(line) + ": " + what + " is not a finite number");
    return v;
}

// Column `name` as numbers; a missing column or a short or non-numeric row throws, naming the file.
std::vector<double> numeric_column(const CsvTable& t, const std::string& name) {
    const int c = column_index(t, name);
    if (c < 0) throw std::runtime_error(t.path + ": column '" + name + "' not found");
    std::vector<double> out;
    out.reserve(t.rows.size());
    for (std::size_t r = 0; r < t.rows.size(); ++r) {
        if (static_cast<int>(t.rows[r].size()) <= c)
            throw std::runtime_error(t.path + ": line " + std::to_string(t.line[r]) + ": short row");
        out.push_back(parse_number(t.rows[r][c], t.path, t.line[r], "column '" + name + "'"));
    }
    return out;
}

int to_int(double v, const std::string& what) {
    if (!(std::fabs(v) < 1e9) || v != std::floor(v)) throw std::runtime_error(what + " must be an integer");
    return static_cast<int>(v);
}

const char* const kLayerKeys[4] = {"L1", "L2", "L3", "L4"};

// 13 A2 step 3: any NaN or Inf in a compared or computed quantity of an S13 row is a FAIL. A comparison or std::max
// would swallow a NaN, so every quantity is checked before it is used and every result after it is formed.
double require_finite(double v, const char* what) {
    if (!std::isfinite(v)) throw std::runtime_error(std::string(what) + ": NaN or Inf");
    return v;
}
void require_finite(const std::vector<double>& v, const char* what) {
    for (double x : v) require_finite(x, what);
}

}  // namespace

// ---- 13 A2 step 4: parameters ----
double Parameters::get(const std::string& parameter, const std::string& layer) const {
    const auto it = rows.find({parameter, layer});
    if (it == rows.end()) throw std::runtime_error(path + ": missing row (" + parameter + ", " + layer + ")");
    return it->second;
}

Parameters read_parameters(const std::string& path) {
    const CsvTable t = read_csv_table(path);
    const char* const want[4] = {"parameter", "layer", "unit", "value"};
    if (t.header.size() < 4) throw std::runtime_error(path + ": header needs parameter, layer, unit, value");
    for (int k = 0; k < 4; ++k)
        if (t.header[k] != want[k]) throw std::runtime_error(path + ": header column " + std::to_string(k + 1) + " must be '" + want[k] + "'");
    Parameters p;
    p.path = path;
    for (std::size_t r = 0; r < t.rows.size(); ++r) {
        const std::vector<std::string>& f = t.rows[r];
        if (f.size() < 4) throw std::runtime_error(path + ": line " + std::to_string(t.line[r]) + ": short row");
        const double v = parse_number(f[3], path, t.line[r], "value");
        const std::pair<std::string, std::string> key{trim(f[0]), trim(f[1])};
        if (!p.rows.emplace(key, v).second)
            throw std::runtime_error(path + ": line " + std::to_string(t.line[r]) + ": duplicate row (" + key.first + ", " + key.second + ")");
    }
    return p;
}

// ---- 13 A1 s_01, s_02: model ----
SiteModel site_model(const Parameters& p, bool run4) {
    SiteModel m;
    for (const char* key : kLayerKeys) {
        const double H = p.get("thickness", key);
        const double rho = p.get("density", key);
        const double vs = p.get(run4 ? "vs_run4" : "vs", key);
        const double nu = p.get("poisson", key);
        m.layers.push_back({H, rho, rho * vs * vs, nu});  // G_j = rho_j Vs_j^2
        m.xi.push_back(p.get(run4 ? "damping_run4" : "damping", key));
    }
    m.rho_b = p.get("density", "BASE");
    m.vs_b = p.get("vs", "BASE");
    m.nu_b = p.get("poisson", "BASE");
    m.xi_rs = p.get("spectrum_damping", "all");
    m.f_max = p.get("f_max", "all");
    m.eps_t = p.get("eps_t", "all");
    m.settings.f_max = m.f_max;
    m.settings.n_lambda = to_int(p.get("elements_per_wavelength", "all"), "elements_per_wavelength");
    m.settings.s = to_int(p.get("refinement", "all"), "refinement");
    m.settings.b = p.get("width", "all");
    m.settings.nx0 = to_int(p.get("base_columns", "all"), "base_columns");
    m.settings.a_max = p.get("aspect_max", "all");
    return m;
}

Record load_record(const std::string& path) {
    const seis::RecordFile rf = seis::read_record_csv(path);  // names the file if it cannot be opened
    Record r;
    r.dt_r = seis::record_time_step(rf.t);                    // 10 A2.1
    r.a_si = seis::record_to_si(rf.a_g, 1.0);
    return r;
}

// 13 A1 s_01, s_02; stages 7-12 unchanged.
SiteResult run_site(const SiteModel& m, const Record& rec) {
    using namespace seis2d;
    const seis::TimeStepRule rule = seis::time_step_rule(m.f_max, rec.dt_r, m.eps_t);  // (S11.11)
    const seis::InputMotion motion = seis::process_input_motion(rec.a_si, rec.dt_r, rule.dt);
    const Mesh mesh = build_mesh(m.layers, m.settings);                                // (S7.2)
    const EquationMap map = build_equation_map(mesh, true, false);                     // tied, viscous base (S8.1)
    const Assembly A = assemble(mesh, map);
    const RayleighLayers rl = rayleigh_layers(m.layers, m.xi, m.f_max);                // (S9.1), (S9.2)
    const Skyline CR = assemble_rayleigh(mesh, map, rl.coef);
    const BaseDashpot bd = base_dashpot(mesh, map, m.rho_b, m.vs_b, m.nu_b);          // (S8.5), (S8.7)
    const NewmarkSystem sys{A.M, A.K, CR, bd.C, bd.P[0], bd.P[1]};                     // C = C_R + C_b, (S9.6)
    const ColumnResponse r = column_response(mesh, map, sys, motion, rl.coef, false, 0);  // (S12.4)-(S12.8)

    SiteResult out;
    out.dt = motion.dt;
    out.Nt = motion.Nt;
    out.a_s = r.peaks.surface_a();
    for (const LayerStrainPeak& g : r.peaks.layer_gamma()) {
        if (g.e < 0) throw std::runtime_error("run_site: a layer has no element");
        out.gamma_layer.push_back(g.value);
    }
    out.spectra = seis::compute_spectra(out.a_s, motion.a, motion.dt, m.xi_rs, r.peaks.pga_s().value, motion.pga_grid,
                                        motion.pga_rec);  // (S12.9)
    for (int k = 0; k < out.spectra.n_grid; ++k) {
        // The copied oscillator takes its peak with ">", which skips a NaN; a NaN stays in the state to the end.
        require_finite(out.spectra.surf[k].x_end, "run_site: oscillator state");
        require_finite(out.spectra.surf[k].xd_end, "run_site: oscillator state");
        out.f.push_back(out.spectra.f[k]);
        out.S.push_back(out.spectra.surf[k].PSA / seis::kG0);  // (S13.3)
    }
    require_finite(out.a_s, "run_site: surface acceleration");
    require_finite(out.gamma_layer, "run_site: layer peak strain");
    require_finite(out.f, "run_site: frequency");
    require_finite(out.S, "run_site: spectrum");
    return out;
}

// ---- references ----
std::vector<double> read_history_reference(const std::string& path, double dt, int Nt) {
    const CsvTable t = read_csv_table(path);
    const std::vector<double> time = numeric_column(t, "t_s");
    const std::vector<double> a = numeric_column(t, "a0_mps2");
    if (a.size() != static_cast<std::size_t>(Nt) + 1)
        throw std::runtime_error(path + ": history length check: " + std::to_string(a.size()) + " rows, need N_t + 1 = " +
                                 std::to_string(Nt + 1));
    for (std::size_t n = 0; n < time.size(); ++n)
        if (!(std::fabs(time[n] - static_cast<double>(n) * dt) <= 1e-9 * dt))
            throw std::runtime_error(path + ": time column check: |t_n - n dt| > 1e-9 dt at n = " + std::to_string(n));
    return a;
}

std::vector<double> read_spectrum_reference(const std::string& path, const std::vector<double>& f2d) {
    const CsvTable t = read_csv_table(path);
    const std::vector<double> f = numeric_column(t, "f_Hz");
    const std::vector<double> sa = numeric_column(t, "SA_g");
    if (f.size() != f2d.size())
        throw std::runtime_error(path + ": spectral row count check: " + std::to_string(f.size()) + " rows, 2D grid has " +
                                 std::to_string(f2d.size()));
    for (std::size_t k = 0; k < f.size(); ++k) {
        // 13 A2 step 3, amendment G1a: for this comparison only, the 2D f_k is taken at the stored precision (12
        // significant digits, the reference writer's "%.12g"). f2d itself is not changed.
        char text[32];
        std::snprintf(text, sizeof text, "%.12g", f2d[k]);
        const double f12 = std::strtod(text, nullptr);
        if (!(std::fabs(f[k] - f12) <= 1e-12 * f[k]))
            throw std::runtime_error(path + ": spectral grid check: f_k differs from the 2D grid (1e-12 relative) at k = " +
                                     std::to_string(k));
    }
    return sa;
}

std::vector<double> read_layer_reference(const std::string& path, std::size_t n_layers) {
    const CsvTable t = read_csv_table(path);
    const std::vector<double> g = numeric_column(t, "gamma_max");
    if (g.size() != n_layers)
        throw std::runtime_error(path + ": layer count check: " + std::to_string(g.size()) + " rows, model has " +
                                 std::to_string(n_layers) + " layers");
    if (column_index(t, "layer") >= 0) {
        const std::vector<double> id = numeric_column(t, "layer");
        for (std::size_t j = 0; j < id.size(); ++j)
            if (id[j] != static_cast<double>(j + 1))
                throw std::runtime_error(path + ": layer order check: row " + std::to_string(j + 1) + " is not layer " +
                                         std::to_string(j + 1));
    }
    return g;
}

// ---- 13 eq (S13.2)-(S13.4) ----
namespace {
double max_abs(const std::vector<double>& v) {
    double m = 0.0;
    for (double x : v) m = std::max(m, std::fabs(x));
    return m;
}
void same_size(const std::vector<double>& a, const std::vector<double>& b, const char* what) {
    if (a.size() != b.size() || a.empty()) throw std::invalid_argument(std::string(what) + ": sizes differ or empty");
}
}  // namespace

// 13 eq (S13.2)
double metric_ra(const std::vector<double>& a2d, const std::vector<double>& a1d) {
    same_size(a2d, a1d, "metric_ra");
    require_finite(a2d, "metric_ra: 2D history");
    require_finite(a1d, "metric_ra: reference history");
    double num = 0.0;
    for (std::size_t n = 0; n < a2d.size(); ++n) num = std::max(num, std::fabs(a2d[n] - a1d[n]));
    const double den = max_abs(a1d);
    if (!(den > 0.0)) throw std::invalid_argument("metric_ra: reference peak is 0");
    return require_finite(num / den, "metric_ra");
}

// 13 eq (S13.3)
double metric_rS(const std::vector<double>& S2d, const std::vector<double>& S1d) {
    same_size(S2d, S1d, "metric_rS");
    require_finite(S2d, "metric_rS: 2D spectrum");
    require_finite(S1d, "metric_rS: reference spectrum");
    double num = 0.0, den = 0.0;
    for (std::size_t k = 0; k < S2d.size(); ++k) {
        num = std::max(num, std::fabs(S2d[k] - S1d[k]));
        den = std::max(den, S1d[k]);
    }
    if (!(den > 0.0)) throw std::invalid_argument("metric_rS: reference peak is not positive");
    return require_finite(num / den, "metric_rS");
}

// 13 eq (S13.4)
double metric_rgamma(const std::vector<double>& g2d, const std::vector<double>& g1d) {
    same_size(g2d, g1d, "metric_rgamma");
    require_finite(g2d, "metric_rgamma: 2D strain");
    require_finite(g1d, "metric_rgamma: reference strain");
    double r = 0.0;
    for (std::size_t j = 0; j < g2d.size(); ++j) {
        if (!(g1d[j] > 0.0)) throw std::invalid_argument("metric_rgamma: reference strain is not positive");
        r = std::max(r, std::fabs(g2d[j] - g1d[j]) / g1d[j]);
    }
    return require_finite(r, "metric_rgamma");
}

// ---- R5 ----
SpectraPaths spectra_paths(const std::string& run) {
    return {"output/" + run + "/spectra.csv", "output/build/" + run + "_spectra_table.md"};
}

// ---- 13 A1 b_01, b_04 ----
const PulseCase kSMatched{0, 1.0};
const PulseCase kPMatched{1, 1.0};
const PulseCase kS3rho{0, 3.0};

namespace {
// Test values of 13 A1 (SI).
constexpr double kRho = 2000.0, kVs = 200.0, kNu = 0.3, kH = 60.0;
constexpr double kFmax = 25.0;
constexpr int kNlambda = 10;
constexpr double kAmax = 5.0;
constexpr double kA = 0.1, kT0 = 0.25, kSigma = 0.04, kDtR = 0.01;
constexpr int kNr = 151;
}  // namespace

// 13 eq (S13.5), A1.
PulseRun run_pulse(const PulseCase& c, int s) {
    using namespace seis2d;
    if (s < 1) throw std::invalid_argument("run_pulse: s must be >= 1");
    if (c.d != 0 && c.d != 1) throw std::invalid_argument("run_pulse: d must be 0 or 1");
    const double G = kRho * kVs * kVs;
    const std::vector<SoilLayer> layers = {{kH, kRho, G, kNu}};
    MeshSettings st{};
    st.f_max = kFmax;
    st.n_lambda = kNlambda;
    st.s = s;
    st.b = 1.0;
    st.nx0 = 1;
    st.a_max = kAmax;
    const Mesh mesh = build_mesh(layers, st);
    const EquationMap map = build_equation_map(mesh, true, false);
    const Assembly A = assemble(mesh, map);
    const RayleighLayers rl = rayleigh_layers(layers, {0.0}, kFmax);  // xi = 0: all coefficients 0
    const Skyline CR = assemble_rayleigh(mesh, map, rl.coef);
    const BaseDashpot bd = base_dashpot(mesh, map, c.rho_b_factor * kRho, kVs, kNu);
    const NewmarkSystem sys{A.M, A.K, CR, bd.C, bd.P[0], bd.P[1]};

    std::vector<double> a_rec(kNr);  // (S13.5)
    for (int i = 0; i < kNr; ++i) {
        const double ti = i * kDtR;
        const double v = kA * std::exp(-std::pow((ti - kT0) / kSigma, 2));
        a_rec[i] = -2.0 * (ti - kT0) / (kSigma * kSigma) * v;
    }
    PulseRun r;
    r.d = c.d;
    r.s = s;
    r.h = 0.8 / s;
    r.dt = kDtR / (10.0 * s);
    const seis::InputMotion motion = seis::process_input_motion(a_rec, kDtR, r.dt);
    const ColumnResponse resp = column_response(mesh, map, sys, motion, rl.coef, false, c.d);
    r.c = c.d == 0 ? shear_speed(kRho, G) : p_speed(kRho, G, kNu);
    r.Z = kRho * r.c;
    r.T = kH / r.c;
    r.c_b = bd.c[c.d];
    r.vout = motion.v;
    r.u0dot = resp.peaks.surface_v();
    r.t.resize(r.vout.size());
    for (std::size_t n = 0; n < r.t.size(); ++n) r.t[n] = static_cast<double>(n) * r.dt;
    if (r.u0dot.size() != r.vout.size()) throw std::runtime_error("run_pulse: history length mismatch");
    require_finite(r.vout, "run_pulse: pulse");
    require_finite(r.u0dot, "run_pulse: surface velocity");
    for (double x : {r.c, r.Z, r.T, r.c_b}) require_finite(x, "run_pulse: column value");
    return r;
}

// 13 eq (S13.6)
double centroid(const std::vector<double>& t, const std::vector<double>& y) {
    if (t.size() != y.size() || t.empty()) throw std::invalid_argument("centroid: sizes differ or empty");
    require_finite(t, "centroid: time");
    require_finite(y, "centroid: series");
    double num = 0.0, den = 0.0;
    for (std::size_t n = 0; n < y.size(); ++n) {
        num += t[n] * y[n] * y[n];
        den += y[n] * y[n];
    }
    require_finite(num, "centroid: sum of t y^2");
    require_finite(den, "centroid: sum of y^2");
    if (!(den > 0.0)) throw std::invalid_argument("centroid: series is 0");
    return require_finite(num / den, "centroid");
}

// 13 eq (S13.6): e_s
double delay_error(const PulseRun& r) {
    require_finite(r.T, "delay_error: T");
    return require_finite(std::fabs(centroid(r.t, r.u0dot) - centroid(r.t, r.vout) - r.T) / r.T, "delay_error");
}

// 13 eq (S13.6): q
double amplitude_ratio(const PulseRun& r) {
    require_finite(r.vout, "amplitude_ratio: pulse");
    require_finite(r.u0dot, "amplitude_ratio: surface velocity");
    const double d = max_abs(r.vout);
    if (!(d > 0.0)) throw std::invalid_argument("amplitude_ratio: pulse is 0");
    return require_finite(max_abs(r.u0dot) / d, "amplitude_ratio");
}

// 13 eq (S13.6): p_k
// A zero or non-finite error gives a non-finite rate, which throws (+Inf would pass ">= limit").
double observed_rate(double e_coarse, double e_fine) {
    require_finite(e_coarse, "observed_rate: coarse error");
    require_finite(e_fine, "observed_rate: fine error");
    return require_finite(std::log2(e_coarse / e_fine), "observed_rate");
}

// 13 eq (S13.7)
Reflection reflection(const PulseRun& r, double rho_b_factor) {
    require_finite(r.t, "reflection: time");
    require_finite(r.u0dot, "reflection: surface velocity");
    for (double x : {rho_b_factor, r.T, r.Z, r.c_b}) require_finite(x, "reflection: column value");
    double peak[2];
    for (int k = 1; k <= 2; ++k) {
        const double centre = kT0 + (2 * k - 1) * r.T;  // nominal T
        bool found = false;
        double best = 0.0, signed_v = 0.0;
        for (std::size_t n = 0; n < r.t.size(); ++n) {
            if (!(std::fabs(r.t[n] - centre) <= 3.0 * kSigma)) continue;
            const double m = std::fabs(r.u0dot[n]);
            if (!found || m > best) {  // first occurrence of the grid maximum
                found = true;
                best = m;
                signed_v = r.u0dot[n];
            }
        }
        if (!found) throw std::runtime_error("reflection: window " + std::to_string(k) + " holds no sample");
        peak[k - 1] = signed_v;
    }
    if (peak[0] == 0.0) throw std::runtime_error("reflection: first arrival is 0");
    Reflection out;
    out.matched = rho_b_factor == 1.0;
    out.Gamma = peak[1] / peak[0];
    out.Rb = out.matched ? 0.0 : (r.Z - r.c_b) / (r.Z + r.c_b);
    require_finite(out.Gamma, "reflection: Gamma");
    require_finite(out.Rb, "reflection: R_b");
    // Matched base: rel is not a quantity of any row (NaN as "not defined", written NA by the driver).
    out.rel = out.matched ? std::numeric_limits<double>::quiet_NaN()
                          : require_finite(std::fabs(out.Gamma / out.Rb - 1.0), "reflection: |Gamma/R_b - 1|");
    return out;
}

}  // namespace runs13
