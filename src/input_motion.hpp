// Copied unchanged from the 1D project (read-only source), 2026-12-05.
// Source: code/src/input_motion.hpp
// Source sha256: 674e161cfd6f866682ef5f38715006d0a31e808ba01ef29e60b601ff5b48aa6e
// Only this header comment was added; the content below is the original.
// Input motion: record to outcrop velocity on the analysis grid,
// docs/math/10_input_motion.md (module input_motion).
#pragma once

#include <istream>
#include <map>
#include <string>
#include <vector>

namespace seis {

// 10 §1: standard gravity g0 [m/s^2].
constexpr double kG0 = 9.80665;

// 10 §1 (record read in place from input/client/) and §3 Step 1 (read the record); 10 states no
// file format, so the CSV rules here are implementation detail: split one CSV line into fields;
// handles double-quoted fields with embedded commas and "" escapes; strips a trailing '\r'.
std::vector<std::string> split_csv_line(const std::string& line);

// File reading for 10 §1 / §3 Step 1 and §2.7 step 1 (input/parameters.csv, also read by 13 §3.5):
// remove a leading UTF-8 byte-order mark (EF BB BF) from the FIRST line of a
// file, so the first header name is not "\xEF\xBB\xBFtime_s". No-op if absent. 10 §2.1 (N19, test 10-q).
void strip_utf8_bom(std::string& first_line);

// 10 §1 (samples a^rec_i in g at t_i = i dt_r, file read in place), checked afterwards by §2.1:
// record columns read from a CSV file with a header row.
struct RecordFile {
    std::vector<double> t;    // time column [s] (empty if the file has none)
    std::vector<double> a_g;  // acceleration [g]
};

// 10 §1 (record a^rec_i in g, read in place from input/client/) and §3 Step 1 (read the record);
// the §2.1 checks follow in record_time_step / record_to_si. 10 states no file format.
// Reads columns `acc_column` (and `time_column` if present) from a CSV file; a leading UTF-8 BOM
// on the header line is skipped (strip_utf8_bom).
// The file is only read; nothing is copied.
RecordFile read_record_csv(const std::string& path, const std::string& acc_column = "acceleration_g",
                           const std::string& time_column = "time_s");

// 10 §2.1: time step from a time column; checks |t_i - i dt| <= 1e-9 dt (uniform, t_0 = 0).
double record_time_step(const std::vector<double>& t);

// 10 §2.1: a_i = s g0 a_rec_i [m/s^2]; checks finite values and N_r >= 2.
std::vector<double> record_to_si(const std::vector<double>& a_g, double scale);

// 10 §2.1: PGA = max_i |a_i|.
double peak_abs(const std::vector<double>& a);

// 10 §2.5: N_t = floor(T_rec/dt + 1e-9), T_rec = (N_r - 1) dt_r.
int analysis_steps(int Nr, double dt_r, double dt);

// 10 §2.3: index rule. Returns i (clamped to <= N_r - 2) and weight w for grid point n.
struct GridIndex {
    int i;
    double w;
};
GridIndex grid_index(int n, double dt_r, double dt, int Nr);

// 10 eq (10.1) with the §2.3 index rule: a_n = (1 - w) a_i + w a_{i+1}, n = 0..Nt.
std::vector<double> interpolate_to_grid(const std::vector<double>& a, double dt_r, double dt, int Nt);

// 10 eq (10.3): trapezoidal integration from rest; v and d resized to a_n.size().
void integrate_trapezoid(const std::vector<double>& a_n, double dt, std::vector<double>& v, std::vector<double>& d);

// 10 §2.2 option (b), reference only (not used, Q10 decision): a_i <- a_i - mean(a).
std::vector<double> baseline_mean_removal(const std::vector<double>& a);

// 10 §2.2 option (c), reference only (not used, Q10 decision): least-squares polynomial p(t)
// of degree m (1-3) fitted to v(t) (trapezoid of a on its own grid t_i = i dt, from rest),
// then a_i <- a_i - p'(t_i).
std::vector<double> baseline_polynomial(const std::vector<double>& a, double dt, int degree);

// 10 eq (10.2): linear-interpolation gain sinc^2(f dt_r).
double linear_interp_gain(double f, double dt_r);

// 10 §2.4: e_v,max = |a_{i+1} - a_i| dt_r / 8.
double velocity_interp_error_bound(double a_i, double a_ip1, double dt_r);

// 10 §3 Steps 2-7: grid, interpolation, integration, self-check and diagnostics.
struct InputMotion {
    double dt_r = 0.0, dt = 0.0;
    int Nr = 0, Nt = 0;
    std::vector<double> a;  // a_n on t_n = n dt, n = 0..Nt [m/s^2]
    std::vector<double> v;  // v_n = u_out_dot(t_n) [m/s] (to 09)
    std::vector<double> d;  // d_n [m] (diagnostics only)
    double pga_rec = 0.0, pga_grid = 0.0, pgv = 0.0, pgd = 0.0, v_end_over_pgv = 0.0, d_end = 0.0;
    std::string baseline = "none (as supplied)";  // 10 §3 Step 3 (Q10)
};
InputMotion process_input_motion(const std::vector<double>& a_rec_si, double dt_r, double dt);

// 10 §2.7 (N20, approved 2026-12-04): Case 1 parameter file. The one shared reader for the Case 1
// run (rows 1-19) and Part B (row 20, 13 §3.5). Every error is a std::runtime_error with the exact
// text of 10 §2.7; on an error nothing is handed on.
constexpr const char* kCase1ParameterFile = "input/parameters.csv";  // 10 §2.7 step 1 (path: user decision 2026-12-04)

// 10 §2.7 table: one expected row (parameter, layer, unit text).
struct ExpectedParameterRow {
    const char* parameter;
    const char* layer;
    const char* unit;
};
// 10 §2.7 table: the 20 expected rows in table order (rows 1-19 Case 1, row 20 Part B).
const std::vector<ExpectedParameterRow>& case1_expected_rows();

// 10 §2.7 steps 1-2: one row of the file (columns unit and value as text; source is never parsed).
struct ParameterRow {
    std::string unit, value;
    int line;  // line number in the file (header = 1)
};
struct ParameterFile {
    std::string path;                                                  // the file opened
    std::map<std::pair<std::string, std::string>, ParameterRow> rows;  // (parameter, layer) -> row
};
// 10 §2.7 steps 1-2: BOM removed, header check, split rows, unexpected-row and duplicate-row checks
// over the whole file in file order. `path` is only recorded in the result.
ParameterFile read_parameter_file(std::istream& in, const std::string& path);
ParameterFile read_parameter_file(const std::string& path);

// 10 §2.7 step 3 for one expected row: missing-row and unit checks; returns the row.
const ParameterRow& expected_row(const ParameterFile& f, const ExpectedParameterRow& e);

// 10 §2.7 step 4 (rows 1-19): one finite number, parsed completely.
struct TableValue {
    double v;
    int line;  // line number in the file (header = 1)
};

// 10 §2.7 step 5 (Case 1): H_j, V_s,j, rho_j (04), xi_j (07), rho_b, V_b (09), xi_rs (13).
struct BaselineLayerInput {
    std::string name;  // layer key L1..L4
    TableValue H, vs, rho, xi;
};
struct BaselineInputs {
    std::string path;                        // the only parameter file opened (10-p)
    std::vector<BaselineLayerInput> layers;  // L1..L4, top down
    TableValue rho_b, vs_b, xi_rs;           // density / BASE, vs / BASE, spectrum_damping / all
    std::vector<std::string> keys_read;      // every parameter name looked up, in order (10-p)
};
// Layer keys of the Case 1 profile, top down (10 §2.7 table): L1, L2, L3, L4.
const std::vector<std::string>& case1_layer_names();
// 10 §2.7 steps 3-5 for the Case 1 run (rows 1-19, table order; step 3 for all rows before step 4).
BaselineInputs load_case1_inputs(const ParameterFile& f);
// 10 §2.7 steps 1-5 for the Case 1 run, reading `path` (drivers: kCase1ParameterFile).
BaselineInputs load_case1_inputs(const std::string& path);

// 10 §2.7 step 3 for Part B (row 20 only): the damping_ratios row (value text validated by 13 §3.5).
const ParameterRow& partb_damping_row(const ParameterFile& f);

}  // namespace seis
