// Copied unchanged from the 1D project (read-only source), 2026-12-05.
// Source: code/src/input_motion.cpp
// Source sha256: 1b291f4ba8457abe194fa3c9ba484354cdcf8879291074dfdf7897686e3046ef
// Only this header comment was added; the content below is the original.
#include "input_motion.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <stdexcept>

namespace seis {

namespace {
const double kPi = 3.14159265358979323846;

double parse_double(const std::string& s) {
    size_t pos = 0;
    const double v = std::stod(s, &pos);
    while (pos < s.size() && (s[pos] == ' ' || s[pos] == '\t')) ++pos;
    if (pos != s.size()) throw std::invalid_argument("read_record_csv: bad number '" + s + "'");
    return v;
}
}  // namespace

// 10 §1 and §3 Step 1 (file reading; 10 states no file format): CSV field splitter
std::vector<std::string> split_csv_line(const std::string& line_in) {
    std::string line = line_in;
    if (!line.empty() && line.back() == '\r') line.pop_back();
    std::vector<std::string> out;
    std::string cur;
    bool quoted = false;
    for (size_t k = 0; k < line.size(); ++k) {
        const char ch = line[k];
        if (quoted) {
            if (ch == '"' && k + 1 < line.size() && line[k + 1] == '"') {
                cur += '"';
                ++k;
            } else if (ch == '"') {
                quoted = false;
            } else {
                cur += ch;
            }
        } else if (ch == '"') {
            quoted = true;
        } else if (ch == ',') {
            out.push_back(cur);
            cur.clear();
        } else {
            cur += ch;
        }
    }
    out.push_back(cur);
    return out;
}

// File reading for 10 §1 / §3 Step 1 and the other CSV inputs: drop a leading UTF-8 BOM (EF BB BF).
void strip_utf8_bom(std::string& first_line) {
    if (first_line.size() >= 3 && static_cast<unsigned char>(first_line[0]) == 0xEF &&
        static_cast<unsigned char>(first_line[1]) == 0xBB && static_cast<unsigned char>(first_line[2]) == 0xBF)
        first_line.erase(0, 3);
}

// 10 §1 (record a^rec_i in g, read in place) and §3 Step 1 (read the record); §2.1 checks follow.
RecordFile read_record_csv(const std::string& path, const std::string& acc_column, const std::string& time_column) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("read_record_csv: cannot open " + path);
    std::string line;
    if (!std::getline(in, line)) throw std::runtime_error("read_record_csv: empty file");
    strip_utf8_bom(line);
    const std::vector<std::string> head = split_csv_line(line);
    int ia = -1, it = -1;
    for (size_t k = 0; k < head.size(); ++k) {
        if (head[k] == acc_column) ia = static_cast<int>(k);
        if (head[k] == time_column) it = static_cast<int>(k);
    }
    if (ia < 0) throw std::runtime_error("read_record_csv: column '" + acc_column + "' not found");
    RecordFile r;
    while (std::getline(in, line)) {
        if (line.empty() || line == "\r") continue;
        const std::vector<std::string> f = split_csv_line(line);
        if (static_cast<int>(f.size()) <= std::max(ia, it)) throw std::runtime_error("read_record_csv: short row");
        r.a_g.push_back(parse_double(f[ia]));
        if (it >= 0) r.t.push_back(parse_double(f[it]));
    }
    return r;
}

// 10 §2.1
double record_time_step(const std::vector<double>& t) {
    if (t.size() < 2) throw std::invalid_argument("record_time_step: need N_r >= 2");
    const double dt = t[1] - t[0];
    if (!(dt > 0.0)) throw std::invalid_argument("record_time_step: non-increasing time");
    for (size_t i = 0; i < t.size(); ++i)
        if (!(std::fabs(t[i] - static_cast<double>(i) * dt) <= 1e-9 * dt))
            throw std::invalid_argument("record_time_step: time column not uniform (10 §2.1)");
    return dt;
}

// 10 §2.1
std::vector<double> record_to_si(const std::vector<double>& a_g, double scale) {
    if (a_g.size() < 2) throw std::invalid_argument("record_to_si: need N_r >= 2");
    if (!std::isfinite(scale)) throw std::invalid_argument("record_to_si: scale not finite");
    std::vector<double> a(a_g.size());
    for (size_t i = 0; i < a.size(); ++i) {
        if (!std::isfinite(a_g[i])) throw std::invalid_argument("record_to_si: non-finite sample");
        a[i] = scale * kG0 * a_g[i];
    }
    return a;
}

// 10 §2.1
double peak_abs(const std::vector<double>& a) {
    double m = 0.0;
    for (double x : a) m = std::max(m, std::fabs(x));
    return m;
}

// 10 §2.5
int analysis_steps(int Nr, double dt_r, double dt) {
    if (Nr < 2 || !(dt_r > 0.0) || !(dt > 0.0)) throw std::invalid_argument("analysis_steps: bad input");
    const double T = (Nr - 1) * dt_r;
    return static_cast<int>(std::floor(T / dt + 1e-9));
}

// 10 §2.3 index rule
GridIndex grid_index(int n, double dt_r, double dt, int Nr) {
    const double R = dt_r / dt;
    const double Rr = std::round(R);
    if (std::fabs(R - Rr) <= 1e-9) {  // integer case
        const long long Ri = static_cast<long long>(Rr);
        const int i = static_cast<int>(std::min<long long>(n / Ri, Nr - 2));
        return GridIndex{i, static_cast<double>(n - i * Ri) / static_cast<double>(Ri)};
    }
    const double tn = n * dt;  // non-integer case
    const int i = static_cast<int>(std::min<double>(std::floor(tn / dt_r + 1e-9), Nr - 2));
    return GridIndex{i, (tn - i * dt_r) / dt_r};
}

// 10 eq (10.1)
std::vector<double> interpolate_to_grid(const std::vector<double>& a, double dt_r, double dt, int Nt) {
    const int Nr = static_cast<int>(a.size());
    if (Nr < 2) throw std::invalid_argument("interpolate_to_grid: need N_r >= 2");
    std::vector<double> an(Nt + 1);
    for (int n = 0; n <= Nt; ++n) {
        const GridIndex g = grid_index(n, dt_r, dt, Nr);
        an[n] = (1.0 - g.w) * a[g.i] + g.w * a[g.i + 1];
    }
    return an;
}

// 10 eq (10.3)
void integrate_trapezoid(const std::vector<double>& a_n, double dt, std::vector<double>& v, std::vector<double>& d) {
    const size_t n = a_n.size();
    v.assign(n, 0.0);
    d.assign(n, 0.0);
    for (size_t k = 0; k + 1 < n; ++k) {
        v[k + 1] = v[k] + dt / 2.0 * (a_n[k] + a_n[k + 1]);
        d[k + 1] = d[k] + dt * v[k] + dt * dt / 4.0 * (a_n[k] + a_n[k + 1]);
    }
}

// 10 §2.2 option (b)
std::vector<double> baseline_mean_removal(const std::vector<double>& a) {
    double mean = 0.0;
    for (double x : a) mean += x;
    mean /= static_cast<double>(a.size());
    std::vector<double> out(a.size());
    for (size_t i = 0; i < a.size(); ++i) out[i] = a[i] - mean;
    return out;
}

// 10 §2.2 option (c)
std::vector<double> baseline_polynomial(const std::vector<double>& a, double dt, int degree) {
    if (degree < 1 || degree > 3) throw std::invalid_argument("baseline_polynomial: degree 1-3");
    const size_t n = a.size();
    std::vector<double> v, d;
    integrate_trapezoid(a, dt, v, d);  // fit target v(t), from rest
    const double T = (n - 1) * dt;     // tau = t / T in [0, 1] for conditioning
    const int m = degree + 1;
    double A[4][5] = {};
    for (size_t i = 0; i < n; ++i) {
        const double tau = static_cast<double>(i) * dt / T;
        double pw[4] = {1.0, tau, tau * tau, tau * tau * tau};
        for (int r = 0; r < m; ++r) {
            for (int c = 0; c < m; ++c) A[r][c] += pw[r] * pw[c];
            A[r][m] += pw[r] * v[i];
        }
    }
    for (int col = 0; col < m; ++col) {  // Gaussian elimination, partial pivoting
        int piv = col;
        for (int r = col + 1; r < m; ++r)
            if (std::fabs(A[r][col]) > std::fabs(A[piv][col])) piv = r;
        for (int c = 0; c <= m; ++c) std::swap(A[col][c], A[piv][c]);
        for (int r = col + 1; r < m; ++r) {
            const double f = A[r][col] / A[col][col];
            for (int c = col; c <= m; ++c) A[r][c] -= f * A[col][c];
        }
    }
    double coef[4] = {};
    for (int r = m - 1; r >= 0; --r) {
        double s = A[r][m];
        for (int c = r + 1; c < m; ++c) s -= A[r][c] * coef[c];
        coef[r] = s / A[r][r];
    }
    std::vector<double> out(n);
    for (size_t i = 0; i < n; ++i) {
        const double tau = static_cast<double>(i) * dt / T;
        double dp = 0.0;  // p'(t) = sum_k k c_k tau^(k-1) / T
        for (int k = 1; k < m; ++k) dp += k * coef[k] * std::pow(tau, k - 1);
        out[i] = a[i] - dp / T;
    }
    return out;
}

// 10 eq (10.2)
double linear_interp_gain(double f, double dt_r) {
    const double x = kPi * f * dt_r;
    if (x == 0.0) return 1.0;
    const double s = std::sin(x) / x;
    return s * s;
}

// 10 §2.4
double velocity_interp_error_bound(double a_i, double a_ip1, double dt_r) {
    return std::fabs(a_ip1 - a_i) * dt_r / 8.0;
}

// 10 §3 Steps 2-7
InputMotion process_input_motion(const std::vector<double>& a_rec_si, double dt_r, double dt) {
    InputMotion m;
    m.dt_r = dt_r;
    m.dt = dt;
    m.Nr = static_cast<int>(a_rec_si.size());
    m.pga_rec = peak_abs(a_rec_si);                   // Step 2
    m.Nt = analysis_steps(m.Nr, dt_r, dt);            // Step 4 (grid)
    m.a = interpolate_to_grid(a_rec_si, dt_r, dt, m.Nt);
    m.pga_grid = peak_abs(m.a);
    integrate_trapezoid(m.a, dt, m.v, m.d);           // Step 5
    m.pgv = peak_abs(m.v);
    m.pgd = peak_abs(m.d);
    m.v_end_over_pgv = m.pgv > 0.0 ? m.v.back() / m.pgv : 0.0;
    m.d_end = m.d.back();
    // Step 6 (integer R): a_{iR} = a_i exactly; v_{iR} = record trapezoid to 1e-12 PGV.
    const double R = dt_r / dt, Rr = std::round(R);
    if (std::fabs(R - Rr) <= 1e-9) {
        const long long Ri = static_cast<long long>(Rr);
        double vrec = 0.0;
        for (int i = 0; i < m.Nr && i * Ri <= m.Nt; ++i) {
            if (i > 0) vrec += dt_r / 2.0 * (a_rec_si[i - 1] + a_rec_si[i]);
            if (m.a[i * Ri] != a_rec_si[i]) throw std::logic_error("process_input_motion: a_{iR} != a_i");
            if (std::fabs(m.v[i * Ri] - vrec) > 1e-12 * m.pgv)
                throw std::logic_error("process_input_motion: v_{iR} != record trapezoid");
        }
    }
    return m;  // Step 7
}

// 10 §2.7 table (N20): the 20 expected rows, in table order.
const std::vector<ExpectedParameterRow>& case1_expected_rows() {
    static const std::vector<ExpectedParameterRow> rows = {
        {"thickness", "L1", "m"},          {"thickness", "L2", "m"},          {"thickness", "L3", "m"},
        {"thickness", "L4", "m"},          {"vs", "L1", "m/s"},               {"vs", "L2", "m/s"},
        {"vs", "L3", "m/s"},               {"vs", "L4", "m/s"},               {"vs", "BASE", "m/s"},
        {"density", "L1", "kg/m3"},        {"density", "L2", "kg/m3"},        {"density", "L3", "kg/m3"},
        {"density", "L4", "kg/m3"},        {"density", "BASE", "kg/m3"},      {"damping", "L1", "fraction"},
        {"damping", "L2", "fraction"},     {"damping", "L3", "fraction"},     {"damping", "L4", "fraction"},
        {"spectrum_damping", "all", "fraction"}, {"damping_ratios", "all", "fraction"}};
    return rows;
}

// 10 §2.7 steps 1-2: header check, rows, unexpected-row and duplicate-row checks in file order.
ParameterFile read_parameter_file(std::istream& in, const std::string& path) {
    ParameterFile pf;
    pf.path = path;
    std::string line;
    // step 1: BOM removed, header exactly parameter,layer,unit,value,source
    bool have = static_cast<bool>(std::getline(in, line));
    if (have) {
        strip_utf8_bom(line);
        if (!line.empty() && line.back() == '\r') line.pop_back();  // line ending only
    }
    if (!have || line != "parameter,layer,unit,value,source")
        throw std::runtime_error("parameters.csv: header is not parameter,layer,unit,value,source");
    // step 2
    int lineno = 1;
    while (std::getline(in, line)) {
        ++lineno;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;  // an empty line is not a row
        const std::vector<std::string> f = split_csv_line(line);
        auto field = [&](size_t k) { return k < f.size() ? f[k] : std::string(); };
        const std::string p = field(0), l = field(1);
        bool known = false;
        for (const ExpectedParameterRow& e : case1_expected_rows())
            if (p == e.parameter && l == e.layer) known = true;
        if (!known) throw std::runtime_error("parameters.csv: unexpected row " + p + " / " + l);
        if (pf.rows.count({p, l})) throw std::runtime_error("parameters.csv: duplicate row " + p + " / " + l);
        pf.rows[{p, l}] = ParameterRow{field(2), field(3), lineno};
    }
    return pf;
}

// 10 §2.7 steps 1-2, from a file
ParameterFile read_parameter_file(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open " + path);
    return read_parameter_file(in, path);
}

// 10 §2.7 step 3: missing-row and unit checks for one expected row
const ParameterRow& expected_row(const ParameterFile& f, const ExpectedParameterRow& e) {
    const std::string p = e.parameter, l = e.layer, u = e.unit;
    auto it = f.rows.find({p, l});
    if (it == f.rows.end()) throw std::runtime_error("parameters.csv: missing " + p + " / " + l);
    if (it->second.unit != u)
        throw std::runtime_error("parameters.csv: unit mismatch for " + p + " / " + l + ": '" + it->second.unit +
                                 "', expected '" + u + "'");
    return it->second;
}

namespace {
// 10 §2.7 step 4: the value parses completely as one finite number
TableValue finite_value(const ParameterRow& r, const ExpectedParameterRow& e) {
    const std::string& s = r.value;
    const char* b = s.c_str();
    char* end = nullptr;
    const double v = s.empty() || std::isspace(static_cast<unsigned char>(s[0])) ? std::nan("") : std::strtod(b, &end);
    if (end != b + s.size() || !std::isfinite(v))
        throw std::runtime_error(std::string("parameters.csv: value is not a finite number for ") + e.parameter + " / " +
                                 e.layer);
    return TableValue{v, r.line};
}
}  // namespace

// 10 §2.7 table: layer keys of the Case 1 profile
const std::vector<std::string>& case1_layer_names() {
    static const std::vector<std::string> names = {"L1", "L2", "L3", "L4"};
    return names;
}

// 10 §2.7 steps 3-5, Case 1 run: rows 1-19 (step 3 for all of them, then step 4)
BaselineInputs load_case1_inputs(const ParameterFile& f) {
    const std::vector<ExpectedParameterRow>& E = case1_expected_rows();
    std::vector<const ParameterRow*> r;
    for (size_t k = 0; k < 19; ++k) r.push_back(&expected_row(f, E[k]));  // step 3, table order
    std::vector<TableValue> v;
    for (size_t k = 0; k < 19; ++k) v.push_back(finite_value(*r[k], E[k]));  // step 4, table order
    BaselineInputs b;  // step 5
    b.path = f.path;
    for (size_t k = 0; k < 19; ++k) b.keys_read.push_back(E[k].parameter);
    for (int j = 0; j < 4; ++j) {
        BaselineLayerInput L;
        L.name = E[j].layer;
        L.H = v[j];         // rows 1-4
        L.vs = v[4 + j];    // rows 5-8
        L.rho = v[9 + j];   // rows 10-13
        L.xi = v[14 + j];   // rows 15-18
        b.layers.push_back(L);
    }
    b.vs_b = v[8];    // row 9
    b.rho_b = v[13];  // row 14
    b.xi_rs = v[18];  // row 19
    return b;
}

// 10 §2.7 steps 1-5, Case 1 run
BaselineInputs load_case1_inputs(const std::string& path) { return load_case1_inputs(read_parameter_file(path)); }

// 10 §2.7 step 3, Part B: row 20 only
const ParameterRow& partb_damping_row(const ParameterFile& f) { return expected_row(f, case1_expected_rows()[19]); }

}  // namespace seis
