// Copied unchanged from the 1D project (read-only source), 2026-12-05.
// Source: code/src/response_spectrum.cpp
// Source sha256: 057626a8ef8c0b97ea235b3bd143f910c8121320978617108ccbecc616a166ba
// Only this header comment was added; the content below is the original.
// 13 Response spectrum (docs/math/13_response_spectrum.md).
#include "response_spectrum.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>

#include "input_motion.hpp"

namespace seis {

namespace {
constexpr double kPi = 3.14159265358979323846;

void validate_input(const std::vector<double>& a, double dt) {
    if (!(dt > 0.0) || !std::isfinite(dt)) throw std::invalid_argument("response spectrum: dt must be > 0 and finite");
    if (a.size() < 2) throw std::invalid_argument("response spectrum: need at least two samples");
    for (double x : a)
        if (!std::isfinite(x)) throw std::invalid_argument("response spectrum: non-finite input");
}

std::string num(double x) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.15g", x);
    return buf;
}
}  // namespace

double substep_theta() { return std::acos(1.0 - 1e-3); }

int substeps(double f, double dt) {
    const double m = std::ceil(kPi * f * dt / substep_theta());  // (13.7)
    return std::max(1, static_cast<int>(m));
}

SdofCoefficients sdof_coefficients(double f, double xi, double dt, int m) {
    if (!(f > 0.0) || !std::isfinite(f)) throw std::invalid_argument("sdof: f must be > 0 and finite");
    if (!(xi >= 0.0) || !(xi < 1.0)) throw std::invalid_argument("sdof: need 0 <= xi < 1");
    if (!(dt > 0.0) || !std::isfinite(dt)) throw std::invalid_argument("sdof: dt must be > 0 and finite");
    if (m < 0) throw std::invalid_argument("sdof: m must be >= 0");
    SdofCoefficients c{};
    c.f = f;
    c.xi = xi;
    c.omega = 2.0 * kPi * f;
    c.omega_d = c.omega * std::sqrt(1.0 - xi * xi);
    c.m = (m == 0) ? substeps(f, dt) : m;
    c.h = dt / c.m;
    // (13.5)
    const double E = std::exp(-xi * c.omega * c.h);
    const double C = std::cos(c.omega_d * c.h), S = std::sin(c.omega_d * c.h);
    const double r = xi * c.omega / c.omega_d;
    c.A11 = E * (C + r * S);
    c.A12 = E * S / c.omega_d;
    c.A21 = -E * c.omega * c.omega * S / c.omega_d;
    c.A22 = E * (C - r * S);
    c.inv_w2 = 1.0 / (c.omega * c.omega);
    c.two_xi_w3 = 2.0 * xi / (c.omega * c.omega * c.omega);
    return c;
}

SdofResult sdof_response(const std::vector<double>& a, double dt, double f, double xi, int m,
                         std::vector<double>* x_grid, std::vector<double>* xd_grid) {
    validate_input(a, dt);
    const SdofCoefficients c = sdof_coefficients(f, xi, dt, m);
    const int Nt = static_cast<int>(a.size()) - 1;
    if (x_grid) x_grid->assign(static_cast<size_t>(Nt + 1), 0.0);
    if (xd_grid) xd_grid->assign(static_cast<size_t>(Nt + 1), 0.0);
    const double w = c.omega, w2 = w * w, two_xi_w = 2.0 * xi * w, h = c.h, inv_m = 1.0 / c.m;
    // Step 4.
    double x = 0.0, xd = 0.0, xmax = 0.0, tmax = 0.0, sabs = 0.0;
    // Step 5.
    for (int n = 0; n < Nt; ++n) {
        const double an = a[n], da = a[n + 1] - a[n];
        for (int j = 1; j <= c.m; ++j) {
            const double am = an + (j - 1) * inv_m * da;
            const double ap = an + j * inv_m * da;
            const double adot = (ap - am) / h;
            const double Q = -adot * c.inv_w2;                     // (13.4)
            const double P = -am * c.inv_w2 + c.two_xi_w3 * adot;  // (13.4)
            const double y = x - P, yd = xd - Q;
            x = c.A11 * y + c.A12 * yd + P + Q * h;  // (13.6)
            xd = c.A21 * y + c.A22 * yd + Q;
            const double ax = std::fabs(x);
            if (ax > xmax) {
                xmax = ax;
                tmax = n * dt + j * h;
            }
            sabs = std::max(sabs, std::fabs(two_xi_w * xd + w2 * x));
        }
        if (x_grid) (*x_grid)[n + 1] = x;
        if (xd_grid) (*xd_grid)[n + 1] = xd;
    }
    // Step 6.
    SdofResult r{};
    r.Sd = xmax;
    r.PSA = w2 * xmax;
    r.Sa_abs = sabs;
    r.t_max = tmax;
    r.x_end = x;
    r.xd_end = xd;
    const double q = (xd + xi * w * x) / c.omega_d;
    r.A_end = std::sqrt(x * x + q * q);  // (13.8)
    r.end_flag = r.A_end > r.Sd;
    r.m = c.m;
    return r;
}

std::vector<double> spectrum_grid(int ppd) {
    if (ppd < 1) throw std::invalid_argument("spectrum_grid: ppd >= 1");
    std::vector<double> f(static_cast<size_t>(3 * ppd + 1));
    const double literal[4] = {0.1, 1.0, 10.0, 100.0};
    for (int k = 0; k <= 3 * ppd; ++k)
        f[k] = (k % ppd == 0) ? literal[k / ppd] : std::pow(10.0, -1.0 + static_cast<double>(k) / ppd);  // (13.9)
    return f;
}

std::vector<double> check_frequencies() { return {1.0, 2.0, 3.0, 5.0, 8.0, 10.0, 15.0, 20.0}; }
std::vector<double> extra_check_frequencies() { return {2.0, 3.0, 5.0, 8.0, 15.0, 20.0}; }

double parabolic_delta(double ym, double y0, double yp) {
    const double den = ym - 2.0 * y0 + yp;
    return (den == 0.0) ? 0.0 : 0.5 * (ym - yp) / den;  // (13.10)
}

Peak refine_peak(const std::vector<double>& f, const std::vector<double>& y, int ka, int kb, double dlnf,
                 const std::vector<bool>& y_defined) {
    if (ka < 0 || kb < ka || kb >= static_cast<int>(y.size()) || f.size() < y.size())
        throw std::invalid_argument("refine_peak: bad band");
    Peak p{false, -1, 0.0, 0.0, 0.0, false};
    int ks = ka;
    for (int k = ka; k <= kb; ++k) {
        if (!y_defined.empty() && !y_defined[k]) return p;  // undefined value in the band
        if (y[k] > y[ks]) ks = k;                             // first index of the maximum
    }
    if (!(y[ks] > 0.0)) return p;  // zero spectrum: undefined (13-k)
    p.defined = true;
    p.k = ks;
    p.value = y[ks];
    if (ks == ka || ks == kb) {
        p.f_peak = f[ks];
        p.at_edge = true;
        return p;
    }
    p.delta = parabolic_delta(y[ks - 1], y[ks], y[ks + 1]);  // (13.10)
    p.f_peak = f[ks] * std::exp(p.delta * dlnf);
    return p;
}

std::vector<Peak> secondary_peaks(const std::vector<double>& f, const std::vector<double>& y, double dlnf,
                                  int window) {
    std::vector<Peak> out;
    const int n = static_cast<int>(y.size());
    if (n == 0) return out;
    const double ymax = *std::max_element(y.begin(), y.end());
    if (!(ymax > 0.0)) return out;
    for (int k = 0; k < n; ++k) {
        if (y[k] < 0.5 * ymax) continue;
        const int lo = std::max(0, k - window), hi = std::min(n - 1, k + window);
        bool largest = true;
        for (int j = lo; j <= hi && largest; ++j)
            if (y[j] > y[k] || (y[j] == y[k] && j < k)) largest = false;  // first occurrence wins ties
        if (!largest) continue;
        // Refine with (13.10) on the three points around k; at the grid ends: edge flag.
        out.push_back(refine_peak(f, y, std::max(0, k - 1), std::min(n - 1, k + 1), dlnf));
        if (k == 0 || k == n - 1) out.back().at_edge = true;
        if (out.back().k != k) {  // keep the local maximum's own index
            out.back().k = k;
            out.back().value = y[k];
        }
    }
    std::stable_sort(out.begin(), out.end(), [](const Peak& a, const Peak& b) { return a.value > b.value; });
    return out;
}

// 13 §0 (N19): a ZPA ratio is "undefined" if its PGA is 0 or not finite.
ZpaRatio zpa_ratio(double zpa100, double pga) {
    if (pga == 0.0 || !std::isfinite(pga)) return ZpaRatio{false, 0.0};
    return ZpaRatio{true, zpa100 / pga};
}

SpectraResult compute_spectra(const std::vector<double>& a_s, const std::vector<double>& a_o, double dt, double xi,
                              double pga_s, double pga_grid, double pga_rec, int ppd) {
    // Step 1.
    if (!(xi >= 0.0) || !(xi < 1.0)) throw std::invalid_argument("compute_spectra: need 0 <= xi < 1");
    validate_input(a_s, dt);
    validate_input(a_o, dt);
    if (a_s.size() != a_o.size()) throw std::invalid_argument("compute_spectra: histories on different grids");
    SpectraResult r{};
    r.xi = xi;
    r.dt = dt;
    r.ppd = ppd;
    r.dlnf = std::log(10.0) / ppd;
    r.pga_s = pga_s;
    r.pga_grid = pga_grid;
    r.pga_rec = pga_rec;
    // Step 2.
    r.f = spectrum_grid(ppd);
    r.n_grid = static_cast<int>(r.f.size());
    for (double fe : extra_check_frequencies()) r.f.push_back(fe);
    // Steps 3-6.
    for (double fk : r.f) {
        r.surf.push_back(sdof_response(a_s, dt, fk, xi));
        r.outc.push_back(sdof_response(a_o, dt, fk, xi));
    }
    // Step 7.
    std::vector<double> psa_s(r.n_grid), psa_o(r.n_grid);
    r.rrs.assign(r.n_grid, 0.0);
    r.rrs_defined.assign(r.n_grid, false);
    for (int k = 0; k < r.n_grid; ++k) {
        psa_s[k] = r.surf[k].PSA;
        psa_o[k] = r.outc[k].PSA;
        if (psa_o[k] != 0.0) {
            r.rrs[k] = psa_s[k] / psa_o[k];
            r.rrs_defined[k] = true;
        }
    }
    // Step 8.
    r.peak_s = refine_peak(r.f, psa_s, 0, r.n_grid - 1, r.dlnf);
    r.peak_o = refine_peak(r.f, psa_o, 0, r.n_grid - 1, r.dlnf);
    r.peak_rrs = refine_peak(r.f, r.rrs, ppd, 2 * ppd, r.dlnf, r.rrs_defined);  // 1..10 Hz
    std::vector<double> fg(r.f.begin(), r.f.begin() + r.n_grid);
    r.secondary_s = secondary_peaks(fg, psa_s, r.dlnf, ppd / 10);
    // Step 9.
    r.zpa100_s = psa_s[3 * ppd];
    r.zpa100_o = psa_o[3 * ppd];
    const ZpaRatio zs = zpa_ratio(r.zpa100_s, pga_s), zo = zpa_ratio(r.zpa100_o, pga_grid);  // 13 §0 rule (N19)
    r.zpa_s_ratio_defined = zs.defined;
    r.zpa_o_ratio_defined = zo.defined;
    r.zpa_s_ratio = zs.value;
    r.zpa_o_ratio = zo.value;
    for (double fc : check_frequencies()) {
        size_t i = 0;
        while (i < r.f.size() && r.f[i] != fc) ++i;
        if (i == r.f.size()) throw std::logic_error("compute_spectra: check frequency not computed");
        r.check_f.push_back(fc);
        r.check_psa_s.push_back(r.surf[i].PSA);
        r.check_psa_o.push_back(r.outc[i].PSA);
    }
    return r;
}

void write_spectra(const SpectraResult& r, const std::string& spectra_path, const std::string& table_path) {
    std::ofstream f(spectra_path);
    if (!f) throw std::runtime_error("cannot open " + spectra_path);
    f << "# spectrum type: pseudo-acceleration PSA = omega^2 Sd; xi_rs = " << num(r.xi)
      << "; grid f_k = 10^(-1+k/" << r.ppd << "), k = 0.." << r.n_grid - 1
      << ", decade points exact; last rows: extra check frequencies (not on the grid)\n";
    f << "f_Hz,T_s,m,on_grid,Sd_s_m,PSA_s_mps2,PSA_s_g,Sa_abs_s_mps2,end_flag_s,Sd_o_m,PSA_o_mps2,PSA_o_g,Sa_abs_o_mps2,"
         "end_flag_o,RRS\n";
    for (size_t k = 0; k < r.f.size(); ++k) {
        const SdofResult& s = r.surf[k];
        const SdofResult& o = r.outc[k];
        const bool grid = static_cast<int>(k) < r.n_grid;
        std::string rrs = "";
        if (grid) rrs = r.rrs_defined[k] ? num(r.rrs[k]) : "undefined";
        f << num(r.f[k]) << "," << num(1.0 / r.f[k]) << "," << s.m << "," << (grid ? 1 : 0) << "," << num(s.Sd) << ","
          << num(s.PSA) << "," << num(s.PSA / kG0) << "," << num(s.Sa_abs) << "," << (s.end_flag ? 1 : 0) << ","
          << num(o.Sd) << "," << num(o.PSA) << "," << num(o.PSA / kG0) << "," << num(o.Sa_abs) << ","
          << (o.end_flag ? 1 : 0) << "," << rrs << "\n";
    }
    std::ofstream t(table_path);
    if (!t) throw std::runtime_error("cannot open " + table_path);
    auto peak = [&](const char* name, const Peak& p) {
        t << "| " << name << " | ";
        if (!p.defined)
            t << "undefined | | |\n";
        else
            t << num(p.f_peak) << " | " << num(p.value) << " | " << (p.at_edge ? "at band edge" : "") << " |\n";
    };
    t << "# Response spectrum comparison quantities (13 §3.3)\n\n";
    t << "Spectrum type: pseudo-acceleration (PSA); xi_rs = " << num(r.xi) << "; grid " << r.ppd
      << " points per decade, 0.1-100 Hz.\n\n";
    t << "| Quantity | f_peak (Hz) | value | flag |\n|---|---|---|---|\n";
    peak("Surface PSA peak (full grid)", r.peak_s);
    peak("Outcrop PSA peak (full grid)", r.peak_o);
    peak("RRS peak (1-10 Hz)", r.peak_rrs);
    t << "\nPSA values at the check frequencies (exact oscillators):\n\n| f (Hz) | PSA_s (m/s^2) | PSA_s (g) | PSA_o "
         "(m/s^2) |\n|---|---|---|---|\n";
    for (size_t i = 0; i < r.check_f.size(); ++i)
        t << "| " << num(r.check_f[i]) << " | " << num(r.check_psa_s[i]) << " | " << num(r.check_psa_s[i] / kG0)
          << " | " << num(r.check_psa_o[i]) << " |\n";
    t << "\nZPA approximation (PSA at 100 Hz):\n\n";
    t << "- ZPA_100,s = " << num(r.zpa100_s) << " m/s^2; ZPA_100,s / PGA_s = "
      << (r.zpa_s_ratio_defined ? num(r.zpa_s_ratio) : "undefined") << " (PGA_s = " << num(r.pga_s) << ")\n";
    t << "- ZPA_100,o = " << num(r.zpa100_o) << " m/s^2; ZPA_100,o / PGA_grid = "
      << (r.zpa_o_ratio_defined ? num(r.zpa_o_ratio) : "undefined") << " (PGA_grid = " << num(r.pga_grid)
      << ", PGA_rec = " << num(r.pga_rec) << ")\n";
    t << "\nSecondary surface peaks (>= 0.5 max, largest within +-0.1 decade):\n\n| f_peak (Hz) | PSA_s | flag "
         "|\n|---|---|---|\n";
    for (const Peak& p : r.secondary_s)
        t << "| " << num(p.f_peak) << " | " << num(p.value) << " | " << (p.at_edge ? "at band edge" : "") << " |\n";
    t << "\nEnd-of-record flags (A_end > S_d), surface: ";
    int ns = 0, no = 0;
    for (size_t k = 0; k < r.f.size(); ++k)
        if (r.surf[k].end_flag) {
            t << (ns++ ? ", " : "") << num(r.f[k]);
        }
    t << (ns ? "" : "none") << "\n\nEnd-of-record flags, outcrop: ";
    for (size_t k = 0; k < r.f.size(); ++k)
        if (r.outc[k].end_flag) {
            t << (no++ ? ", " : "") << num(r.f[k]);
        }
    t << (no ? "" : "none") << "\n";
}

}  // namespace seis
