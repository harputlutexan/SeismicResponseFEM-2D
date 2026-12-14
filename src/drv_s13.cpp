// Driver of stage 13: writes the run folders of s_01, s_02, b_01 and b_04.
// Source: docs/math/13_system_verification.md, Part A (Status: APPROVED, user, 2026-12-11), A2 step 5 and A4 (output files).
// Usage (project root): drv_s13 <run>, run = s_01_tied_vs_1d | s_02_tied_run4 | b_01_pwave | b_04_viscous_boundary.
// CONFIDENTIAL: names the project record and client files; the outputs of s_01 and s_02 are client-derived. No record or
// site value is written here: the inputs come from input/parameters.csv. Output: csv with a header line, %.17g, and
// run_info.txt (sha256 of input/parameters.csv); no md in output/<run>/ (the spectra table goes to output/build/).
// Order of work (A2 step 5): limits locked, c_13 green, read-only driver review, then the runs. This driver judges no
// limit: the tests do. Fail-loud: any error stops the run before a file of that run is written.
#include <cmath>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "response_spectrum.hpp"
#include "runs13.hpp"
#include "sha256.hpp"

using namespace runs13;

namespace {

constexpr const char* kRecordFile = "input/client/HEC000_RSN1787_acceleration.csv";  // project record (outcrop motion)
constexpr const char* kBaselineHistoryFile = "input/client/baseline_history.csv";
constexpr const char* kRun4HistoryFile = "input/client/eql_iter04_history.csv";

std::string g17(double v) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.17g", v);
    return buf;
}

// One csv file, written whole.
class Csv {
public:
    explicit Csv(const std::string& path) : path_(path), out_(path) {
        if (!out_) throw std::runtime_error("cannot open " + path);
    }
    void line(const std::string& s) { out_ << s << "\n"; }
    void close() {
        out_.close();
        if (!out_) throw std::runtime_error("cannot write " + path_);
    }

private:
    std::string path_;
    std::ofstream out_;
};

// run_info.txt: sha256 of input/parameters.csv, as read by this run.
void write_run_info(const std::string& dir, const std::string& run) {
    Csv f(dir + "/run_info.txt");
    char date[64];
    const std::time_t t = std::time(nullptr);
    std::strftime(date, sizeof date, "%Y-%m-%d %H:%M:%S %Z", std::localtime(&t));
    f.line("program: drv_s13");
    f.line("run: " + run);
    f.line("date: " + std::string(date));
    f.line(std::string("parameters_file: ") + kParametersPath);
    f.line("parameters_sha256: " + runinfo::sha256_file(kParametersPath));
    f.close();
}

std::string prepare(const std::string& run) {
    const std::string dir = "output/" + run;
    std::filesystem::create_directories(dir);
    std::filesystem::create_directories("output/build");
    return dir;
}

// s_01, s_02 (A4).
void run_site_case(const std::string& run, bool run4) {
    const Parameters p = read_parameters(kParametersPath);
    const SiteResult r = run_site(site_model(p, run4), load_record(kRecordFile));
    const std::vector<double> a1d = read_history_reference(run4 ? kRun4HistoryFile : kBaselineHistoryFile, r.dt, r.Nt);
    const std::vector<double> S1d = read_spectrum_reference(run4 ? kRun4Spectrum : kBaselineSpectrum, r.f);
    const std::vector<double> g1d = read_layer_reference(run4 ? kRun4Layers : kBaselineLayers, r.gamma_layer.size());
    const double ra = metric_ra(r.a_s, a1d), rS = metric_rS(r.S, S1d), rg = metric_rgamma(r.gamma_layer, g1d);

    const std::string dir = prepare(run);
    {
        Csv f(dir + "/history_compare.csv");
        f.line("t_s,a2d_mps2,a1d_mps2");
        for (std::size_t n = 0; n < r.a_s.size(); ++n)
            f.line(g17(static_cast<double>(n) * r.dt) + "," + g17(r.a_s[n]) + "," + g17(a1d[n]));
        f.close();
    }
    {
        Csv f(dir + "/spectrum_compare.csv");
        f.line("f_Hz,S2d_g,S1d_g");
        for (std::size_t k = 0; k < r.f.size(); ++k) f.line(g17(r.f[k]) + "," + g17(r.S[k]) + "," + g17(S1d[k]));
        f.close();
    }
    {
        Csv f(dir + "/layers_compare.csv");
        f.line("layer,gamma2d,gamma1d");
        for (std::size_t j = 0; j < g1d.size(); ++j)
            f.line("L" + std::to_string(j + 1) + "," + g17(r.gamma_layer[j]) + "," + g17(g1d[j]));
        f.close();
    }
    const SpectraPaths sp = spectra_paths(run);  // R5
    seis::write_spectra(r.spectra, sp.spectra_csv, sp.table_md);
    {
        Csv f(dir + "/metrics.csv");
        f.line("quantity,value");
        f.line("r_a," + g17(ra));
        f.line("r_S," + g17(rS));
        f.line("r_gamma," + g17(rg));
        f.close();
    }
    write_run_info(dir, run);
    std::printf("%s: files written to %s (r_a %.3e, r_S %.3e, r_gamma %.3e)\n", run.c_str(), dir.c_str(), ra, rS, rg);
}

// b_01 (A4).
void run_b01() {
    const PulseRun r1 = run_pulse(kPMatched, 1), r2 = run_pulse(kPMatched, 2), r4 = run_pulse(kPMatched, 4);
    const double e1 = delay_error(r1), e2 = delay_error(r2), e4 = delay_error(r4);
    const double p0 = observed_rate(e1, e2), p1 = observed_rate(e2, e4);
    const double q1 = amplitude_ratio(r1) - 1.0;

    const std::string run = "b_01_pwave";
    const std::string dir = prepare(run);
    {
        Csv f(dir + "/delay_convergence.csv");
        f.line("s,h_m,dt_s,e_s,p_k");
        const PulseRun* rr[3] = {&r1, &r2, &r4};
        const double e[3] = {e1, e2, e4};
        const std::string pk[3] = {g17(p0), g17(p1), ""};  // p_k empty at s = 4
        for (int i = 0; i < 3; ++i)
            f.line(std::to_string(rr[i]->s) + "," + g17(rr[i]->h) + "," + g17(rr[i]->dt) + "," + g17(e[i]) + "," + pk[i]);
        f.close();
    }
    {
        Csv f(dir + "/pulse_s1.csv");
        f.line("t_s,vout_mps,u0dot_mps");
        for (std::size_t n = 0; n < r1.t.size(); ++n) f.line(g17(r1.t[n]) + "," + g17(r1.vout[n]) + "," + g17(r1.u0dot[n]));
        f.close();
    }
    {
        Csv f(dir + "/metrics.csv");
        f.line("quantity,value");
        f.line("e_1," + g17(e1));
        f.line("e_2," + g17(e2));
        f.line("e_4," + g17(e4));
        f.line("p_0," + g17(p0));
        f.line("p_1," + g17(p1));
        f.line("q_minus_1," + g17(q1));
        f.line("T_s," + g17(r1.T));
        f.close();
    }
    write_run_info(dir, run);
    std::printf("%s: files written to %s\n", run.c_str(), dir.c_str());
}

// b_04 (A4).
void run_b04() {
    const PulseRun rS = run_pulse(kSMatched, 1), rP = run_pulse(kPMatched, 1), r3 = run_pulse(kS3rho, 1);
    const Reflection fS = reflection(rS, 1.0), fP = reflection(rP, 1.0), f3 = reflection(r3, 3.0);
    if (rS.t.size() != rP.t.size() || rS.t.size() != r3.t.size()) throw std::runtime_error("b_04: histories differ in length");

    const std::string run = "b_04_viscous_boundary";
    const std::string dir = prepare(run);
    {
        Csv f(dir + "/reflection.csv");
        f.line("case,Gamma,Rb,rel");
        const char* names[3] = {"S_matched", "P_matched", "S_3rho"};
        const Reflection* ref[3] = {&fS, &fP, &f3};
        for (int i = 0; i < 3; ++i)
            f.line(std::string(names[i]) + "," + g17(ref[i]->Gamma) + "," + (ref[i]->matched ? "0" : g17(ref[i]->Rb)) + "," +
                   (ref[i]->matched ? "NA" : g17(ref[i]->rel)));
        f.close();
    }
    {
        Csv f(dir + "/pulses.csv");
        f.line("t_s,vout_mps,u0dot_S_matched,u0dot_P_matched,u0dot_S_3rho");
        for (std::size_t n = 0; n < rS.t.size(); ++n)
            f.line(g17(rS.t[n]) + "," + g17(rS.vout[n]) + "," + g17(rS.u0dot[n]) + "," + g17(rP.u0dot[n]) + "," +
                   g17(r3.u0dot[n]));
        f.close();
    }
    {
        Csv f(dir + "/metrics.csv");
        f.line("quantity,value");
        f.line("Gamma_S," + g17(fS.Gamma));
        f.line("Gamma_P," + g17(fP.Gamma));
        f.line("rel_S3rho," + g17(f3.rel));
        f.close();
    }
    write_run_info(dir, run);
    std::printf("%s: files written to %s\n", run.c_str(), dir.c_str());
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::fprintf(stderr, "usage: drv_s13 <s_01_tied_vs_1d | s_02_tied_run4 | b_01_pwave | b_04_viscous_boundary>\n");
        return 2;
    }
    const std::string run = argv[1];
    try {
        if (run == "s_01_tied_vs_1d")
            run_site_case(run, false);
        else if (run == "s_02_tied_run4")
            run_site_case(run, true);
        else if (run == "b_01_pwave")
            run_b01();
        else if (run == "b_04_viscous_boundary")
            run_b04();
        else {
            std::fprintf(stderr, "drv_s13: unknown run '%s'\n", run.c_str());
            return 2;
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "drv_s13: %s\n", e.what());
        return 1;
    }
    return 0;
}
