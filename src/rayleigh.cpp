// Stage 9: implementation of rayleigh.hpp, copied from the 1D project (read-only source), 2026-12-10.
// Source: docs/math/09_rayleigh_damping.md, Part A (Status: APPROVED, user, 2026-12-10), A2 step 1, (S9.1)-(S9.3).
// 1D source, copied verbatim: code/src/damping.cpp lines 9-57
//   sha256 c95a44d1350ab97b9e398c0e36c683755d8df58bfc753a482fde280bb897953c
// Only this header comment, the includes and the namespace lines were added.
#include "rayleigh.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace seis {

namespace {
const double kPi = 3.14159265358979323846;
}

// 07 §3 option (c)
double travel_time_f0(const std::vector<Layer>& layers) {
    if (layers.empty()) throw std::invalid_argument("travel_time_f0: no layers");
    double tt = 0.0;
    for (const Layer& L : layers) {
        if (!(L.H > 0.0) || !(L.Vs > 0.0) || !std::isfinite(L.H) || !std::isfinite(L.Vs))
            throw std::invalid_argument("travel_time_f0: need finite H>0, Vs>0");
        tt += L.H / L.Vs;
    }
    return 1.0 / (4.0 * tt);
}

// 07 §3 guard, §5 Step 2
void validate_anchors(double fA, double fB, double fmax) {
    if (!std::isfinite(fA) || !std::isfinite(fB) || !std::isfinite(fmax) || !(fA > 0.0) || !(fA <= fB) ||
        !(fB <= fmax) || !(fA < fmax))
        throw std::invalid_argument("rayleigh anchors: need 0 < fA <= fB <= fmax and fA < fmax");
}

// 07 §3 / §5 Step 1
Anchors rayleigh_anchors(const std::vector<Layer>& layers, double fmax) {
    const double f0 = travel_time_f0(layers);
    const Anchors a{f0, std::min(5.0 * f0, fmax)};
    validate_anchors(a.fA, a.fB, fmax);
    return a;
}

// 07 eq (7.3)
RayleighCoef rayleigh_coefficients(double xi, double fA, double fB) {
    if (!std::isfinite(xi) || !(xi >= 0.0) || !std::isfinite(fA) || !std::isfinite(fB) || !(fA > 0.0) ||
        !(fA <= fB))
        throw std::invalid_argument("rayleigh_coefficients: need xi >= 0, 0 < fA <= fB");
    return RayleighCoef{4.0 * kPi * xi * fA * fB / (fA + fB), xi / (kPi * (fA + fB))};
}

// 07 eq (7.2)
double rayleigh_xi(const RayleighCoef& c, double f) {
    const double w = 2.0 * kPi * f;
    return c.alpha / (2.0 * w) + c.beta * w / 2.0;
}

// 07 eq (7.4)
double rayleigh_xi_normalized(double f, double fA, double fB) {
    return (fA * fB / f + f) / (fA + fB);
}

}  // namespace seis
