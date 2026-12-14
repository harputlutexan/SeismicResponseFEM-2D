// Shared input validation (review S01-S05, findings M1 and D1; user decision 2026-12-08).
// One rule per kind: positive parameters must be finite and > 0; nu must be finite with 0 <= nu < 0.5
// (01 A3 step 1). Violations throw std::invalid_argument; NaN and +-inf are rejected.
#pragma once

#include <cmath>
#include <stdexcept>

namespace seis2d {

inline void check_finite_pos(double v, const char* what) {
    if (!(std::isfinite(v) && v > 0.0)) throw std::invalid_argument(what);
}

inline void check_finite(double v, const char* what) {
    if (!std::isfinite(v)) throw std::invalid_argument(what);
}

// 06 A2 step 2: kappa/G = 1/(1-2 nu) >= 1 (nu >= 0), finite.
inline void check_kappa_over_G(double r) {
    if (!(std::isfinite(r) && r >= 1.0)) throw std::invalid_argument("kappa/G must be finite and >= 1");
}

inline void check_nu(double nu) {
    if (!(std::isfinite(nu) && nu >= 0.0 && nu < 0.5)) throw std::invalid_argument("nu must satisfy 0 <= nu < 0.5");
}

}  // namespace seis2d
