// Copied unchanged from the 1D project (read-only source), 2026-12-05.
// Source: code/src/analytic.cpp
// Source sha256: 793695289bffce0b5e9cbc1965bd568b30f7cc20cf8fd812add4991616f8a525
// Only this header comment was added; the content below is the original.
#include "analytic.hpp"

#include <cmath>
#include <stdexcept>

namespace seis {

namespace {
const double kPi = 3.14159265358979323846;
}

// 01 §6 rigid_base_frequency, eq (1.5)
double rigid_base_frequency(int n, double Vs, double H) {
    // 01 §6 rigid_base_frequency, Step 1: input checks.
    if (n < 1 || !(Vs > 0.0) || !(H > 0.0))
        throw std::invalid_argument("rigid_base_frequency: need n>=1, Vs>0, H>0");
    // Step 2, eq. (1.5).
    return (2.0 * n - 1.0) * Vs / (4.0 * H);
}

// 01 eq (1.5): phi_n(z)
double rigid_base_mode_shape(int n, double z, double H) {
    if (n < 1 || !(H > 0.0))
        throw std::invalid_argument("rigid_base_mode_shape: need n>=1, H>0");
    return std::cos((2.0 * n - 1.0) * kPi * z / (2.0 * H));  // eq. (1.5)
}

// 01 eq (1.6)
double impedance_ratio(double rho, double Vs, double rho_b, double Vb) {
    return (rho * Vs) / (rho_b * Vb);  // eq. (1.6)
}

// 01 §6 one_layer_amplification, eq (1.7)
double one_layer_amplification(double f, double rho, double Vs, double H,
                               double rho_b, double Vb) {
    // 01 §6 one_layer_amplification, Step 1: all inputs > 0 except f >= 0.
    if (!(f >= 0.0) || !(rho > 0.0) || !(Vs > 0.0) || !(H > 0.0) ||
        !(rho_b > 0.0) || !(Vb > 0.0))
        throw std::invalid_argument("one_layer_amplification: invalid input");
    const double az = impedance_ratio(rho, Vs, rho_b, Vb);  // Step 2
    const double x = 2.0 * kPi * f * H / Vs;                // Step 3
    const double c = std::cos(x), s = std::sin(x);          // Step 4
    return 1.0 / std::sqrt(c * c + az * az * s * s);        // Step 5, eq. (1.7)
}

// 01 §5 / §6 quasi_static_offset
double quasi_static_offset(double rho, double a, double H, double G) {
    return -rho * a * H * H / (2.0 * G);  // 01 §5
}

// 01 §5: tau(H) = rho a H
double quasi_static_base_traction(double rho, double a, double H) {
    return rho * a * H;  // 01 §5
}

}  // namespace seis
