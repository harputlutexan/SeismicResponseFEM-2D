// Stage 9: implementation of rayleigh2d.hpp.
// Source: docs/math/09_rayleigh_damping.md, Part A (Status: APPROVED, user, 2026-12-10).
#include "rayleigh2d.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "validate.hpp"

namespace seis2d {

// 09 eq (S9.1), (S9.2), A2 step 3.
RayleighLayers rayleigh_layers(const std::vector<SoilLayer>& layers, const std::vector<double>& xi, double f_max) {
    if (xi.size() != layers.size()) throw std::invalid_argument("rayleigh_layers: xi must have one entry per layer");
    std::vector<seis::Layer> L1;
    L1.reserve(layers.size());
    for (const SoilLayer& L : layers) {
        // 10 A2 step 5 (R2): G_j and rho_j separately, so that two negative values do not give a real Vs_j.
        check_finite_pos(L.G, "rayleigh_layers: G must be finite and > 0");
        check_finite_pos(L.rho, "rayleigh_layers: rho must be finite and > 0");
        L1.push_back(seis::Layer{L.H, L.rho, std::sqrt(L.G / L.rho)});  // (S9.1) Vs_j
    }
    RayleighLayers r{seis::rayleigh_anchors(L1, f_max), {}};                                          // (S9.1)
    r.coef.reserve(xi.size());
    for (std::size_t j = 0; j < xi.size(); ++j)
        r.coef.push_back(seis::rayleigh_coefficients(xi[j], r.anchors.fA, r.anchors.fB));  // (S9.2)
    return r;
}

}  // namespace seis2d
