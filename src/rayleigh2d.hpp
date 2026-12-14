// Stage 9: adapter from the 2D layer type to the copied 1D Rayleigh functions (rayleigh.hpp).
// Source: docs/math/09_rayleigh_damping.md, Part A (Status: APPROVED, user, 2026-12-10), equations (S9.1), (S9.2), A2 step 3.
// The element damping matrix and its assembly (S9.4), (S9.5) are assemble_rayleigh in assembly.hpp.
// SI units; xi is an input (no default). Invalid input throws std::invalid_argument.
#pragma once

#include <vector>

#include "mesh.hpp"
#include "rayleigh.hpp"

namespace seis2d {

// 09 eq (S9.1), (S9.2): one anchor pair for all layers, one (alpha_j, beta_j) per layer.
struct RayleighLayers {
    seis::Anchors anchors;                // f_A, f_B of (S9.1)
    std::vector<seis::RayleighCoef> coef;  // coef[j] of layer j, (S9.2)
};

// 09 eq (S9.1), (S9.2), A2 step 3: Vs_j = sqrt(G_j / rho_j); throws unless xi has one entry per layer (the values of
// H, Vs, f_max and xi are checked by the copied functions); 10 A2 step 5 (R2): throws unless every G_j and rho_j is
// finite and > 0.
RayleighLayers rayleigh_layers(const std::vector<SoilLayer>& layers, const std::vector<double>& xi, double f_max);

}  // namespace seis2d
