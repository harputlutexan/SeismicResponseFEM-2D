// Stage 7: structured Q4 mesh of the layered column and element check.
// Source: docs/math/07_mesh_and_assembly.md, Part A (Status: APPROVED, user, 2026-12-09), equations (S7.1)-(S7.4), A2 steps 1-2.
// SI units; x horizontal, z down. All numbers from 0, x runs fastest. Invalid input and a bad element throw
// std::invalid_argument; for a bad element the message begins "element <e>:".
// Stage 8 guards G2, G3: docs/math/08_boundary_conditions.md, Part A (Status: APPROVED, user, 2026-12-10), (S8.11), A2 step 5.
#pragma once

#include <array>
#include <vector>

namespace seis2d {

// 07 eq (S7.1): one layer, listed from the surface downwards.
struct SoilLayer {
    double H;    // thickness
    double rho;  // density
    double G;    // shear modulus
    double nu;   // Poisson ratio, 0 <= nu < 0.5
};

// 07 eq (S7.1)-(S7.4): mesh settings.
struct MeshSettings {
    double f_max;  // highest frequency of interest, > 0
    int n_lambda;  // elements per wavelength, >= 1
    int s;         // refinement factor, >= 1
    double b;      // total width, > 0
    int nx0;       // base column count, >= 1
    double a_max;  // aspect limit, >= 1
};

struct Mesh {
    std::vector<double> x, z;                  // node coordinates, 07 eq (S7.3)
    std::vector<std::array<int, 4>> elements;  // connectivity in the order (S3.1), 07 eq (S7.3)
    std::vector<int> element_layer;            // element -> layer
    std::vector<SoilLayer> layers;
    int nx = 0;          // element columns
    int nz = 0;          // element rows N_z
    double a_max = 0.0;  // aspect limit of (S7.4)
};

// 07 eq (S7.1)-(S7.3), A2 step 1; 08 eq (S8.11): throws before any allocation if the node count exceeds 10^7.
Mesh build_mesh(const std::vector<SoilLayer>& layers, const MeshSettings& settings);

// 07 eq (S7.4), A2 step 2: det J at the corners (nodes 1 to 4). No checks.
std::array<double, 4> q4_corner_detJ(const std::array<double, 4>& xn, const std::array<double, 4>& zn);

// 07 eq (S7.3): nodal coordinates of element e. No checks.
void element_coords(const Mesh& mesh, int e, std::array<double, 4>& xn, std::array<double, 4>& zn);

// 07 eq (S7.4), A2 step 2: for e ascending, finite coordinates, then (S7.4); the first failure throws.
// 08 A2 step 5 (G3), for the connectivity of (S8.2): first the lengths of x, z and element_layer; per element the node
// and layer indices ("element <e>:"); after the element loop every node must be used ("node <n>:").
void check_mesh(const Mesh& mesh);

}  // namespace seis2d
