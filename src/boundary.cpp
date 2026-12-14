// Stage 8: implementation of boundary.hpp.
// Source: docs/math/08_boundary_conditions.md, Part A (Status: APPROVED, user, 2026-12-10).
#include "boundary.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

#include "validate.hpp"
#include "wave_params.hpp"

namespace seis2d {

namespace {

// 08 eq (S8.1), A2 step 1: nx, N_z >= 1 and node count = (nx + 1)(N_z + 1) (product in double, no int overflow).
void check_structured(const Mesh& mesh) {
    if (mesh.nx < 1 || mesh.nz < 1) throw std::invalid_argument("boundary: nx and nz must be >= 1");
    const double nodes = (mesh.nx + 1.0) * (mesh.nz + 1.0);
    if (static_cast<double>(mesh.x.size()) != nodes || mesh.z.size() != mesh.x.size())
        throw std::invalid_argument("boundary: node count must be (nx + 1)(nz + 1)");
}

}  // namespace

// 08 eq (S8.1), A2 step 1.
EquationMap build_equation_map(const Mesh& mesh, bool tied, bool rigid) {
    check_structured(mesh);
    const int nc = tied ? mesh.nx : mesh.nx + 1;  // (S8.1) n_c
    const int r = rigid ? 1 : 0;
    EquationMap map;
    map.n_eq = 2 * nc * (mesh.nz + 1 - r);
    map.eq.resize(2 * mesh.x.size());
    for (int k = 0; k <= mesh.nz; ++k)
        for (int i = 0; i <= mesh.nx; ++i) {
            const int n = k * (mesh.nx + 1) + i;
            for (int d = 0; d < 2; ++d) map.eq[2 * n + d] = (rigid && k == mesh.nz) ? -1 : 2 * (k * nc + i % nc) + d;
        }
    return map;
}

// 08 eq (S8.5), (S8.7), A2 step 3.
BaseDashpot base_dashpot(const Mesh& mesh, const EquationMap& map, double rho_b, double Vs_b, double nu_b) {
    check_structured(mesh);
    check_equation_map(mesh, map);
    check_finite_pos(rho_b, "base_dashpot: rho_b must be finite and > 0");
    check_finite_pos(Vs_b, "base_dashpot: Vs_b must be finite and > 0");
    check_nu(nu_b);

    const int base = mesh.nz * (mesh.nx + 1);  // first node of the row k = N_z
    for (int i = 0; i <= mesh.nx; ++i) {
        const int n = base + i;
        if (map.eq[2 * n] < 0 || map.eq[2 * n + 1] < 0) throw std::invalid_argument("base_dashpot: base DOF is fixed");
        if (!(std::fabs(mesh.z[n] - mesh.z[base]) <= 1e-12 * std::fabs(mesh.z[base])))
            throw std::invalid_argument("base_dashpot: base is not level");
        if (i > 0 && !(mesh.x[n] > mesh.x[n - 1])) throw std::invalid_argument("base_dashpot: base x must increase");
    }

    BaseDashpot out;
    const double Vp_b = Vs_b * vp_over_vs(nu_b);  // (S8.5)
    out.c = {rho_b * Vs_b, rho_b * Vp_b};         // (S8.5)
    for (std::vector<double>& P : out.P) P.assign(map.n_eq, 0.0);
    for (int i = 0; i <= mesh.nx; ++i) {
        const int right = base + (i < mesh.nx ? i + 1 : mesh.nx);
        const int left = base + (i > 0 ? i - 1 : 0);
        const double w = 0.5 * (mesh.x[right] - mesh.x[left]);                              // (S8.7) tributary width
        for (int d = 0; d < 2; ++d) out.P[d][map.eq[2 * (base + i) + d]] += out.c[d] * w;  // (S8.7), tied nodes add up
    }
    out.C.resize(map.n_eq);
    for (int I = 0; I < map.n_eq; ++I) out.C[I] = out.P[0][I] + out.P[1][I];  // (S8.7)
    // 10 A2 step 5 (J4), for c of (S8.5) and C_b of (S8.7).
    for (double c : out.c) check_finite(c, "base_dashpot: c_0 and c_1 must be finite");
    for (double c : out.C) check_finite(c, "base_dashpot: C_b must be finite");
    return out;
}

// 08 eq (S8.9), A2 step 4.
std::array<std::vector<double>, 2> rigid_base_load(const Assembly& assembly) {
    const std::size_t neq = assembly.ML.size();
    std::array<std::vector<double>, 2> m;
    for (std::vector<double>& md : m) md.assign(neq, 0.0);
    for (std::size_t I = 0; I < neq; ++I) m[I % 2][I] = assembly.ML[I];
    return m;
}

// 11 eq (S11.9), A2 step 4 (J3).
std::array<std::vector<double>, 2> rigid_base_load(const Assembly& assembly, const EquationMap& map) {
    const std::size_t neq = assembly.ML.size();
    if (map.n_eq < 0 || static_cast<std::size_t>(map.n_eq) != neq)
        throw std::invalid_argument("rigid_base_load: size: n_eq of the assembly and the map differ");
    if (map.eq.size() % 2 != 0) throw std::invalid_argument("rigid_base_load: size: map length must be even");
    // bit d of dirs[I]: equation I has a DOF of direction d.
    std::vector<unsigned char> dirs(neq, 0);
    for (std::size_t q = 0; q < map.eq.size(); ++q) {
        const int l = map.eq[q];
        if (l < -1 || l >= map.n_eq) throw std::invalid_argument("rigid_base_load: entry outside -1..n_eq-1");
        if (l >= 0) dirs[l] |= static_cast<unsigned char>(1u << (q % 2));
    }
    std::array<std::vector<double>, 2> m;
    for (std::vector<double>& md : m) md.assign(neq, 0.0);
    for (std::size_t I = 0; I < neq; ++I) {
        if (dirs[I] != 1 && dirs[I] != 2)
            throw std::invalid_argument("rigid_base_load: equation " + std::to_string(I) +
                                        (dirs[I] == 0 ? ": no DOF" : ": DOF of both directions"));
        m[dirs[I] - 1][I] = assembly.ML[I];  // delta(I) = dirs[I] - 1
    }
    return m;
}

}  // namespace seis2d
