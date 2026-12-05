#pragma once

#include <array>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }
namespace derivean::grid { struct IcoGrid; }

namespace derivean::isostasy {

struct FlexMultigridHierarchy;

struct FlexureSolveStatus {
    bool converged{true};
    int iterations{};
    double relativeResidual{};
};

struct FlexWorkspace {
    int cachedLevel{-1};
    std::vector<std::array<int32_t, 6>> nbrs;
    std::vector<std::array<double, 6>> baseWeights;
    std::vector<std::array<double, 6>> weights;
    std::vector<double> invArea;
    std::vector<double> invDiag, scratch, applied, residual, precond, direction, partialA, partialB, effRigidity;
    std::vector<std::array<double, 4>> partial4;
    std::vector<std::array<double, 6>> slabEdgeMassKg, slabEdgeSinDip;
    std::vector<double> slabForceN, externalM, kNorm, rigidityNorm, rhs, flexed, height, dynTopo;
    std::vector<uint8_t> brokenEdge;
    std::shared_ptr<FlexMultigridHierarchy> mg;
    FlexureSolveStatus lastStatus{};
};

FlexWorkspace& flexWorkspace();

// Spatially varying elastic plate on a fluid foundation:
//   K_norm(x) w + ∇²(R(x) ∇²w) = rhs,
// where K_norm = (ρ_m - ρ_fill) / ρ_m (submarine seawater vs air restoring buoyancy; Watts 2001)
// and R(x) = D(x) / (ρ_m g). Active subduction megathrust edges zero their stencil coupling
// symmetrically (broken-plate free-edge condition; Zhong & Gurnis 1994; Turcotte & Schubert 2014),
// keeping the area-weighted operator strictly SPD on the closed sphere.
// Solved via Geometric Multigrid V-cycle PCG over nested IcoGrid levels (L -> ... -> L2) with
// exact adjoint restriction/prolongation and 1-vs-N bit-exact reductions.
FlexureSolveStatus solveFlexuralPlate(const grid::IcoGrid& grid, FlexWorkspace& ws,
                                      std::vector<double>& solution,
                                      std::span<const double> rhsIn,
                                      std::span<const double> kNorm,
                                      std::span<const double> rigidityNorm,
                                      std::span<const uint8_t> brokenEdge,
                                      bool anyBroken,
                                      core::Workers* workers);

} // namespace derivean::isostasy
