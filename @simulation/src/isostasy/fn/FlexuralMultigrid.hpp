#pragma once

#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::isostasy {

// Damped Jacobi weight < 2 / rho(D^{-1} A) (~0.62 for 4th-order biharmonic) -> strictly SPD.
inline constexpr double FlexSmootherOmega = 0.45;
// Minimum level cell count that runs across the persistent team (L4=2562 runs in parallel across team).
inline constexpr int FlexMgTeamParallelCells = 2048;

struct FlexMgLevel {
    std::shared_ptr<const grid::IcoGrid> grid;
    std::vector<std::array<int32_t, 6>> nbrs;
    std::vector<std::array<double, 6>> baseWeights;
    std::vector<std::array<double, 6>> weights;
    std::vector<double> invArea;
    // Prolongation from level+1 (coarser) to this level:
    // Fine vertex v >= coarseCells has exact coarse parents (p0, p1) in coarse grid.
    std::vector<std::array<int32_t, 2>> midParents;
    // Exact gather list on the coarse grid: coarse vertex i gathers fine i + 0.5 * childMids[i][0..deg-1].
    std::vector<std::array<int32_t, 6>> coarseChildMids;
    // Fine child edge pair (e0, e1) bisecting each coarse edge (for broken-plate restriction).
    std::vector<std::array<int32_t, 2>> coarseEdgeChildren;
    // Dynamic operator & V-cycle scratch buffers at this level:
    std::vector<double> kNorm, rigidity, invDiag, u, rhs, res, tmp, ap, z, p;
    std::vector<uint8_t> broken;
    // Direct Cholesky factor (row-major lower triangle) for exact SPD solve on the coarsest level.
    std::vector<double> cholL;
    std::vector<double> cholInvDiag;
    bool choleskyReady{};
    bool useBroken{};
};

struct FlexMultigridHierarchy {
    int fineLevel{-1};
    bool operatorValid{};
    std::vector<FlexMgLevel> levels; // levels[0] = fine (L), ..., levels.back() = coarse (L1)
};

// Builds (or returns cached) nested IcoGrid hierarchy L -> L-1 -> ... -> L2.
std::shared_ptr<FlexMultigridHierarchy> ensureFlexMultigrid(const grid::IcoGrid& fineGrid,
                                                            std::shared_ptr<FlexMultigridHierarchy>& cache);

// Prepares coarse level operators (K_norm, rigidity, brokenEdge, diagonal) and coarsest Cholesky factor.
void prepareFlexMultigridOperators(FlexMultigridHierarchy& mg,
                                   std::span<const double> fineK,
                                   std::span<const double> fineRig,
                                   std::span<const double> fineInvDiag,
                                   std::span<const std::array<double, 6>> fineWeights,
                                   std::span<const uint8_t> fineBroken,
                                   bool anyBroken,
                                   core::Workers* workers);

// Applies one strictly symmetric positive-definite V-cycle preconditioner z = M^{-1} r
// in the area-weighted inner product <u, v> = sum_i A_i u_i v_i (1-vs-N bit-exact).
void applyFlexVcycle(FlexMultigridHierarchy& mg,
                     std::span<const double> rhsFine,
                     std::span<double> outFine,
                     core::Workers* workers);

// Persistent-team V-cycle preconditioner: writes z = M^{-1} r directly into `outFine` and, when
// `partialDot` is non-null, writes fixed-block area-weighted dot products <r, z>_A into `partialDot`
// before completing a team barrier so every thread can locally reduce `partialDot` in ascending order.
void applyFlexVcycleTeam(FlexMultigridHierarchy& mg,
                         const double* rhsFine,
                         double* outFine,
                         const double* areaFine,
                         double* partialDot,
                         bool preSmooth0Done,
                         int tid, int teamSize,
                         core::Workers::TeamBarrier& barrier);

} // namespace derivean::isostasy
