#pragma once

#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/schema/CoupledSurfaceFlowDomainLayout.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

// Physical breaking-foam constants: Miche (1944) steepness onset, Stoker (1957) / Peregrine (1983) bore convergence,
// and Monahan & O Muircheartaigh (1980) / Monahan & Lu (1990) bubble-raft exponential decay (tau = 3.8 s).
inline constexpr double breakingFoamMinimumActiveDepthMeters = 0.01;
inline constexpr double breakingFoamWetSlopeNeighborDepthMeters = 0.05;
inline constexpr double breakingFoamDecayTimeConstantSeconds = 3.8;
inline constexpr double breakingFoamMaximumAdvectionCourantSum = 0.95;

struct TileBorderBreakingFoamView {
    const simulation::surfaceFlow::SurfaceFlowCellState* neighborCells = nullptr;
    const float* neighborBreakingFoam = nullptr;
    TileBorderSide neighborBorderSide = TileBorderSide::West;
    std::uint32_t neighborGridSideCells = 0U;
    bool reverseSlotOrder = false;

    [[nodiscard]] bool valid() const noexcept {
        return neighborCells != nullptr && neighborBreakingFoam != nullptr && neighborGridSideCells >= 2U;
    }
};

struct TileFourBorderBreakingFoam {
    TileBorderBreakingFoamView west{};
    TileBorderBreakingFoamView east{};
    TileBorderBreakingFoamView north{};
    TileBorderBreakingFoamView south{};
};

// Advances persistent breaking surf, hydraulic bore, and shallow swash foam on one tile row strip [beginRow, endRow)
// via first-order upwind advection along C-grid water velocity and exponential bubble-raft decay.
void advanceTileRowStripBreakingFoam(std::span<const simulation::surfaceFlow::SurfaceFlowCellState> tileCells,
                                     std::span<const double> tileInternalDischarges,
                                     std::span<const float> readBreakingFoam, std::span<float> writeBreakingFoam,
                                     std::uint32_t gridSideCells, double cellSpacingMeters, double substepSeconds,
                                     std::uint32_t beginRow, std::uint32_t endRow,
                                     const TileFourBorderDischarges* borderDischarges = nullptr,
                                     const TileFourBorderBreakingFoam* borderFoam = nullptr) noexcept;

// Advances persistent breaking foam on a single standalone Water tile after a canonical SWE substep.
void advanceTileBreakingFoamFraction(LocalSurfaceFlowPatch& patch, double substepSeconds,
                                     std::vector<float>& scratchBreakingFoam);

// Advances persistent breaking foam seamlessly across all tiles of a coupled Water domain after a canonical substep.
void advanceCoupledDomainBreakingFoam(std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                      const CoupledSurfaceFlowDomainLayout& layout,
                                      const simulation::surfaceFlow::SurfaceFlowState& coupledState,
                                      double substepSeconds, std::vector<float>& coupledBreakingFoamInOut,
                                      std::vector<float>& coupledBreakingFoamScratch, core::WorkQueue* workQueue);

} // namespace derivean::engine::surfaceFlowPatch
