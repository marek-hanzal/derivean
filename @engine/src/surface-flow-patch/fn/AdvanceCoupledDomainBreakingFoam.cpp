#include "surface-flow-patch/fn/AdvanceSurfaceFlowBreakingFoam.hpp"

#include "surface-flow-patch/fn/AdvanceCoupledSeamMomentum.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] std::vector<TileFourBorderBreakingFoam> buildTileBorderBreakingFoamViews(
    const CoupledSurfaceFlowDomainLayout& layout, std::size_t tileCount,
    std::span<const simulation::surfaceFlow::SurfaceFlowCellState> coupledCells,
    std::span<const float> coupledBreakingFoam) {
    std::vector<TileFourBorderBreakingFoam> views(tileCount);
    const auto assignSide = [](TileFourBorderBreakingFoam& border, TileBorderSide side,
                               const TileBorderBreakingFoamView& view) noexcept {
        (side == TileBorderSide::West    ? border.west
         : side == TileBorderSide::East  ? border.east
         : side == TileBorderSide::North ? border.north
                                         : border.south) = view;
    };
    for (const auto& binding : layout.seamBindings) {
        const std::size_t firstOffset = binding.firstTileIndex * layout.cellsPerTile;
        const std::size_t secondOffset = binding.secondTileIndex * layout.cellsPerTile;
        assignSide(views[binding.firstTileIndex], binding.descriptor.firstTileBorderSide,
                   {coupledCells.data() + secondOffset, coupledBreakingFoam.data() + secondOffset,
                    binding.descriptor.secondTileBorderSide, layout.gridSideCells,
                    binding.descriptor.reverseSecondTileSlotOrder});
        assignSide(views[binding.secondTileIndex], binding.descriptor.secondTileBorderSide,
                   {coupledCells.data() + firstOffset, coupledBreakingFoam.data() + firstOffset,
                    binding.descriptor.firstTileBorderSide, layout.gridSideCells,
                    binding.descriptor.reverseSecondTileSlotOrder});
    }
    return views;
}

} // namespace

void advanceCoupledDomainBreakingFoam(std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                      const CoupledSurfaceFlowDomainLayout& layout,
                                      const simulation::surfaceFlow::SurfaceFlowState& coupledState,
                                      double substepSeconds, std::vector<float>& coupledBreakingFoamInOut,
                                      std::vector<float>& coupledBreakingFoamScratch, core::WorkQueue* workQueue) {
    if (coupledTiles.empty() || coupledTiles.front()->fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water ||
        layout.gridSideCells < 2U || !(substepSeconds > 0.0)) {
        return;
    }
    const std::size_t tileCount = coupledTiles.size();
    const std::size_t totalCells = tileCount * layout.cellsPerTile;
    if (coupledBreakingFoamInOut.size() != totalCells) {
        coupledBreakingFoamInOut.assign(totalCells, 0.0f);
    }
    coupledBreakingFoamScratch.assign(coupledBreakingFoamInOut.begin(), coupledBreakingFoamInOut.end());
    const auto borderDischarges =
        buildTileBorderDischargeViews(layout, tileCount, coupledState.edgeUnitDischargesSquareMetersPerSecond);
    const auto borderFoam =
        buildTileBorderBreakingFoamViews(layout, tileCount, coupledState.cells, coupledBreakingFoamScratch);

    const std::uint32_t side = layout.gridSideCells;
    constexpr std::size_t foamStripsPerTile = 4U;
    const std::size_t stripsPerTile = side >= foamStripsPerTile ? foamStripsPerTile : 1U;
    const std::size_t totalStrips = tileCount * stripsPerTile;
    const auto runStrip = [&](std::size_t stripTaskIndex) noexcept {
        const std::size_t tileIndex = stripTaskIndex / stripsPerTile;
        const std::size_t stripIndex = stripTaskIndex % stripsPerTile;
        const std::uint32_t beginRow = static_cast<std::uint32_t>((stripIndex * side) / stripsPerTile);
        const std::uint32_t endRow = static_cast<std::uint32_t>(((stripIndex + 1U) * side) / stripsPerTile);
        const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
        const std::size_t edgeOffset = tileIndex * layout.internalEdgesPerTile;
        advanceTileRowStripBreakingFoam(
            std::span<const simulation::surfaceFlow::SurfaceFlowCellState>(coupledState.cells.data() + cellOffset,
                                                                           layout.cellsPerTile),
            std::span<const double>(coupledState.edgeUnitDischargesSquareMetersPerSecond.data() + edgeOffset,
                                    layout.internalEdgesPerTile),
            std::span<const float>(coupledBreakingFoamScratch.data() + cellOffset, layout.cellsPerTile),
            std::span<float>(coupledBreakingFoamInOut.data() + cellOffset, layout.cellsPerTile), side,
            coupledTiles[tileIndex]->cellSpacingMeters, substepSeconds, beginRow, endRow, &borderDischarges[tileIndex],
            &borderFoam[tileIndex]);
    };
    if (workQueue == nullptr || totalStrips <= 1U) {
        for (std::size_t stripTaskIndex = 0U; stripTaskIndex < totalStrips; ++stripTaskIndex) {
            runStrip(stripTaskIndex);
        }
    } else {
        workQueue->runBatch(totalStrips, runStrip);
    }
}

} // namespace derivean::engine::surfaceFlowPatch
