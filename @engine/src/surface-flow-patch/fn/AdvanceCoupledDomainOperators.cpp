#include "surface-flow-patch/fn/AdvanceCoupledDomainOperators.hpp"

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "surface-flow-patch/fn/AdvanceCoupledSeamMomentum.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

void advanceCoupledDomainMomentumPreStep(std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                         const CoupledSurfaceFlowDomainLayout& layout,
                                         const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
                                         simulation::surfaceFlow::SurfaceFlowState& coupledState,
                                         const LocalAstronomicalTidalForcing& forcing, double substepSeconds,
                                         std::vector<double>& scratchDischarges, core::WorkQueue* workQueue) {
    if (coupledTiles.empty() || !(substepSeconds > 0.0) || layout.gridSideCells < 2U) {
        return;
    }
    auto& discharges = coupledState.edgeUnitDischargesSquareMetersPerSecond;
    const bool anyNonzeroDischarge = std::ranges::any_of(discharges, [](double value) noexcept {
        return value != 0.0;
    });
    if (!anyNonzeroDischarge) {
        return;
    }

    const std::size_t tileCount = coupledTiles.size();
    const std::uint32_t side = layout.gridSideCells;
    const bool applyCoriolis = coupledTiles.front()->enableAstronomicalForcing &&
                               std::abs(forcing.planetSpinAngularVelocityRadiansPerSecond) > 0.0;
    constexpr std::size_t momentumStripsPerTile = 4U;
    const std::size_t stripsPerTile = side >= momentumStripsPerTile ? momentumStripsPerTile : 1U;
    const std::size_t totalStrips = tileCount * stripsPerTile;

    if (applyCoriolis) {
        bool anyCacheNeedsRebuild = false;
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            const auto& tile = *coupledTiles[tileIndex];
            if (!tile.enableAstronomicalForcing) {
                continue;
            }
            const auto& cache = tile.coriolisRotationCache;
            if (cache.gridSideCells != side ||
                cache.spinAngularVelocityRadiansPerSecond != forcing.planetSpinAngularVelocityRadiansPerSecond ||
                cache.substepSeconds != substepSeconds ||
                cache.edgeCosineFactors.size() != layout.internalEdgesPerTile ||
                cache.edgeSineFactors.size() != layout.internalEdgesPerTile) {
                anyCacheNeedsRebuild = true;
                break;
            }
        }
        if (anyCacheNeedsRebuild) {
            const auto buildCacheForTile = [&](std::size_t tileIndex) {
                auto& tile = *coupledTiles[tileIndex];
                if (!tile.enableAstronomicalForcing) {
                    return;
                }
                ensureTileCoriolisRotationCache(tile.cellDirectionsUnit, side, layout.internalEdgesPerTile,
                                                forcing.planetSpinAngularVelocityRadiansPerSecond, substepSeconds,
                                                tile.coriolisRotationCache);
            };
            if (workQueue == nullptr || tileCount <= 1U) {
                for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
                    buildCacheForTile(tileIndex);
                }
            } else {
                workQueue->runBatch(tileCount, buildCacheForTile);
            }
        }
    }

    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    auto tileBorders = frameArena::makeFilledArenaVector<TileFourBorderDischarges>(scratchArena, tileCount);

    const auto runPhase = [&](bool coriolisPhase) {
        scratchDischarges.assign(discharges.begin(), discharges.end());
        fillTileBorderDischargeViews(layout, tileCount, scratchDischarges, tileBorders);
        const auto runStrip = [&](std::size_t stripTaskIndex) noexcept {
            const std::size_t tileIndex = stripTaskIndex / stripsPerTile;
            const std::size_t stripIndex = stripTaskIndex % stripsPerTile;
            const std::uint32_t beginRow = static_cast<std::uint32_t>((stripIndex * side) / stripsPerTile);
            const std::uint32_t endRow = static_cast<std::uint32_t>(((stripIndex + 1U) * side) / stripsPerTile);
            const auto& tile = *coupledTiles[tileIndex];
            const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
            const std::size_t edgeOffset = tileIndex * layout.internalEdgesPerTile;
            advanceTileRowStripMomentumOperators(
                std::span<const simulation::surfaceFlow::SurfaceFlowCellState>(coupledState.cells.data() + cellOffset,
                                                                               layout.cellsPerTile),
                tile.cellDirectionsUnit, tile.sharedGraph->edges,
                std::span<const double>(scratchDischarges.data() + edgeOffset, layout.internalEdgesPerTile),
                std::span<double>(discharges.data() + edgeOffset, layout.internalEdgesPerTile), tileBorders[tileIndex],
                side, beginRow, endRow, applyCoriolis && tile.enableAstronomicalForcing,
                forcing.planetSpinAngularVelocityRadiansPerSecond, substepSeconds, coriolisPhase,
                coriolisPhase ? &tile.coriolisRotationCache : nullptr);
        };
        if (workQueue == nullptr || totalStrips <= 1U) {
            for (std::size_t stripTaskIndex = 0U; stripTaskIndex < totalStrips; ++stripTaskIndex) {
                runStrip(stripTaskIndex);
            }
        } else {
            workQueue->runBatch(totalStrips, runStrip);
        }
        advanceSeamEdgeMomentum(coupledTiles, layout, coupledGraph, coupledState, scratchDischarges, discharges,
                                applyCoriolis, forcing.planetSpinAngularVelocityRadiansPerSecond, substepSeconds,
                                coriolisPhase);
    };

    if (applyCoriolis) {
        runPhase(true);
    }
    runPhase(false);
}

} // namespace derivean::engine::surfaceFlowPatch
