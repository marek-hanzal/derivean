#include "surface-flow-patch/fn/AdvanceCoupledDomainThermalSkin.hpp"

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowThermalSkin.hpp"
#include "surface-flow-patch/fn/CoupledDomainSeamAndLedgerReduction.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-flow-patch/fn/TransferSurfaceFlowCellMassAndEnthalpy.hpp"
#include "surface-flow-patch/schema/StripThermalLedgerAccumulators.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr std::size_t parallelRowStripsPerTile = 4U;

} // namespace

void advanceCoupledDomainRadiativeSkinAndLedgers(
    std::span<LocalSurfaceFlowPatch* const> coupledTiles, const CoupledSurfaceFlowDomainLayout& layout,
    const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
    simulation::surfaceFlow::SurfaceFlowState& coupledState, std::span<double> coupledSkinTemperaturesKelvin,
    PreStepThermalSkinSnapshot& preStepSnapshot, std::span<const TileVolumeTotals> initialTileTotals,
    std::span<const double> tileDeferredBoundaryVolumesCubicMeters,
    const simulation::surfaceFlow::SurfaceFlowWorkspace& workspace, double substepSeconds, double runningElapsedSeconds,
    std::uint64_t canonicalSubstepIndex, bool useCoupledRadiativeSkin, std::uint32_t linearSolverIterations,
    core::WorkQueue* workQueue, std::span<simulation::surfaceFlow::SurfaceFlowLedger> tileLedgersOut,
    ArenaStagedSeamFluxBatch* seamFluxBatchOut) {
    const std::size_t tileCount = coupledTiles.size();
    const std::uint32_t side = layout.gridSideCells;
    reserveSeamFluxBatchForCoupledLayout(layout, seamFluxBatchOut);
    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    if (useCoupledRadiativeSkin) {
        auto tileAmbientSkinRatios = frameArena::makeFilledArenaVector<double>(scratchArena, tileCount, 0.0);
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            tileAmbientSkinRatios[tileIndex] = evaluateQuiescentAmbientSkinRatio(
                *coupledTiles[tileIndex], runningElapsedSeconds, canonicalSubstepIndex);
        }
        advectSkinEnergyAnomaliesConservatively(coupledGraph, workspace, preStepSnapshot, coupledState.cells,
                                                tileAmbientSkinRatios, layout.cellsPerTile, workQueue);
    }

    auto tileSeamBoundaryVolumes = frameArena::makeFilledArenaVector<double>(scratchArena, tileCount, 0.0);
    auto tileSeamMaximumDischarges = frameArena::makeFilledArenaVector<double>(scratchArena, tileCount, 0.0);
    collectCoupledDomainSeamFluxRecords(layout, coupledGraph, coupledState, preStepSnapshot, workspace, tileCount,
                                        canonicalSubstepIndex, useCoupledRadiativeSkin, tileSeamBoundaryVolumes,
                                        tileSeamMaximumDischarges, seamFluxBatchOut);

    const std::size_t stripsPerTile = side >= parallelRowStripsPerTile ? parallelRowStripsPerTile : 1U;
    const std::size_t totalStrips = tileCount * stripsPerTile;
    if (useCoupledRadiativeSkin) {
        const std::size_t totalCells = tileCount * layout.cellsPerTile;
        preStepSnapshot.cellEastVelocitiesMetersPerSecond.resize(totalCells);
        preStepSnapshot.cellSouthVelocitiesMetersPerSecond.resize(totalCells);
        const auto computeVelocityStrip = [&](std::size_t stripTaskIndex) noexcept {
            const std::size_t tileIndex = stripTaskIndex / stripsPerTile;
            const std::size_t stripIndex = stripTaskIndex % stripsPerTile;
            const std::uint32_t beginRow = static_cast<std::uint32_t>((stripIndex * side) / stripsPerTile);
            const std::uint32_t endRow = static_cast<std::uint32_t>(((stripIndex + 1U) * side) / stripsPerTile);
            const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
            const std::size_t edgeOffset = tileIndex * layout.internalEdgesPerTile;
            precomputeTileRowStripAxisVelocitiesMetersPerSecond(
                std::span<const simulation::surfaceFlow::SurfaceFlowCellState>(coupledState.cells.data() + cellOffset,
                                                                               layout.cellsPerTile),
                std::span<const double>(coupledState.edgeUnitDischargesSquareMetersPerSecond.data() + edgeOffset,
                                        layout.internalEdgesPerTile),
                side, beginRow, endRow,
                std::span<double>(preStepSnapshot.cellEastVelocitiesMetersPerSecond.data() + cellOffset,
                                  layout.cellsPerTile),
                std::span<double>(preStepSnapshot.cellSouthVelocitiesMetersPerSecond.data() + cellOffset,
                                  layout.cellsPerTile));
        };
        if (workQueue == nullptr || totalStrips <= 1U) {
            for (std::size_t stripTaskIndex = 0U; stripTaskIndex < totalStrips; ++stripTaskIndex) {
                computeVelocityStrip(stripTaskIndex);
            }
        } else {
            workQueue->runBatch(totalStrips, computeVelocityStrip);
        }
    }

    auto stripAccumulators =
        frameArena::makeFilledArenaVector<StripThermalLedgerAccumulators>(scratchArena, totalStrips);
    const auto evaluateThermalStrip = [&](std::size_t stripTaskIndex) noexcept {
        const std::size_t tileIndex = stripTaskIndex / stripsPerTile;
        const std::size_t stripIndex = stripTaskIndex % stripsPerTile;
        const std::uint32_t beginRow = static_cast<std::uint32_t>((stripIndex * side) / stripsPerTile);
        const std::uint32_t endRow = static_cast<std::uint32_t>(((stripIndex + 1U) * side) / stripsPerTile);
        const auto& tile = *coupledTiles[tileIndex];
        const auto& configuration = tile.solverConfiguration;
        const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
        const std::size_t edgeOffset = tileIndex * layout.internalEdgesPerTile;
        const std::span<const simulation::surfaceFlow::SurfaceFlowCellState> tileCells(
            coupledState.cells.data() + cellOffset, layout.cellsPerTile);
        const std::span<const double> tileDischarges(
            coupledState.edgeUnitDischargesSquareMetersPerSecond.data() + edgeOffset, layout.internalEdgesPerTile);
        const std::span<const double> tileEastVelocities =
            useCoupledRadiativeSkin
                ? std::span<const double>(preStepSnapshot.cellEastVelocitiesMetersPerSecond.data() + cellOffset,
                                          layout.cellsPerTile)
                : std::span<const double>{};
        const std::span<const double> tileSouthVelocities =
            useCoupledRadiativeSkin
                ? std::span<const double>(preStepSnapshot.cellSouthVelocitiesMetersPerSecond.data() + cellOffset,
                                          layout.cellsPerTile)
                : std::span<const double>{};

        world::CompensatedSum finalMobileSum{};
        world::CompensatedSum finalTotalSum{};
        world::CompensatedSum outerBoundarySum{};
        world::CompensatedSum viscousSum{};
        world::CompensatedSum radiatedSum{};
        world::CompensatedSum solarSum{};
        world::CompensatedSum conductionSum{};
        world::CompensatedSum solidifiedSum{};

        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * side;
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t globalIndex = cellOffset + rowOffset + column;
                auto& cell = coupledState.cells[globalIndex];
                const double area = coupledGraph.cellAreasSquareMeters[globalIndex];
                if (useCoupledRadiativeSkin) {
                    const double renewalRate = evaluateTileCellKinematicSkinRenewalRateFromPrecomputedVelocities(
                        tileCells, tileDischarges, tileEastVelocities, tileSouthVelocities, side,
                        tile.cellSpacingMeters, row, column, preStepSnapshot.surfaceElevationsMeters[globalIndex],
                        substepSeconds);
                    const CellRadiativeSkinOutcome cellOutcome = advanceSingleCellRadiativeSurfaceSkin(
                        cell, coupledSkinTemperaturesKelvin[globalIndex], area,
                        preStepSnapshot.advectedSkinAnomaliesJoules[globalIndex], renewalRate, substepSeconds,
                        configuration, tile.greenhouseBlanketingFactor);
                    world::accumulate(radiatedSum, cellOutcome.radiatedEnergyJoules);
                    world::accumulate(solarSum, cellOutcome.absorbedSolarEnergyJoules);
                    world::accumulate(conductionSum, cellOutcome.substrateConductionEnergyJoules);
                    world::accumulate(solidifiedSum, cellOutcome.netSolidifiedVolumeCubicMeters);
                } else {
                    const std::size_t localIndex = rowOffset + column;
                    coupledSkinTemperaturesKelvin[globalIndex] =
                        tile.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water
                            ? resolveWaterPatchCellSkinTemperatureKelvin(tile, localIndex, cell)
                            : cell.temperatureKelvin;
                }
                world::accumulate(finalMobileSum, cell.mobileDepthMeters * area);
                world::accumulate(finalTotalSum, (cell.mobileDepthMeters + cell.accretedBedThicknessMeters) * area);
                world::accumulate(outerBoundarySum, workspace.boundaryVolumeFluxesCubicMeters[globalIndex]);
                world::accumulate(viscousSum, workspace.cellViscousHeatingJoules[globalIndex]);
            }
        }
        stripAccumulators[stripTaskIndex] = StripThermalLedgerAccumulators{
            .finalMobileVolumeCubicMeters = world::combined(finalMobileSum),
            .finalTotalVolumeCubicMeters = world::combined(finalTotalSum),
            .outerBoundaryVolumeCubicMeters = world::combined(outerBoundarySum),
            .viscousHeatingJoules = world::combined(viscousSum),
            .radiatedEnergyJoules = world::combined(radiatedSum),
            .absorbedSolarEnergyJoules = world::combined(solarSum),
            .substrateConductionEnergyJoules = world::combined(conductionSum),
            .netSolidifiedVolumeCubicMeters = world::combined(solidifiedSum),
        };
    };

    if (workQueue == nullptr || totalStrips <= 1U) {
        for (std::size_t stripTaskIndex = 0U; stripTaskIndex < totalStrips; ++stripTaskIndex) {
            evaluateThermalStrip(stripTaskIndex);
        }
    } else {
        workQueue->runBatch(totalStrips, evaluateThermalStrip);
    }

    reduceCoupledDomainTileLedgers(coupledTiles, layout, coupledState, initialTileTotals,
                                   tileDeferredBoundaryVolumesCubicMeters, tileSeamBoundaryVolumes,
                                   tileSeamMaximumDischarges, stripAccumulators, stripsPerTile, linearSolverIterations,
                                   tileLedgersOut);
}

} // namespace derivean::engine::surfaceFlowPatch
