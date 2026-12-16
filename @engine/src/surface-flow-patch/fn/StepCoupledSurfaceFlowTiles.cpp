#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"

#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowGroup.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow/fn/AccumulateSurfaceFlowLedger.hpp"
#include "surface-flow/fn/EvolveSurfaceFlow.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <glm/geometric.hpp>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

void applyCoupledGroupAstronomicalForcing(std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                          const CoupledSurfaceFlowGroupLayout& layout,
                                          simulation::surfaceFlow::SurfaceFlowState& coupledState,
                                          const simulation::time::SimulationClock& stepClock) noexcept {
    const std::uint32_t side = layout.gridSideCells;
    for (std::size_t tileIndex = 0U; tileIndex < coupledTiles.size(); ++tileIndex) {
        const auto& tile = *coupledTiles[tileIndex];
        const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
        const double tileStrideMeters = static_cast<double>(side) * tile.cellSpacingMeters;
        const LocalAstronomicalTidalForcing forcing = evaluateLocalAstronomicalTidalForcing(tile, stepClock);

        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t localIndex = static_cast<std::size_t>(row) * side + column;
                auto& cell = coupledState.cells[cellOffset + localIndex];
                if (!tile.enableAstronomicalForcing) {
                    cell.tidalPotentialJoulesPerKilogram = 0.0;
                    cell.solarIrradianceWattsPerSquareMeter = 0.0;
                    if (cell.boundaryRelaxationRatePerSecond > 0.0) {
                        cell.boundaryPrescribedHeadMeters = tile.cellBaseElevationsMeters[localIndex];
                    }
                    continue;
                }
                const glm::dvec3 direction = computeWorldSurfaceFlowTileCellDirection(
                    tile.tileKey, row, column, side, tile.planetRadiusMeters, tileStrideMeters);
                cell.tidalPotentialJoulesPerKilogram =
                    evaluateAbsoluteTidalPotentialJoulesPerKilogram(forcing, direction);
                cell.solarIrradianceWattsPerSquareMeter = forcing.subsolarIrradianceWattsPerSquareMeter *
                                                          std::max(0.0, glm::dot(direction, forcing.sunDirectionUnit));
                if (cell.boundaryRelaxationRatePerSecond > 0.0 && cell.gravityMetersPerSecondSquared > 0.0) {
                    cell.boundaryPrescribedHeadMeters =
                        tile.cellBaseElevationsMeters[localIndex] +
                        cell.tidalPotentialJoulesPerKilogram / cell.gravityMetersPerSecondSquared;
                }
            }
        }
    }
}

void commitCoupledGroupResults(PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                               const CoupledSurfaceFlowGroupLayout& layout,
                               const simulation::time::SimulationClock& finalClock, int substepCount,
                               double substepSeconds,
                               const simulation::surfaceFlow::SurfaceFlowLedger& aggregatedLedger) {
    const std::uint32_t side = layout.gridSideCells;
    const auto& coupledState = store.coupledStateBuffer;

    for (std::size_t tileIndex = 0U; tileIndex < coupledTiles.size(); ++tileIndex) {
        auto& tile = *coupledTiles[tileIndex];
        const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
        const std::size_t edgeOffset = tileIndex * layout.internalEdgesPerTile;

        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t localIndex = static_cast<std::size_t>(row) * side + column;
                auto updatedCell = coupledState.cells[cellOffset + localIndex];
                const std::uint32_t canonicalRimDistance = std::min({row, side - 1U - row, column, side - 1U - column});
                updatedCell.boundaryRelaxationRatePerSecond = computeOpenBoundaryRelaxationRate(
                    canonicalRimDistance, tile.cellOpenBoundaryMask[localIndex] != 0U);
                tile.state.cells[localIndex] = updatedCell;
            }
        }
        std::copy_n(coupledState.edgeUnitDischargesSquareMetersPerSecond.begin() +
                        static_cast<std::ptrdiff_t>(edgeOffset),
                    layout.internalEdgesPerTile, tile.state.edgeUnitDischargesSquareMetersPerSecond.begin());

        for (int substep = 0; substep < substepCount; ++substep) {
            tile.localElapsedSeconds += substepSeconds;
        }
        tile.lastSimulationClock = finalClock;
        tile.cumulativeLedger.substepCount += static_cast<std::uint32_t>(substepCount);
        tile.cumulativeLedger.availableLiquidDepthMeters = tile.meanAvailableLiquidDepthMeters;
        tile.cumulativeLedger.maximumUnitDischargeSquareMetersPerSecond =
            std::max(tile.cumulativeLedger.maximumUnitDischargeSquareMetersPerSecond,
                     aggregatedLedger.maximumUnitDischargeSquareMetersPerSecond);
    }

    for (const auto& binding : layout.seamBindings) {
        auto& seamDischarges = store.seamEdgeDischargesSquareMetersPerSecond[binding.seamKey];
        seamDischarges.resize(binding.edgeCount);
        std::copy_n(coupledState.edgeUnitDischargesSquareMetersPerSecond.begin() +
                        static_cast<std::ptrdiff_t>(binding.edgeOffset),
                    binding.edgeCount, seamDischarges.begin());
    }
}

} // namespace

std::vector<LocalSurfaceFlowPatch*> collectSynchronizedCoupledTileGroup(PersistentSurfaceFlowStore& store,
                                                                        LocalSurfaceFlowPatch& activePatch) {
    std::vector<LocalSurfaceFlowPatch*> group{&activePatch};
    if (!activePatch.hasActiveMobileFlow || !activePatch.usesCubeFaceLattice || !activePatch.sharedGraph) {
        return group;
    }

    constexpr std::array<std::pair<std::int64_t, std::int64_t>, 4> cardinalOffsets{{
        {-1, 0},
        {1, 0},
        {0, -1},
        {0, 1},
    }};
    for (const auto [horizontalOffset, verticalOffset] : cardinalOffsets) {
        WorldSurfaceFlowTileKey neighborKey = activePatch.tileKey;
        neighborKey.tileHorizontalIndex += horizontalOffset;
        neighborKey.tileVerticalIndex += verticalOffset;
        const auto iterator = store.tiles.find(neighborKey);
        if (iterator == store.tiles.end()) {
            continue;
        }
        auto& neighbor = iterator->second.patch;
        if (!neighbor.hasActiveMobileFlow || !neighbor.usesCubeFaceLattice || !neighbor.sharedGraph ||
            neighbor.gridSideCells != activePatch.gridSideCells ||
            std::abs(neighbor.localElapsedSeconds - activePatch.localElapsedSeconds) > 1.0e-9) {
            continue;
        }
        group.push_back(&neighbor);
    }

    std::ranges::sort(group, [](const LocalSurfaceFlowPatch* first, const LocalSurfaceFlowPatch* second) noexcept {
        return first->tileKey < second->tileKey;
    });
    return group;
}

std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepCoupledSurfaceFlowTiles(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const simulation::time::SimulationClock& startClock, double deltaSeconds, core::WorkQueue* workQueue) {
    auto layout = assembleCoupledSurfaceFlowGroup(store, coupledTiles);
    if (!layout) {
        return std::unexpected(std::move(layout.error()));
    }

    int substepCount = 1;
    double substepSeconds = deltaSeconds;
    computeLocalSurfaceFlowSubstepSchedule(deltaSeconds, substepCount, substepSeconds);

    const auto& configuration = coupledTiles.front()->solverConfiguration;
    std::vector<simulation::surfaceFlow::SurfaceFlowLedger> substepLedgers;
    substepLedgers.reserve(static_cast<std::size_t>(substepCount));
    simulation::time::SimulationClock stepClock = startClock;

    for (int substep = 0; substep < substepCount; ++substep) {
        stepClock = simulation::time::advanceSimulationClock(stepClock, substepSeconds);
        applyCoupledGroupAstronomicalForcing(coupledTiles, *layout, store.coupledStateBuffer, stepClock);
        auto ledger = simulation::surfaceFlow::evolveSurfaceFlow(store.coupledGraphBuffer, store.coupledStateBuffer,
                                                                 substepSeconds, configuration, store.sharedWorkspace,
                                                                 {}, workQueue);
        if (!ledger) {
            return std::unexpected(std::move(ledger.error()));
        }
        substepLedgers.push_back(*ledger);
    }

    simulation::surfaceFlow::SurfaceFlowLedger aggregatedLedger =
        simulation::surfaceFlow::combineSurfaceFlowLedgers(substepLedgers);
    if (!std::isfinite(aggregatedLedger.relativeVolumeConservationError) ||
        aggregatedLedger.relativeVolumeConservationError > configuration.volumeConservationRelativeTolerance) {
        return std::unexpected(std::format(
            "Coupled surface-flow tile group violated volume conservation (relError {:.3e} > {:.3e})",
            aggregatedLedger.relativeVolumeConservationError, configuration.volumeConservationRelativeTolerance));
    }

    commitCoupledGroupResults(store, coupledTiles, *layout, stepClock, substepCount, substepSeconds, aggregatedLedger);
    return aggregatedLedger;
}

} // namespace derivean::engine::surfaceFlowPatch
