#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

struct TileRollbackSnapshot {
    simulation::surfaceFlow::SurfaceFlowState state{};
    std::vector<double> cellSkinTemperaturesKelvin;
    double localElapsedSeconds = 0.0;
    std::uint64_t completedCanonicalSubsteps = 0U;
    simulation::time::SimulationClock lastSimulationClock{};
    simulation::surfaceFlow::SurfaceFlowLedger cumulativeLedger{};
};

[[nodiscard]] simulation::surfaceFlow::SurfaceFlowLedger aggregateSpatialTileLedgers(
    std::span<const simulation::surfaceFlow::SurfaceFlowLedger> tileLedgers) noexcept {
    if (tileLedgers.empty()) {
        return {};
    }
    world::CompensatedSum initialMobileVolumeSum{};
    world::CompensatedSum finalMobileVolumeSum{};
    world::CompensatedSum initialTotalVolumeSum{};
    world::CompensatedSum finalTotalVolumeSum{};
    world::CompensatedSum boundaryVolumeSum{};
    world::CompensatedSum massResidualSum{};
    world::CompensatedSum netSolidifiedSum{};
    world::CompensatedSum viscousDissipationSum{};
    world::CompensatedSum radiatedEnergySum{};
    world::CompensatedSum absorbedSolarSum{};
    world::CompensatedSum substrateConductionSum{};
    world::CompensatedSum availableLiquidDepthSum{};

    double maximumSubstepVolumeResidual = 0.0;
    double maximumSubstepMassResidual = 0.0;
    double maximumRelativeMassError = 0.0;
    double maximumUnitDischarge = 0.0;
    std::uint32_t totalLinearIterations = 0U;

    for (const auto& ledger : tileLedgers) {
        world::accumulate(initialMobileVolumeSum, ledger.initialMobileVolumeCubicMeters);
        world::accumulate(finalMobileVolumeSum, ledger.finalMobileVolumeCubicMeters);
        world::accumulate(initialTotalVolumeSum, ledger.initialTotalVolumeCubicMeters);
        world::accumulate(finalTotalVolumeSum, ledger.finalTotalVolumeCubicMeters);
        world::accumulate(boundaryVolumeSum, ledger.boundaryVolumeFluxCubicMeters);
        world::accumulate(massResidualSum, ledger.massConservationResidualKilograms);
        world::accumulate(netSolidifiedSum, ledger.netSolidifiedVolumeCubicMeters);
        world::accumulate(viscousDissipationSum, ledger.viscousDissipationEnergyJoules);
        world::accumulate(radiatedEnergySum, ledger.radiatedEnergyJoules);
        world::accumulate(absorbedSolarSum, ledger.absorbedSolarEnergyJoules);
        world::accumulate(substrateConductionSum, ledger.substrateConductionEnergyJoules);
        world::accumulate(availableLiquidDepthSum, ledger.availableLiquidDepthMeters);

        maximumSubstepVolumeResidual =
            std::max(maximumSubstepVolumeResidual, ledger.maximumSubstepVolumeResidualCubicMeters);
        maximumSubstepMassResidual = std::max(maximumSubstepMassResidual, ledger.maximumSubstepMassResidualKilograms);
        maximumRelativeMassError = std::max(maximumRelativeMassError, ledger.relativeMassConservationError);
        maximumUnitDischarge = std::max(maximumUnitDischarge, ledger.maximumUnitDischargeSquareMetersPerSecond);
        totalLinearIterations += ledger.linearSolverIterations;
    }

    const double initialTotalVolume = world::combined(initialTotalVolumeSum);
    const double finalTotalVolume = world::combined(finalTotalVolumeSum);
    const double totalBoundaryVolume = world::combined(boundaryVolumeSum);
    const double volumeResidual = (finalTotalVolume - initialTotalVolume) - totalBoundaryVolume;
    const double volumeScale =
        std::max({std::abs(initialTotalVolume), std::abs(finalTotalVolume), std::abs(totalBoundaryVolume), 1.0});

    return simulation::surfaceFlow::SurfaceFlowLedger{
        .initialMobileVolumeCubicMeters = world::combined(initialMobileVolumeSum),
        .finalMobileVolumeCubicMeters = world::combined(finalMobileVolumeSum),
        .initialTotalVolumeCubicMeters = initialTotalVolume,
        .finalTotalVolumeCubicMeters = finalTotalVolume,
        .boundaryVolumeFluxCubicMeters = totalBoundaryVolume,
        .volumeConservationResidualCubicMeters = volumeResidual,
        .relativeVolumeConservationError = std::abs(volumeResidual) / volumeScale,
        .massConservationResidualKilograms = world::combined(massResidualSum),
        .relativeMassConservationError = maximumRelativeMassError,
        .maximumSubstepVolumeResidualCubicMeters = maximumSubstepVolumeResidual,
        .maximumSubstepMassResidualKilograms = maximumSubstepMassResidual,
        .availableLiquidDepthMeters =
            world::combined(availableLiquidDepthSum) / static_cast<double>(tileLedgers.size()),
        .netSolidifiedVolumeCubicMeters = world::combined(netSolidifiedSum),
        .viscousDissipationEnergyJoules = world::combined(viscousDissipationSum),
        .radiatedEnergyJoules = world::combined(radiatedEnergySum),
        .absorbedSolarEnergyJoules = world::combined(absorbedSolarSum),
        .substrateConductionEnergyJoules = world::combined(substrateConductionSum),
        .maximumUnitDischargeSquareMetersPerSecond = maximumUnitDischarge,
        .substepCount = tileLedgers.front().substepCount,
        .linearSolverIterations = totalLinearIterations,
    };
}

void recordSynchronizedSeamDischarges(PersistentSurfaceFlowStore& store,
                                      std::span<LocalSurfaceFlowPatch* const> coupledTiles) {
    const std::size_t tileCount = coupledTiles.size();
    for (std::size_t firstIndex = 0U; firstIndex < tileCount; ++firstIndex) {
        const auto& firstTile = *coupledTiles[firstIndex];
        const std::uint32_t side = firstTile.gridSideCells;
        if (side < 2U) {
            continue;
        }
        for (std::size_t secondIndex = firstIndex + 1U; secondIndex < tileCount; ++secondIndex) {
            const auto& secondTile = *coupledTiles[secondIndex];
            if (firstTile.tileKey.cubeFaceIndex != secondTile.tileKey.cubeFaceIndex ||
                secondTile.gridSideCells != side) {
                continue;
            }
            const bool isEastWestSeam =
                secondTile.tileKey.tileHorizontalIndex == firstTile.tileKey.tileHorizontalIndex + 1 &&
                secondTile.tileKey.tileVerticalIndex == firstTile.tileKey.tileVerticalIndex;
            const bool isNorthSouthSeam =
                secondTile.tileKey.tileVerticalIndex == firstTile.tileKey.tileVerticalIndex + 1 &&
                secondTile.tileKey.tileHorizontalIndex == firstTile.tileKey.tileHorizontalIndex;
            if (!isEastWestSeam && !isNorthSouthSeam) {
                continue;
            }

            const WorldSurfaceFlowSeamKey seamKey{
                .firstTileKey = firstTile.tileKey,
                .secondTileKey = secondTile.tileKey,
            };
            auto& seamDischarges = store.seamEdgeDischargesSquareMetersPerSecond[seamKey];
            seamDischarges.resize(side);
            const auto& firstDischarges = firstTile.state.edgeUnitDischargesSquareMetersPerSecond;
            const auto& secondDischarges = secondTile.state.edgeUnitDischargesSquareMetersPerSecond;
            for (std::uint32_t slot = 0U; slot < side; ++slot) {
                const std::size_t firstEdgeIndex = isEastWestSeam ? horizontalInternalEdgeIndex(slot, side - 2U, side)
                                                                  : verticalInternalEdgeIndex(side - 2U, slot, side);
                const std::size_t secondEdgeIndex = isEastWestSeam ? horizontalInternalEdgeIndex(slot, 0U, side)
                                                                   : verticalInternalEdgeIndex(0U, slot, side);
                seamDischarges[slot] = 0.5 * (firstDischarges[firstEdgeIndex] + secondDischarges[secondEdgeIndex]);
            }
        }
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
    if (coupledTiles.empty()) {
        return simulation::surfaceFlow::SurfaceFlowLedger{};
    }

    std::vector<TileRollbackSnapshot> rollbackSnapshots;
    rollbackSnapshots.reserve(coupledTiles.size());
    for (const LocalSurfaceFlowPatch* tile : coupledTiles) {
        rollbackSnapshots.push_back(TileRollbackSnapshot{
            .state = tile->state,
            .cellSkinTemperaturesKelvin = tile->cellSkinTemperaturesKelvin,
            .localElapsedSeconds = tile->localElapsedSeconds,
            .completedCanonicalSubsteps = tile->completedCanonicalSubsteps,
            .lastSimulationClock = tile->lastSimulationClock,
            .cumulativeLedger = tile->cumulativeLedger,
        });
    }

    std::vector<simulation::surfaceFlow::SurfaceFlowLedger> tileLedgers;
    tileLedgers.reserve(coupledTiles.size());
    for (std::size_t tileIndex = 0U; tileIndex < coupledTiles.size(); ++tileIndex) {
        auto stepped =
            stepLocalSurfaceFlowPatch(*coupledTiles[tileIndex], startClock, deltaSeconds, &store.sharedWorkspace,
                                      workQueue, &store.sharedRollbackState, 0U, false);
        if (!stepped) {
            for (std::size_t restoreIndex = 0U; restoreIndex <= tileIndex; ++restoreIndex) {
                auto& tile = *coupledTiles[restoreIndex];
                tile.state = std::move(rollbackSnapshots[restoreIndex].state);
                tile.cellSkinTemperaturesKelvin = std::move(rollbackSnapshots[restoreIndex].cellSkinTemperaturesKelvin);
                tile.localElapsedSeconds = rollbackSnapshots[restoreIndex].localElapsedSeconds;
                tile.completedCanonicalSubsteps = rollbackSnapshots[restoreIndex].completedCanonicalSubsteps;
                tile.lastSimulationClock = rollbackSnapshots[restoreIndex].lastSimulationClock;
                tile.cumulativeLedger = rollbackSnapshots[restoreIndex].cumulativeLedger;
            }
            return std::unexpected(std::move(stepped.error()));
        }
        tileLedgers.push_back(*stepped);
    }

    recordSynchronizedSeamDischarges(store, coupledTiles);
    return aggregateSpatialTileLedgers(tileLedgers);
}

} // namespace derivean::engine::surfaceFlowPatch
