#include "surface-flow-patch/fn/AdvanceCoupledDomainOperators.hpp"

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>
#include <span>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

struct alignas(concurrency::cacheLineAlignmentBytes) TileTemperatureStats {
    double minimumTemperature = std::numeric_limits<double>::max();
    double maximumTemperature = 0.0;
    double temperatureSum = 0.0;
    double depthSum = 0.0;
    std::size_t wetCount = 0U;
};

struct DomainBoussinesqReference {
    double referenceTemperatureKelvin = 0.0;
    double referenceDepthMeters = 0.0;
};

[[nodiscard]] DomainBoussinesqReference computeDomainBoussinesqReference(
    const simulation::surfaceFlow::SurfaceFlowState& coupledState, std::size_t tileCount, std::size_t cellsPerTile,
    core::WorkQueue* workQueue) {
    if (tileCount == 0U || cellsPerTile == 0U) {
        return {};
    }
    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    auto tileStats = frameArena::makeFilledArenaVector<TileTemperatureStats>(scratchArena, tileCount);
    const auto scanTile = [&](std::size_t tileIndex) noexcept {
        const std::size_t beginCell = tileIndex * cellsPerTile;
        const std::size_t endCell = std::min(beginCell + cellsPerTile, coupledState.cells.size());
        double minimumTemperature = std::numeric_limits<double>::max();
        double maximumTemperature = 0.0;
        world::CompensatedSum temperatureSum{};
        world::CompensatedSum depthSum{};
        std::size_t wetCount = 0U;
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const auto& cell = coupledState.cells[cellIndex];
            if (cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters &&
                std::isfinite(cell.temperatureKelvin) && cell.temperatureKelvin > 0.0) {
                minimumTemperature = std::min(minimumTemperature, cell.temperatureKelvin);
                maximumTemperature = std::max(maximumTemperature, cell.temperatureKelvin);
                world::accumulate(temperatureSum, cell.temperatureKelvin);
                world::accumulate(depthSum, cell.mobileDepthMeters);
                ++wetCount;
            }
        }
        tileStats[tileIndex] = TileTemperatureStats{
            .minimumTemperature = minimumTemperature,
            .maximumTemperature = maximumTemperature,
            .temperatureSum = world::combined(temperatureSum),
            .depthSum = world::combined(depthSum),
            .wetCount = wetCount,
        };
    };
    if (workQueue == nullptr || tileCount <= 1U) {
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            scanTile(tileIndex);
        }
    } else {
        workQueue->runBatch(tileCount, scanTile);
    }

    double minimumTemperature = std::numeric_limits<double>::max();
    double maximumTemperature = 0.0;
    world::CompensatedSum totalTemperatureSum{};
    world::CompensatedSum totalDepthSum{};
    std::size_t totalWetCount = 0U;
    for (const auto& stats : tileStats) {
        if (stats.wetCount == 0U) {
            continue;
        }
        minimumTemperature = std::min(minimumTemperature, stats.minimumTemperature);
        maximumTemperature = std::max(maximumTemperature, stats.maximumTemperature);
        world::accumulate(totalTemperatureSum, stats.temperatureSum);
        world::accumulate(totalDepthSum, stats.depthSum);
        totalWetCount += stats.wetCount;
    }
    if (totalWetCount == 0U || minimumTemperature == maximumTemperature) {
        return {};
    }
    const double inverseTotalWetCount = 1.0 / static_cast<double>(totalWetCount);
    return DomainBoussinesqReference{
        .referenceTemperatureKelvin = world::combined(totalTemperatureSum) * inverseTotalWetCount,
        .referenceDepthMeters = world::combined(totalDepthSum) * inverseTotalWetCount,
    };
}

} // namespace

void applyCoupledDomainAstronomicalForcing(std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                           const CoupledSurfaceFlowDomainLayout& layout,
                                           const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
                                           simulation::surfaceFlow::SurfaceFlowState& coupledState,
                                           const LocalAstronomicalTidalForcing& forcing,
                                           std::span<const std::uint8_t> tileConsumedDeferredBorderMasks,
                                           core::WorkQueue* workQueue, double elapsedSeconds) {
    if (coupledTiles.empty()) {
        return;
    }
    const std::size_t tileCount = coupledTiles.size();
    const std::uint32_t side = layout.gridSideCells;
    const DomainBoussinesqReference boussinesqReference =
        computeDomainBoussinesqReference(coupledState, tileCount, layout.cellsPerTile, workQueue);

    constexpr std::size_t forcingStripsPerTile = 4U;
    const std::size_t stripsPerTile = side >= forcingStripsPerTile ? forcingStripsPerTile : 1U;
    const std::size_t totalStrips = tileCount * stripsPerTile;
    const auto evaluateStrip = [&](std::size_t stripTaskIndex) noexcept {
        const std::size_t tileIndex = stripTaskIndex / stripsPerTile;
        const std::size_t stripIndex = stripTaskIndex % stripsPerTile;
        const std::uint32_t beginRow = static_cast<std::uint32_t>((stripIndex * side) / stripsPerTile);
        const std::uint32_t endRow = static_cast<std::uint32_t>(((stripIndex + 1U) * side) / stripsPerTile);
        const auto& tile = *coupledTiles[tileIndex];
        const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
        const std::size_t edgeOffset = tileIndex * layout.internalEdgesPerTile;
        const std::span<const double> liveInternalDischarges(
            coupledState.edgeUnitDischargesSquareMetersPerSecond.data() + edgeOffset, layout.internalEdgesPerTile);

        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t localIndex = static_cast<std::size_t>(row) * side + column;
                const std::size_t globalIndex = cellOffset + localIndex;
                auto& cell = coupledState.cells[globalIndex];

                double astronomicalPotential = 0.0;
                double solarIrradiance = 0.0;
                if (tile.enableAstronomicalForcing) {
                    const glm::dvec3 direction = tile.cellDirectionsUnit[localIndex];
                    astronomicalPotential = evaluateAbsoluteTidalPotentialJoulesPerKilogram(forcing, direction);
                    solarIrradiance = forcing.subsolarIrradianceWattsPerSquareMeter *
                                      std::max(0.0, glm::dot(direction, forcing.sunDirectionUnit));
                }

                double baroclinicPotential = 0.0;
                if (boussinesqReference.referenceTemperatureKelvin > 0.0 &&
                    boussinesqReference.referenceDepthMeters > 0.0 &&
                    cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters &&
                    localIndex < tile.cellThermalExpansivitiesPerKelvin.size() &&
                    tile.cellThermalExpansivitiesPerKelvin[localIndex] > 0.0) {
                    baroclinicPotential = -0.5 * cell.gravityMetersPerSecondSquared *
                                          boussinesqReference.referenceDepthMeters *
                                          tile.cellThermalExpansivitiesPerKelvin[localIndex] *
                                          (cell.temperatureKelvin - boussinesqReference.referenceTemperatureKelvin);
                }

                cell.tidalPotentialJoulesPerKilogram = astronomicalPotential + baroclinicPotential;
                cell.solarIrradianceWattsPerSquareMeter = solarIrradiance;

                const std::uint8_t baseOpenSides = layout.cellOpenSidesMasks[globalIndex];
                const std::uint8_t consumedMask = tileIndex < tileConsumedDeferredBorderMasks.size()
                                                      ? tileConsumedDeferredBorderMasks[tileIndex]
                                                      : 0U;
                const std::uint8_t openSides =
                    static_cast<std::uint8_t>(baseOpenSides & ~static_cast<unsigned int>(consumedMask));
                if (openSides == 0U) {
                    cell.boundaryRelaxationRatePerSecond = 0.0;
                    cell.boundaryPrescribedHeadMeters = tile.cellBaseElevationsMeters[localIndex];
                    continue;
                }
                const double openFaceLengthMeters =
                    openSides == baseOpenSides
                        ? layout.cellOpenFaceLengthsMeters[globalIndex]
                        : computeTileRimOpenFaceLengthMeters(*tile.sharedGraph, row, column, side, openSides);
                applyCellOpenBoundaryCharacteristicWithDischarges(
                    tile, liveInternalDischarges, forcing, row, column, openFaceLengthMeters,
                    coupledGraph.cellAreasSquareMeters[globalIndex], cell, openSides, elapsedSeconds);
            }
        }
    };

    if (workQueue == nullptr || totalStrips <= 1U) {
        for (std::size_t stripTaskIndex = 0U; stripTaskIndex < totalStrips; ++stripTaskIndex) {
            evaluateStrip(stripTaskIndex);
        }
    } else {
        workQueue->runBatch(totalStrips, evaluateStrip);
    }
}

} // namespace derivean::engine::surfaceFlowPatch
