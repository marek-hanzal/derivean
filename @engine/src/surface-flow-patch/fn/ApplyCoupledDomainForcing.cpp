#include "surface-flow-patch/fn/AdvanceCoupledDomainOperators.hpp"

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

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] double computeDomainBoussinesqReferenceTemperatureKelvin(
    const simulation::surfaceFlow::SurfaceFlowState& coupledState) noexcept {
    double minimumTemperature = std::numeric_limits<double>::max();
    double maximumTemperature = 0.0;
    world::CompensatedSum temperatureSum{};
    std::size_t wetCount = 0U;
    for (const auto& cell : coupledState.cells) {
        if (cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters &&
            std::isfinite(cell.temperatureKelvin) && cell.temperatureKelvin > 0.0) {
            minimumTemperature = std::min(minimumTemperature, cell.temperatureKelvin);
            maximumTemperature = std::max(maximumTemperature, cell.temperatureKelvin);
            world::accumulate(temperatureSum, cell.temperatureKelvin);
            ++wetCount;
        }
    }
    if (wetCount == 0U || minimumTemperature == maximumTemperature) {
        return 0.0;
    }
    return world::combined(temperatureSum) / static_cast<double>(wetCount);
}

} // namespace

void applyCoupledDomainAstronomicalForcing(std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                           const CoupledSurfaceFlowDomainLayout& layout,
                                           const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
                                           simulation::surfaceFlow::SurfaceFlowState& coupledState,
                                           const LocalAstronomicalTidalForcing& forcing,
                                           std::span<const std::uint8_t> tileConsumedDeferredBorderMasks,
                                           core::WorkQueue* workQueue) {
    if (coupledTiles.empty()) {
        return;
    }
    const std::size_t tileCount = coupledTiles.size();
    const std::uint32_t side = layout.gridSideCells;
    const double referenceTemperatureKelvin = computeDomainBoussinesqReferenceTemperatureKelvin(coupledState);

    const auto evaluateTile = [&](std::size_t tileIndex) noexcept {
        const auto& tile = *coupledTiles[tileIndex];
        const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
        const std::size_t edgeOffset = tileIndex * layout.internalEdgesPerTile;
        const std::span<const double> liveInternalDischarges(
            coupledState.edgeUnitDischargesSquareMetersPerSecond.data() + edgeOffset, layout.internalEdgesPerTile);

        for (std::uint32_t row = 0U; row < side; ++row) {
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
                if (referenceTemperatureKelvin > 0.0 &&
                    cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters &&
                    localIndex < tile.cellThermalExpansivitiesPerKelvin.size() &&
                    tile.cellThermalExpansivitiesPerKelvin[localIndex] > 0.0) {
                    baroclinicPotential = -0.5 * cell.gravityMetersPerSecondSquared * cell.mobileDepthMeters *
                                          tile.cellThermalExpansivitiesPerKelvin[localIndex] *
                                          (cell.temperatureKelvin - referenceTemperatureKelvin);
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
                    coupledGraph.cellAreasSquareMeters[globalIndex], cell, openSides);
            }
        }
    };

    if (workQueue == nullptr || tileCount <= 1U) {
        for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
            evaluateTile(tileIndex);
        }
    } else {
        workQueue->runBatch(tileCount, evaluateTile);
    }
}

} // namespace derivean::engine::surfaceFlowPatch
