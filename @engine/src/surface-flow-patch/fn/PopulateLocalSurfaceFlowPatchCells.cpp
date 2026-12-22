#include "surface-flow-patch/fn/PopulateLocalSurfaceFlowPatchCells.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::engine::surfaceFlowPatch {

void resetPatchToInactive(LocalSurfaceFlowPatch& patch) noexcept {
    patch.hasActiveMobileFlow = false;
    patch.hasActiveNeighborhoodFlow = false;
    patch.neighborhoodFluidProbeCompleted = false;
    patch.usesCubeFaceLattice = false;
    patch.hasExternalPhysicalInput = false;
    patch.wetCellCount = 0U;
    patch.lastCommittedStateDigest = 0U;
    patch.quiescentAmbientReference = {};
    patch.maximumLiquidFractionInPatch = 0.0;
    patch.meanAvailableLiquidDepthMeters = 0.0;
    patch.surfaceGravityMetersPerSecondSquared = 0.0;
    patch.greenhouseBlanketingFactor = 1.0;
    patch.orbitConfiguration.reset();
    patch.cellBaseElevationsMeters.clear();
    patch.cellAvailableLiquidDepthsMeters.clear();
    patch.cellInitialBedsMeters.clear();
    patch.cellThermalExpansivitiesPerKelvin.clear();
    patch.cellBoundaryOpenFaceLengthsMeters.clear();
    patch.cellSkinTemperaturesKelvin.clear();
    patch.cellDirectionsUnit.clear();
    patch.cellInitialGlobalTangentVelocitiesMetersPerSecond.clear();
    patch.cellIronFractions.clear();
    patch.cellBaseMatteAlbedosRgb.clear();
    patch.cellInitialSkinTemperaturesKelvin.clear();
    patch.cellInitialBulkTemperaturesKelvin.clear();
    patch.cellOpenBoundaryMask.clear();
    patch.state = {};
    patch.cumulativeLedger = {};
    patch.neighborhoodBaseOverlay = {};
    patch.neighborhoodGatherTable = {};
    patch.coriolisRotationCache = {};
    patch.snapshot.reset();
}

bool populateInitialLocalSurfaceFlowPatchCells(
    LocalSurfaceFlowPatch& patch, const planetRun::Snapshot& planetSnapshot,
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler& authoritativeElevation,
    std::map<std::uint32_t, AuthoritativeFlowColumnData>& columnCache, bool isCanonicalWorldTile,
    double tileStrideMeters, double halfExtentMeters) {
    const std::uint32_t side = patch.gridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    const double spacing = patch.cellSpacingMeters;
    const double radiusMeters = patch.planetRadiusMeters;

    patch.cellBaseElevationsMeters.resize(cellCount);
    patch.cellAvailableLiquidDepthsMeters.resize(cellCount);
    patch.cellInitialBedsMeters.resize(cellCount);
    patch.cellThermalExpansivitiesPerKelvin.resize(cellCount);
    patch.cellBoundaryOpenFaceLengthsMeters.assign(cellCount, 0.0);
    patch.cellSkinTemperaturesKelvin.resize(cellCount);
    patch.cellDirectionsUnit.resize(cellCount);
    patch.cellInitialGlobalTangentVelocitiesMetersPerSecond.resize(cellCount);
    patch.cellIronFractions.resize(cellCount);
    patch.cellBaseMatteAlbedosRgb.resize(cellCount);
    patch.cellInitialSkinTemperaturesKelvin.resize(cellCount);
    patch.cellInitialBulkTemperaturesKelvin.resize(cellCount);
    patch.cellOpenBoundaryMask.assign(cellCount, 0U);
    patch.state.cells.resize(cellCount);
    patch.state.edgeUnitDischargesSquareMetersPerSecond.assign(patch.sharedGraph->edges.size(), 0.0);

    std::uint32_t hint = std::numeric_limits<std::uint32_t>::max();
    std::uint32_t authoritativeElevationHint = std::numeric_limits<std::uint32_t>::max();
    double maximumMobileDepth = 0.0;
    double maximumLiquidFraction = 0.0;
    std::uint32_t wetCellCount = 0U;
    world::CompensatedSum gravitySum{};
    world::CompensatedSum availableLiquidDepthSum{};

    for (std::uint32_t row = 0U; row < side; ++row) {
        const double localSouth = (static_cast<double>(row) + 0.5) * spacing - halfExtentMeters;
        for (std::uint32_t column = 0U; column < side; ++column) {
            const double localEast = (static_cast<double>(column) + 0.5) * spacing - halfExtentMeters;
            const std::size_t index = static_cast<std::size_t>(row) * side + column;
            const glm::dvec3 direction =
                isCanonicalWorldTile
                    ? computeWorldSurfaceFlowTileCellDirection(patch.tileKey, row, column, side, radiusMeters,
                                                               tileStrideMeters)
                    : glm::normalize(patch.centerDirectionUnit + patch.eastAxisUnit * (localEast / radiusMeters) +
                                     patch.southAxisUnit * (localSouth / radiusMeters));

            AuthoritativeFlowColumnData interpolated =
                sampleAuthoritativeFlowColumnAtDirection(planetSnapshot, direction, hint, columnCache);
            if (!interpolated.valid) {
                resetPatchToInactive(patch);
                return false;
            }
            applyAuthoritativeElevationAndCascadeMeltToFlowColumn(
                authoritativeElevation, direction, authoritativeElevationHint, interpolated, &planetSnapshot);
            const InitialMobileLayerSample mobileLayer = evaluateInitialMobileLayerSample(interpolated);
            const bool isWetCell =
                mobileLayer.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters;
            const double bedElevation = interpolated.elevationMeters - mobileLayer.mobileDepthMeters;
            const double initialSkinTemperatureKelvin =
                (std::isfinite(interpolated.surfaceSkinTemperatureKelvin) &&
                 interpolated.surfaceSkinTemperatureKelvin > 0.0)
                    ? std::clamp(interpolated.surfaceSkinTemperatureKelvin, 1.0, mobileLayer.temperatureKelvin)
                    : mobileLayer.temperatureKelvin;
            // Dry solid-rock cells on partially molten locked-mush crust must initialize at their authoritative
            // cold surface skin temperature (not deep subsurface mantle temperature) so dry tiles never ignite.
            const double initialCellTemperatureKelvin =
                isWetCell ? mobileLayer.temperatureKelvin : initialSkinTemperatureKelvin;
            const double initialCellLiquidFraction = isWetCell ? mobileLayer.liquidMassFraction : 0.0;

            patch.cellBaseElevationsMeters[index] = interpolated.elevationMeters;
            patch.cellAvailableLiquidDepthsMeters[index] = interpolated.availableLiquidDepthMeters;
            patch.cellInitialBedsMeters[index] = bedElevation;
            patch.cellThermalExpansivitiesPerKelvin[index] = interpolated.thermalExpansivityPerKelvin;
            patch.cellDirectionsUnit[index] = direction;
            patch.cellInitialGlobalTangentVelocitiesMetersPerSecond[index] =
                interpolated.globalTangentVelocityMetersPerSecond;
            patch.cellIronFractions[index] = static_cast<float>(interpolated.ironFraction);
            patch.cellBaseMatteAlbedosRgb[index] = interpolated.matteAlbedoRgb;
            patch.cellInitialSkinTemperaturesKelvin[index] = static_cast<float>(initialSkinTemperatureKelvin);
            patch.cellInitialBulkTemperaturesKelvin[index] = static_cast<float>(initialCellTemperatureKelvin);

            const std::uint32_t rimDistance = std::min({row, side - 1U - row, column, side - 1U - column});
            const bool isOpenBoundary =
                rimDistance < defaultLocalFlowOpenBoundaryWidthCells &&
                mobileLayer.mobileDepthMeters > defaultLocalFlowOpenBoundaryMinimumDepthMeters &&
                mobileLayer.liquidMassFraction >= interpolated.mixture.meltPercolationThreshold;
            patch.cellOpenBoundaryMask[index] = isOpenBoundary ? 1U : 0U;
            if (isOpenBoundary) {
                patch.cellBoundaryOpenFaceLengthsMeters[index] =
                    computeTileRimOpenFaceLengthMeters(*patch.sharedGraph, row, column, side);
            }

            auto cellState =
                buildInitialSurfaceFlowCellState(interpolated, bedElevation, mobileLayer.mobileDepthMeters,
                                                 initialCellTemperatureKelvin, initialCellLiquidFraction, 0.0);
            if (!isWetCell) {
                cellState.substrateTemperatureKelvin = initialSkinTemperatureKelvin;
                cellState.substrateConductanceWattsPerSquareMeterKelvin = 0.0;
                cellState.boundaryTemperatureKelvin = initialSkinTemperatureKelvin;
            } else {
                ++wetCellCount;
            }
            patch.state.cells[index] = cellState;
            patch.cellSkinTemperaturesKelvin[index] = initialSkinTemperatureKelvin;

            maximumMobileDepth = std::max(maximumMobileDepth, mobileLayer.mobileDepthMeters);
            maximumLiquidFraction = std::max(maximumLiquidFraction, initialCellLiquidFraction);
            world::accumulate(gravitySum, interpolated.gravityMetersPerSecondSquared);
            world::accumulate(availableLiquidDepthSum, interpolated.availableLiquidDepthMeters);
        }
    }

    if (!(maximumMobileDepth > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
        resetPatchToInactive(patch);
        return false;
    }

    patch.wetCellCount = wetCellCount;
    patch.maximumLiquidFractionInPatch = maximumLiquidFraction;
    patch.surfaceGravityMetersPerSecondSquared = world::combined(gravitySum) / static_cast<double>(cellCount);
    patch.meanAvailableLiquidDepthMeters = world::combined(availableLiquidDepthSum) / static_cast<double>(cellCount);
    return true;
}

} // namespace derivean::engine::surfaceFlowPatch
