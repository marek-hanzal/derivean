// Cohesive single-tile LocalSurfaceFlowPatch initializer (308 lines): binds authoritative mantle column properties,
// unified L_surface elevation, skin temperature, EOS albedo, open-boundary geometry, and initial tidal discharges.
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"
#include "surface-flow-patch/fn/BuildWorldSurfaceFlowTileGraph.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>
#include <map>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

using namespace simulation::surfaceFlow;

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

} // namespace

void initializeLocalSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const planetRun::Snapshot& planetSnapshot, glm::dvec3 centerDirectionUnit,
    const simulation::time::SimulationClock& initialClock,
    std::shared_ptr<const simulation::surfaceFlow::SurfaceFlowGraph> sharedGraph, std::uint64_t explicitPatchRevision,
    bool publishInitialSnapshot, bool populateBaseOverlay,
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler* sharedElevationSampler) {
    resetPatchToInactive(patch);
    const auto* columns = planetSnapshot.columns();
    if (columns == nullptr || !columns->grid) {
        return;
    }

    const auto& grid = *columns->grid;
    const double radiusMeters = planetSnapshot.reference.meanSurfaceRadiusMeters;
    const double directionLength = glm::length(centerDirectionUnit);
    if (grid.totalCellCount == 0U || !std::isfinite(radiusMeters) || !(radiusMeters > 0.0) ||
        !std::isfinite(directionLength) || !(directionLength > 0.0)) {
        return;
    }

    const std::uint32_t side = defaultLocalFlowGridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    const double spacing = defaultLocalFlowCellSpacingMeters;
    const double tileStrideMeters = static_cast<double>(side) * spacing;
    const double halfExtent = 0.5 * tileStrideMeters;
    const bool isCanonicalWorldTile = patch.tileKey.sourceRunIdentity != 0U;

    patch.planetSeed = planetSnapshot.planetSeed;
    patch.sourceRunIdentity = planetSnapshot.runIdentity;
    patch.sourceMatterRevision = columns->revision;
    patch.planetRadiusMeters = radiusMeters;
    const bool atmosphereActive = columns->parameters.enableAtmosphere &&
                                  std::isfinite(columns->atmosphere.surfacePressurePascals) &&
                                  columns->atmosphere.surfacePressurePascals > 0.0;
    patch.greenhouseBlanketingFactor =
        (atmosphereActive && std::isfinite(columns->atmosphere.greenhouseBlanketingFactor))
            ? std::max(columns->atmosphere.greenhouseBlanketingFactor, 1.0)
            : 1.0;
    simulation::astronomy::PlanetaryOrbitConfiguration patchOrbit =
        simulation::astronomy::makeInitialOrbitConfiguration();
    if (std::isfinite(columns->parameters.presentSolarConstantWattsPerSquareMeter)) {
        const double solarConstant = std::max(0.0, columns->parameters.presentSolarConstantWattsPerSquareMeter);
        patchOrbit.presentSolarConstantWattsPerSquareMeter = solarConstant;
        patchOrbit.enableSolarInsolation = solarConstant > 0.0;
    }
    patchOrbit.astronomySeed = planetSnapshot.planetSeed != 0U ? planetSnapshot.planetSeed : columns->parameters.seed;
    patch.orbitConfiguration = patchOrbit;
    patch.gridSideCells = side;
    patch.cellSpacingMeters = spacing;
    patch.edgeBlendMarginMeters = defaultLocalFlowEdgeBlendMarginMeters;
    patch.usesCubeFaceLattice = isCanonicalWorldTile;
    patch.centerDirectionUnit = centerDirectionUnit / directionLength;
    if (isCanonicalWorldTile) {
        buildCanonicalWorldTileTangentFrame(patch.tileKey, patch.centerDirectionUnit, patch.eastAxisUnit,
                                            patch.southAxisUnit);
    } else {
        buildCanonicalLocalTangentFrame(patch.centerDirectionUnit, patch.eastAxisUnit, patch.southAxisUnit);
    }

    std::vector<std::uint32_t> overlappingColumns;
    collectOverlappingPatchColumns(grid, patch, overlappingColumns);
    if (overlappingColumns.empty()) {
        return;
    }

    std::map<std::uint32_t, AuthoritativeFlowColumnData> columnCache;
    bool anyOverlappingLiquid = false;
    for (const std::uint32_t columnIndex : overlappingColumns) {
        auto iterator = columnCache.find(columnIndex);
        if (iterator == columnCache.end()) {
            iterator =
                columnCache.emplace(columnIndex, readAuthoritativeFlowColumnData(planetSnapshot, columnIndex)).first;
        }
        if (!iterator->second.valid) {
            return;
        }
        anyOverlappingLiquid = anyOverlappingLiquid || (iterator->second.availableLiquidDepthMeters > 0.0);
    }
    surfaceExplorer::UnifiedAuthoritativeElevationSampler ownedElevationSampler{};
    const auto& authoritativeElevation =
        sharedElevationSampler != nullptr
            ? *sharedElevationSampler
            : (ownedElevationSampler = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(planetSnapshot));
    if (!anyOverlappingLiquid && overlappingColumns.size() == 3U) {
        return;
    }

    if (isCanonicalWorldTile) {
        auto builtWorldGraph = buildWorldSurfaceFlowTileGraph(patch.tileKey, side, radiusMeters, tileStrideMeters);
        if (!builtWorldGraph) {
            return;
        }
        patch.sharedGraph = std::make_shared<const SurfaceFlowGraph>(std::move(*builtWorldGraph));
    } else if (sharedGraph && sharedGraph->cellAreasSquareMeters.size() == cellCount) {
        patch.sharedGraph = std::move(sharedGraph);
    } else if (!patch.sharedGraph || patch.sharedGraph->cellAreasSquareMeters.size() != cellCount) {
        auto builtGraph = buildRegularGridSurfaceFlowGraph(side, side, spacing);
        if (!builtGraph) {
            return;
        }
        patch.sharedGraph = std::make_shared<const SurfaceFlowGraph>(std::move(*builtGraph));
    }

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
        const double localSouth = (static_cast<double>(row) + 0.5) * spacing - halfExtent;
        for (std::uint32_t column = 0U; column < side; ++column) {
            const double localEast = (static_cast<double>(column) + 0.5) * spacing - halfExtent;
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
                return;
            }
            applyAuthoritativeElevationAndCascadeMeltToFlowColumn(
                authoritativeElevation, direction, authoritativeElevationHint, interpolated, &planetSnapshot);
            const InitialMobileLayerSample mobileLayer = evaluateInitialMobileLayerSample(interpolated);
            const bool isWetCell = mobileLayer.mobileDepthMeters > defaultWettingThresholdMeters;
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

    if (!(maximumMobileDepth > defaultWettingThresholdMeters)) {
        resetPatchToInactive(patch);
        return;
    }

    patch.wetCellCount = wetCellCount;

    patch.maximumLiquidFractionInPatch = maximumLiquidFraction;
    patch.surfaceGravityMetersPerSecondSquared = world::combined(gravitySum) / static_cast<double>(cellCount);
    patch.meanAvailableLiquidDepthMeters = world::combined(availableLiquidDepthSum) / static_cast<double>(cellCount);
    patch.completedCanonicalSubsteps = 0U;
    patch.lastSimulationClock = initialClock;
    patch.solverConfiguration = SurfaceFlowConfiguration{
        .minimumSurfaceThermalSkinMeters = defaultSurfaceThermalSkinMeters,
        .conjugateGradientRelativeTolerance = 1.0e-9,
        .maximumConjugateGradientIterations = 128U,
        .coolDryBedSurface = true,
    };
    initializePatchPlanetaryEdgeDischarges(patch, initialClock);
    applyPatchAstronomicalForcing(patch, initialClock);

    patch.hasActiveMobileFlow = true;
    patch.quiescentAmbientReference = buildQuiescentAmbientOceanReference(patch);
    markCommittedTileStateDigest(patch);
    if (isCanonicalWorldTile && populateBaseOverlay) {
        static_cast<void>(populateNeighborhoodBaseOverlay(patch, planetSnapshot, columnCache, &authoritativeElevation));
    }
    if (publishInitialSnapshot) {
        patch.snapshot = publishLocalSurfaceFlowSnapshot(patch, explicitPatchRevision);
    }
}

} // namespace derivean::engine::surfaceFlowPatch
