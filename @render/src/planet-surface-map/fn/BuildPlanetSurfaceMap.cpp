#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-surface-map/fn/BuildCoarseOrbitalExposureGrid.hpp"
#include "planet-surface-map/fn/ComputeGlobeReliefGradients.hpp"
#include "planet-surface-map/fn/ComputePlanetElevationBounds.hpp"
#include "planet-surface-map/fn/EncodePlanetSurfaceMapLayers.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapScalarBuffers.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "thermal-globe/fn/PackGlobeVisualRecords.hpp"
#include "thermal-globe/fn/PackGlobeVoronoiTopology.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

std::shared_ptr<const PlanetSurfaceMap> buildPlanetSurfaceMap(const engine::planetRun::Snapshot& snapshot,
                                                              core::WorkQueue* workQueue,
                                                              const PlanetSurfaceMapBuildOptions& buildOptions,
                                                              const std::function<bool()>& shouldCancel) {
    const auto isCancelled = [&]() noexcept {
        return static_cast<bool>(shouldCancel) && shouldCancel();
    };
    if (!engine::surfaceExplorer::hasValidSurfaceSnapshot(snapshot) || isCancelled()) {
        return nullptr;
    }

    // During live Deep-Time playback, defer climate/wave/drainage process relief and crater spatial indexing unless
    // the active overlay requires them. On pause or full builds, always include both so inspection and LOD tiles reuse
    // the exact same AuthoritativeCrustalReliefData zero-copy.
    const bool needFullProcessRelief = buildOptionsRequireFullProcessRelief(buildOptions);
    const auto extractedShared = engine::surfaceExplorer::acquireAuthoritativeCrustalReliefData(
        snapshot, workQueue, needFullProcessRelief, needFullProcessRelief);
    if (!extractedShared || !extractedShared->relief.grid || extractedShared->relief.grid->totalCellCount == 0U) {
        return nullptr;
    }
    const auto& extracted = *extractedShared;
    const auto& relief = extracted.relief;
    const auto& columns = *snapshot.columns();
    const auto& surfaceGrid = *relief.grid;
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;

    auto surfaceMap = std::make_shared<PlanetSurfaceMap>();
    surfaceMap->grid = relief.grid;
    surfaceMap->packedTopology = acquirePackedGlobeVoronoiTopology(relief.grid);
    surfaceMap->authoritativeRelief = extractedShared;
    surfaceMap->hasFullProcessRelief = relief.processFields.valid && extracted.hasImpactSpatialIndex;
    surfaceMap->visualRevision = columns.revision;
    surfaceMap->meanSurfaceRadiusMeters = relief.referenceRadiusMeters;
    populatePlanetElevationDatumAndBounds(extracted, *surfaceMap);
    surfaceMap->naturalAlbedoAndTemperature.resize(cellCount);

    using engine::camera::OrbitalDiagnosticOverlayMode;
    const bool buildAll = buildOptions.buildAllDiagnosticLayers;
    const bool needTemperatures =
        buildAll || buildOptions.activeOverlayMode == OrbitalDiagnosticOverlayMode::Temperature;
    const bool needHeatFlux = buildAll || buildOptions.activeOverlayMode == OrbitalDiagnosticOverlayMode::HeatFlux;
    const bool needIron = buildAll || buildOptions.activeOverlayMode == OrbitalDiagnosticOverlayMode::IronFraction;
    const bool needPressure = buildAll || buildOptions.activeOverlayMode == OrbitalDiagnosticOverlayMode::Pressure;
    const bool needDensity = buildAll || buildOptions.activeOverlayMode == OrbitalDiagnosticOverlayMode::Density;
    const bool needLiquid = buildAll || buildOptions.activeOverlayMode == OrbitalDiagnosticOverlayMode::LiquidFraction;
    const bool needGravity = buildAll || buildOptions.activeOverlayMode == OrbitalDiagnosticOverlayMode::Gravity;
    const bool needColumnProperties = needIron || needPressure || needDensity || needLiquid || needGravity;

    PlanetSurfaceMapScalarBuffers scalarBuffers{
        .temperaturesKelvin = std::vector<double>(needTemperatures ? cellCount : 0U, 0.0),
        .surfaceHeatFluxesWattsPerSquareMeter = std::vector<double>(needHeatFlux ? cellCount : 0U, 0.0),
        .ironFractions = std::vector<double>(needIron ? cellCount : 0U, 0.0),
        .pressuresBars = std::vector<double>(needPressure ? cellCount : 0U, 0.0),
        .densitiesKilogramsPerCubicMeter = std::vector<double>(needDensity ? cellCount : 0U, 0.0),
        .liquidFractions = std::vector<double>(needLiquid ? cellCount : 0U, 0.0),
        .gravitiesMetersPerSecondSquared = std::vector<double>(needGravity ? cellCount : 0U, 0.0),
    };

    const std::size_t chunkSize = simulation::planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = simulation::planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    std::array<double, simulation::planetColumns::deterministicStackChunkCapacity> stackWeightedTemperature{};
    std::array<double, simulation::planetColumns::deterministicStackChunkCapacity> stackSolidAngle{};
    std::vector<double> heapWeightedTemperature;
    std::vector<double> heapSolidAngle;
    double* chunkWeightedTemperature = stackWeightedTemperature.data();
    double* chunkSolidAngle = stackSolidAngle.data();
    if (chunkCount > simulation::planetColumns::deterministicStackChunkCapacity) {
        heapWeightedTemperature.assign(chunkCount, 0.0);
        heapSolidAngle.assign(chunkCount, 0.0);
        chunkWeightedTemperature = heapWeightedTemperature.data();
        chunkSolidAngle = heapSolidAngle.data();
    }

    simulation::planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localWeightedTemperature = 0.0;
            double localSolidAngle = 0.0;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const std::uint32_t cellIndex = static_cast<std::uint32_t>(index);
                const double skinKelvin = static_cast<double>(relief.cellSurfaceTemperaturesKelvin[cellIndex]);
                glm::vec3 naturalAlbedo = relief.cellMatteAlbedoRgb[cellIndex];
                if (relief.hasAuthoritativeSurfaceWater) {
                    const double waterDepthMeters =
                        static_cast<double>(relief.hydrosphere.cellWaterDepthMeters[cellIndex]);
                    const double iceFraction =
                        relief.hasAuthoritativeSeaIce
                            ? static_cast<double>(relief.hydrosphere.cellSurfaceIceFraction[cellIndex])
                            : 0.0;
                    naturalAlbedo = engine::surfaceExplorer::evaluateOrbitalWaterAndIceAlbedoRgb(
                        naturalAlbedo, waterDepthMeters, iceFraction, skinKelvin);
                }
                surfaceMap->naturalAlbedoAndTemperature[cellIndex] =
                    glm::vec4{naturalAlbedo, static_cast<float>(skinKelvin)};
                if (needTemperatures) {
                    scalarBuffers.temperaturesKelvin[cellIndex] = skinKelvin;
                }
                if (needHeatFlux) {
                    scalarBuffers.surfaceHeatFluxesWattsPerSquareMeter[cellIndex] =
                        std::max(0.0, columns.surfaceHeatFluxWattsPerSquareMeter[cellIndex]);
                }
                if (needColumnProperties) {
                    const auto properties = engine::surfaceExplorer::readSurfaceColumnProperties(snapshot, cellIndex);
                    if (needIron) {
                        scalarBuffers.ironFractions[cellIndex] = properties.ironFraction;
                    }
                    if (needPressure) {
                        scalarBuffers.pressuresBars[cellIndex] = properties.pressureGigapascals * 1.0e4;
                    }
                    if (needDensity) {
                        scalarBuffers.densitiesKilogramsPerCubicMeter[cellIndex] =
                            properties.densityKilogramsPerCubicMeter;
                    }
                    if (needLiquid) {
                        scalarBuffers.liquidFractions[cellIndex] = properties.liquidFraction;
                    }
                    if (needGravity) {
                        scalarBuffers.gravitiesMetersPerSecondSquared[cellIndex] =
                            properties.gravityMetersPerSecondSquared;
                    }
                }
                const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
                localWeightedTemperature += skinKelvin * solidAngle;
                localSolidAngle += solidAngle;
            }
            chunkWeightedTemperature[chunkIndex] = localWeightedTemperature;
            chunkSolidAngle[chunkIndex] = localSolidAngle;
        });

    double weightedTemperatureSum = 0.0;
    double solidAngleSum = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        weightedTemperatureSum += chunkWeightedTemperature[chunkIndex];
        solidAngleSum += chunkSolidAngle[chunkIndex];
    }
    surfaceMap->meanSurfaceTemperatureKelvin = solidAngleSum > 0.0 ? (weightedTemperatureSum / solidAngleSum) : 288.0;

    if (columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0) {
        surfaceMap->surfaceAtmosphericPressureScale =
            columns.atmosphere.surfacePressurePascals / simulation::columnAtmosphere::standardAtmospherePascals;
        surfaceMap->atmosphericScaleHeightMeters = std::clamp(columns.atmosphere.scaleHeightMeters, 1000.0, 250'000.0);
        surfaceMap->atmosphericOptics = computeAtmosphericOpticalUniformsFromPlanet(
            columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared,
            surfaceMap->meanSurfaceTemperatureKelvin);
    } else {
        surfaceMap->surfaceAtmosphericPressureScale = 0.0;
        surfaceMap->atmosphericScaleHeightMeters = 8400.0;
        surfaceMap->atmosphericOptics = AtmosphericOpticalUniforms{};
    }

    const auto& reliefElevationsForGradients = relief.hasAuthoritativeSurfaceWater
                                                   ? relief.hydrosphere.cellWaterSurfaceElevationMeters
                                                   : relief.cellElevationsMeters;
    surfaceMap->surfaceReliefGradientsAndElevations = computeGlobeReliefGradients(
        surfaceGrid, surfaceMap->meanSurfaceRadiusMeters, reliefElevationsForGradients, workQueue);
    if (relief.hasAuthoritativeSurfaceWater &&
        (buildAll || buildOptions.activeOverlayMode == OrbitalDiagnosticOverlayMode::Elevation)) {
        surfaceMap->bedrockReliefGradientsAndElevations = computeGlobeReliefGradients(
            surfaceGrid, surfaceMap->meanSurfaceRadiusMeters, relief.cellElevationsMeters, workQueue);
    }
    surfaceMap->coarseExposureLongitudeBins = orbitalExposureGridLongitudeBins;
    surfaceMap->coarseExposureSineLatitudeBins = orbitalExposureGridSineLatitudeBins;
    surfaceMap->coarseExposureLuminanceGrid =
        buildCoarseOrbitalExposureGrid(surfaceGrid, surfaceMap->naturalAlbedoAndTemperature, workQueue);

    static std::atomic<std::uint64_t> nextSurfaceMapBuildSerial{1U};
    surfaceMap->buildSerial = nextSurfaceMapBuildSerial.fetch_add(1U, std::memory_order_relaxed);
    surfaceMap->allDiagnosticLayersBuilt = buildOptions.buildAllDiagnosticLayers;

    if (!populatePlanetSurfaceMapDiagnosticLayers(*surfaceMap, columns, extracted, scalarBuffers, buildOptions,
                                                  workQueue, shouldCancel) ||
        isCancelled()) {
        return nullptr;
    }

    auto prePackedVisuals = std::make_shared<PrePackedGlobeVisuals>();
    prePackedVisuals->overlayMode = buildOptions.activeOverlayMode;
    prePackedVisuals->vectorOverlayMode = buildOptions.activeVectorOverlayMode;
    prePackedVisuals->showEdgeOverlay = buildOptions.showEdgeOverlay;
    packGlobeVisualRecords(*surfaceMap, buildOptions.activeOverlayMode, buildOptions.activeVectorOverlayMode,
                           buildOptions.showEdgeOverlay, prePackedVisuals->cellVisuals, prePackedVisuals->edgeOverlays);
    surfaceMap->prePackedVisuals = std::move(prePackedVisuals);
    return surfaceMap;
}

} // namespace derivean::render::world
