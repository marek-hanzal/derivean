// Cohesive orbital globe & flat-map builder (~354 lines) directly from 2D specialized PlanetColumns.
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-surface-map/fn/BuildCoarseOrbitalExposureGrid.hpp"
#include "planet-surface-map/fn/ComputeGlobeReliefGradients.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"
#include "surface-relief/fn/BuildDiagnosticVectorOverlays.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "thermal-globe/fn/PackGlobeVoronoiTopology.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <glm/vec3.hpp>
#include <mutex>
#include <span>
#include <thread>
#include <utility>
#include <vector>

namespace derivean::render::world {
namespace {

template <typename Callback>
void runSurfaceMapTasks(core::WorkQueue* workQueue, std::size_t taskCount, Callback&& callback) {
    if (workQueue == nullptr || taskCount <= 1U) {
        for (std::size_t taskIndex = 0U; taskIndex < taskCount; ++taskIndex) {
            callback(taskIndex);
        }
        return;
    }
    workQueue->runBatch(taskCount, std::forward<Callback>(callback));
}

} // namespace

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

    const auto extractedShared =
        engine::surfaceExplorer::acquireAuthoritativeCrustalReliefData(snapshot, workQueue, false);
    if (!extractedShared || !extractedShared->surfaceGrid || extractedShared->surfaceGrid->totalCellCount == 0U) {
        return nullptr;
    }
    const auto& extracted = *extractedShared;
    const auto& columns = *snapshot.columns();
    const auto& surfaceGrid = *extracted.surfaceGrid;
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;

    auto surfaceMap = std::make_shared<PlanetSurfaceMap>();
    surfaceMap->grid = extracted.surfaceGrid;
    surfaceMap->packedTopology = acquirePackedGlobeVoronoiTopology(extracted.surfaceGrid);
    surfaceMap->visualRevision = columns.revision;
    surfaceMap->meanSurfaceRadiusMeters = extracted.meanSurfaceRadiusMeters;
    surfaceMap->naturalAlbedoAndTemperature.resize(cellCount);

    using engine::camera::OrbitalDiagnosticOverlayMode;
    using engine::camera::VectorOverlayMode;
    using engine::surfaceExplorer::ScalarDiagnosticPalette;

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

    std::vector<double> temperatures(needTemperatures ? cellCount : 0U, 0.0);
    std::vector<double> surfaceHeatFluxes(needHeatFlux ? cellCount : 0U, 0.0);
    std::vector<double> ironFractions(needIron ? cellCount : 0U, 0.0);
    std::vector<double> pressuresBars(needPressure ? cellCount : 0U, 0.0);
    std::vector<double> densities(needDensity ? cellCount : 0U, 0.0);
    std::vector<double> liquidFractions(needLiquid ? cellCount : 0U, 0.0);
    std::vector<double> gravities(needGravity ? cellCount : 0U, 0.0);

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
                const double skinKelvin = extracted.cellSurfaceTemperaturesKelvin[cellIndex];
                surfaceMap->naturalAlbedoAndTemperature[cellIndex] =
                    glm::vec4{extracted.cellTopMatteAlbedosRgb[cellIndex], static_cast<float>(skinKelvin)};
                if (needTemperatures) {
                    temperatures[cellIndex] = skinKelvin;
                }
                if (needHeatFlux) {
                    surfaceHeatFluxes[cellIndex] = std::max(0.0, columns.surfaceHeatFluxWattsPerSquareMeter[cellIndex]);
                }
                if (needColumnProperties) {
                    const auto properties = engine::surfaceExplorer::readSurfaceColumnProperties(snapshot, cellIndex);
                    if (needIron) {
                        ironFractions[cellIndex] = properties.ironFraction;
                    }
                    if (needPressure) {
                        pressuresBars[cellIndex] = properties.pressureGigapascals * 1.0e4;
                    }
                    if (needDensity) {
                        densities[cellIndex] = properties.densityKilogramsPerCubicMeter;
                    }
                    if (needLiquid) {
                        liquidFractions[cellIndex] = properties.liquidFraction;
                    }
                    if (needGravity) {
                        gravities[cellIndex] = properties.gravityMetersPerSecondSquared;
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

    surfaceMap->surfaceReliefGradientsAndElevations = computeGlobeReliefGradients(
        surfaceGrid, surfaceMap->meanSurfaceRadiusMeters, extracted.cellElevationsMeters, workQueue);
    surfaceMap->coarseExposureLongitudeBins = orbitalExposureGridLongitudeBins;
    surfaceMap->coarseExposureSineLatitudeBins = orbitalExposureGridSineLatitudeBins;
    surfaceMap->coarseExposureLuminanceGrid =
        buildCoarseOrbitalExposureGrid(surfaceGrid, surfaceMap->naturalAlbedoAndTemperature, workQueue);

    static std::atomic<std::uint64_t> nextSurfaceMapBuildSerial{1U};
    surfaceMap->buildSerial = nextSurfaceMapBuildSerial.fetch_add(1U, std::memory_order_relaxed);
    surfaceMap->allDiagnosticLayersBuilt = buildOptions.buildAllDiagnosticLayers;

    const auto buildDiagnosticLayerByIndex = [&](std::size_t layerIndex) {
        if (isCancelled()) {
            return;
        }
        switch (layerIndex) {
        case 0U:
            surfaceMap->temperatureLayer = engine::surfaceExplorer::buildScalarDiagnosticLayer(
                "Temperature", "K", temperatures, ScalarDiagnosticPalette::Thermal);
            break;
        case 1U:
            surfaceMap->ironFractionLayer = engine::surfaceExplorer::buildScalarDiagnosticLayer(
                "Iron fraction", "", ironFractions, ScalarDiagnosticPalette::Mineral);
            break;
        case 2U:
            surfaceMap->pressureLayer = engine::surfaceExplorer::buildScalarDiagnosticLayer(
                "Surface pressure", "bar", pressuresBars, ScalarDiagnosticPalette::Pressure);
            break;
        case 3U:
            surfaceMap->densityLayer = engine::surfaceExplorer::buildScalarDiagnosticLayer(
                "Density", "kg/m^3", densities, ScalarDiagnosticPalette::Mineral);
            break;
        case 4U:
            surfaceMap->liquidFractionLayer = engine::surfaceExplorer::buildScalarDiagnosticLayer(
                "Liquid melt fraction", "", liquidFractions, ScalarDiagnosticPalette::Liquid);
            break;
        case 5U:
            surfaceMap->gravityLayer = engine::surfaceExplorer::buildScalarDiagnosticLayer(
                "Surface gravity", "m/s^2", gravities, ScalarDiagnosticPalette::Pressure);
            break;
        case 6U:
            surfaceMap->elevationLayer =
                engine::surfaceExplorer::buildElevationDiagnosticLayer(extracted.cellElevationsMeters);
            break;
        case 7U:
            surfaceMap->crustalMotionLayer =
                engine::surfaceExplorer::buildCrustalMotionDiagnosticLayer(&columns, cellCount);
            break;
        case 8U:
            surfaceMap->crustalStrainLayer =
                engine::surfaceExplorer::buildCrustalStrainDiagnosticLayer(&columns, cellCount);
            break;
        case 9U:
            surfaceMap->heatFluxLayer = engine::surfaceExplorer::buildHeatFluxDiagnosticLayer(surfaceHeatFluxes);
            break;
        case 10U:
            surfaceMap->lowerCrustBasaltLayer =
                engine::surfaceExplorer::buildLowerCrustBasaltDiagnosticLayer(&columns, cellCount);
            break;
        case 11U:
            surfaceMap->upperCrustFelsicLayer =
                engine::surfaceExplorer::buildUpperCrustFelsicDiagnosticLayer(&columns, cellCount);
            break;
        case 12U:
            surfaceMap->thermalLithosphereLayer =
                engine::surfaceExplorer::buildThermalLithosphereDiagnosticLayer(&columns, cellCount);
            break;
        case 13U:
            surfaceMap->plasticDamageLayer =
                engine::surfaceExplorer::buildPlasticDamageDiagnosticLayer(&columns, cellCount);
            break;
        case 14U:
            surfaceMap->cratonicKeelLayer =
                engine::surfaceExplorer::buildCratonicKeelDiagnosticLayer(&columns, cellCount);
            break;
        case 15U:
            surfaceMap->slabPullLayer = engine::surfaceExplorer::buildSlabPullDiagnosticLayer(&columns, cellCount);
            break;
        case 16U:
            surfaceMap->mantleFlowLayer = engine::surfaceExplorer::buildMantleFlowDiagnosticLayer(&columns, cellCount);
            break;
        default:
            break;
        }
    };

    if (buildOptions.buildAllDiagnosticLayers) {
        runSurfaceMapTasks(workQueue, 17U, buildDiagnosticLayerByIndex);
    } else {
        switch (buildOptions.activeOverlayMode) {
        case OrbitalDiagnosticOverlayMode::NaturalSurface:
            break;
        case OrbitalDiagnosticOverlayMode::Temperature:
            buildDiagnosticLayerByIndex(0U);
            break;
        case OrbitalDiagnosticOverlayMode::IronFraction:
            buildDiagnosticLayerByIndex(1U);
            break;
        case OrbitalDiagnosticOverlayMode::Pressure:
            buildDiagnosticLayerByIndex(2U);
            break;
        case OrbitalDiagnosticOverlayMode::Density:
            buildDiagnosticLayerByIndex(3U);
            break;
        case OrbitalDiagnosticOverlayMode::LiquidFraction:
            buildDiagnosticLayerByIndex(4U);
            break;
        case OrbitalDiagnosticOverlayMode::Gravity:
            buildDiagnosticLayerByIndex(5U);
            break;
        case OrbitalDiagnosticOverlayMode::Elevation:
            buildDiagnosticLayerByIndex(6U);
            break;
        case OrbitalDiagnosticOverlayMode::CrustalMotion:
            buildDiagnosticLayerByIndex(7U);
            break;
        case OrbitalDiagnosticOverlayMode::CrustalStrain:
            buildDiagnosticLayerByIndex(8U);
            break;
        case OrbitalDiagnosticOverlayMode::HeatFlux:
            buildDiagnosticLayerByIndex(9U);
            break;
        case OrbitalDiagnosticOverlayMode::LowerCrustBasalt:
            buildDiagnosticLayerByIndex(10U);
            break;
        case OrbitalDiagnosticOverlayMode::UpperCrustFelsic:
            buildDiagnosticLayerByIndex(11U);
            break;
        case OrbitalDiagnosticOverlayMode::ThermalLithosphere:
            buildDiagnosticLayerByIndex(12U);
            break;
        case OrbitalDiagnosticOverlayMode::PlasticDamage:
            buildDiagnosticLayerByIndex(13U);
            break;
        case OrbitalDiagnosticOverlayMode::CratonicKeel:
            buildDiagnosticLayerByIndex(14U);
            break;
        case OrbitalDiagnosticOverlayMode::SlabPull:
            buildDiagnosticLayerByIndex(15U);
            break;
        case OrbitalDiagnosticOverlayMode::MantleFlow:
            buildDiagnosticLayerByIndex(16U);
            break;
        }
    }

    if (isCancelled()) {
        return nullptr;
    }
    if (buildOptions.buildAllDiagnosticLayers ||
        buildOptions.activeVectorOverlayMode == VectorOverlayMode::PlateVelocity) {
        surfaceMap->plateVelocityVectors =
            engine::surfaceExplorer::buildPlateVelocityVectorOverlay(surfaceGrid, &columns, workQueue);
        surfaceMap->builtVectorOverlayMask |= vectorOverlayBuildMaskBit(VectorOverlayMode::PlateVelocity);
    }
    if (isCancelled()) {
        return nullptr;
    }
    if (buildOptions.buildAllDiagnosticLayers || buildOptions.activeVectorOverlayMode == VectorOverlayMode::SlabPull) {
        surfaceMap->slabPullVectors =
            engine::surfaceExplorer::buildSlabPullVectorOverlay(surfaceGrid, &columns, workQueue);
        surfaceMap->builtVectorOverlayMask |= vectorOverlayBuildMaskBit(VectorOverlayMode::SlabPull);
    }
    if (isCancelled()) {
        return nullptr;
    }
    if (buildOptions.buildAllDiagnosticLayers || buildOptions.activeVectorOverlayMode == VectorOverlayMode::RidgePush) {
        surfaceMap->ridgePushVectors = engine::surfaceExplorer::buildRidgePushVectorOverlay(
            surfaceGrid, surfaceMap->meanSurfaceRadiusMeters, &columns, workQueue);
        surfaceMap->builtVectorOverlayMask |= vectorOverlayBuildMaskBit(VectorOverlayMode::RidgePush);
    }
    if (isCancelled()) {
        return nullptr;
    }
    if (buildOptions.buildAllDiagnosticLayers ||
        buildOptions.activeVectorOverlayMode == VectorOverlayMode::MantleVelocity) {
        surfaceMap->mantleVelocityVectors =
            engine::surfaceExplorer::buildMantleVelocityVectorOverlay(surfaceGrid, &columns, workQueue);
        surfaceMap->builtVectorOverlayMask |= vectorOverlayBuildMaskBit(VectorOverlayMode::MantleVelocity);
    }
    return isCancelled() ? nullptr : surfaceMap;
}

} // namespace derivean::render::world
