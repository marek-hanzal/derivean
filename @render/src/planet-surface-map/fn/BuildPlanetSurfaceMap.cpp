// Cohesive orbital globe & flat-map builder (~435 lines): reuses cached AuthoritativeCrustalReliefData and
// parallelizes mantle column extraction, 163,842-cell macro-crater/albedo/heat-flux evaluation, relief gradients,
// coarse exposure grid, and either all 17 diagnostic layers + 4 vector overlays or active-only overlays during live
// stepping.
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-surface-map/fn/BuildCoarseOrbitalExposureGrid.hpp"
#include "planet-surface-map/fn/ComputeGlobeReliefGradients.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"
#include "surface-relief/fn/BuildDiagnosticVectorOverlays.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "thermal-globe/fn/PackGlobeVoronoiTopology.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <mutex>
#include <span>
#include <thread>
#include <utility>
#include <vector>

namespace derivean::render::world {
namespace {

constexpr std::size_t surfaceMapCellChunkSize = 2048U;
constexpr std::size_t surfaceMapMantleChunkSize = 512U;
constexpr std::size_t parallelSurfaceMapMinimumCells = 16384U;

[[nodiscard]] std::size_t computeSurfaceMapSharedWorkerCount() noexcept {
    const auto hardwareConcurrency = static_cast<std::size_t>(std::thread::hardware_concurrency());
    return std::clamp<std::size_t>(hardwareConcurrency / 2U, 2U, 6U);
}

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
                                                              const PlanetSurfaceMapBuildOptions& buildOptions) {
    if (!engine::surfaceExplorer::hasValidSurfaceSnapshot(snapshot)) {
        return nullptr;
    }

    static std::mutex sharedQueueMutex;
    static core::WorkQueue sharedQueue{computeSurfaceMapSharedWorkerCount()};
    std::unique_lock<std::mutex> sharedQueueLock;
    core::WorkQueue* activeWorkQueue = workQueue;
    const auto* crustalPreview = engine::surfaceExplorer::findAuthoritativeCrustalSurfaceState(snapshot);
    const std::size_t estimatedCellCount =
        crustalPreview != nullptr ? crustalPreview->cellCount : snapshot.sample->matter->grid->totalCellCount;
    if (activeWorkQueue == nullptr && estimatedCellCount >= parallelSurfaceMapMinimumCells) {
        sharedQueueLock = std::unique_lock<std::mutex>(sharedQueueMutex, std::try_to_lock);
        if (sharedQueueLock.owns_lock()) {
            activeWorkQueue = &sharedQueue;
        }
    }

    const auto extractedShared =
        engine::surfaceExplorer::acquireAuthoritativeCrustalReliefData(snapshot, activeWorkQueue);
    if (!extractedShared || !extractedShared->surfaceGrid || extractedShared->surfaceGrid->totalCellCount == 0U) {
        return nullptr;
    }
    const auto& extracted = *extractedShared;

    const auto& matter = *snapshot.sample->matter;
    const auto& fields = *matter.fields;
    const auto& mantleGrid = *matter.grid;
    const auto& surfaceGrid = *extracted.surfaceGrid;
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::uint32_t mantleColumnCount = mantleGrid.totalCellCount;

    auto surfaceMap = std::make_shared<PlanetSurfaceMap>();
    surfaceMap->grid = extracted.surfaceGrid;
    surfaceMap->packedTopology = acquirePackedGlobeVoronoiTopology(extracted.surfaceGrid);
    surfaceMap->visualRevision = fields.revision;
    surfaceMap->meanSurfaceRadiusMeters = extracted.meanSurfaceRadiusMeters;
    surfaceMap->surfaceAtmosphericPressureScale = 0.0;
    surfaceMap->naturalAlbedoAndTemperature.resize(cellCount);

    std::vector<double> temperatures(cellCount);
    std::vector<double> surfaceHeatFluxesWattsPerSquareMeter(cellCount);
    std::vector<double> ironFractions(cellCount);
    std::vector<double> pressuresGigapascals(cellCount);
    std::vector<double> densities(cellCount);
    std::vector<double> liquidFractions(cellCount);
    std::vector<double> gravities(cellCount);

    std::vector<engine::surfaceExplorer::SurfaceColumnProperties> mantleProperties(mantleColumnCount);
    const std::size_t mantleChunkCount =
        (static_cast<std::size_t>(mantleColumnCount) + surfaceMapMantleChunkSize - 1U) / surfaceMapMantleChunkSize;
    runSurfaceMapTasks(activeWorkQueue, mantleChunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * surfaceMapMantleChunkSize);
        const std::uint32_t endColumn = std::min<std::uint32_t>(
            mantleColumnCount, beginColumn + static_cast<std::uint32_t>(surfaceMapMantleChunkSize));
        for (std::uint32_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            mantleProperties[columnIndex] = engine::surfaceExplorer::readSurfaceColumnProperties(snapshot, columnIndex);
        }
    });

    const bool mapFromMantle = extracted.usesCrustalSurfaceGrid && extracted.mantleMapping != nullptr &&
                               extracted.mantleMapping->surfaceCellCount == cellCount &&
                               extracted.mantleMapping->mantleColumnCount == mantleColumnCount;
    const bool hasOrbitalMacroImpacts = extracted.impactCatalog != nullptr && extracted.impactSpatialIndex != nullptr &&
                                        extracted.impactSpatialIndex->hasAnyActiveCraters &&
                                        !extracted.impactCatalog->macroCraters.empty();
    const bool hasStratigraphy =
        extracted.cellStratigraphy.size() == cellCount && extracted.cellPlasticDamages.size() == cellCount;
    std::vector<double> orbitalElevationsMeters;
    if (hasOrbitalMacroImpacts) {
        orbitalElevationsMeters.resize(cellCount);
    }

    const auto* authoritativeCrustal = extracted.crustalSurface.get();
    const bool hasSurfaceFluidHeatFlux =
        authoritativeCrustal != nullptr &&
        authoritativeCrustal->surfaceFluidHeatFluxWattsPerSquareMeter.size() == cellCount;

    const std::size_t cellChunkCount =
        (static_cast<std::size_t>(cellCount) + surfaceMapCellChunkSize - 1U) / surfaceMapCellChunkSize;
    std::vector<double> chunkWeightedTemperatureSums(cellChunkCount, 0.0);
    std::vector<double> chunkSolidAngleSums(cellChunkCount, 0.0);

    runSurfaceMapTasks(activeWorkQueue, cellChunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * surfaceMapCellChunkSize);
        const std::uint32_t endCell =
            std::min<std::uint32_t>(cellCount, beginCell + static_cast<std::uint32_t>(surfaceMapCellChunkSize));
        double localWeightedTemperatureSum = 0.0;
        double localSolidAngleSum = 0.0;

        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double skinTemperatureKelvin = extracted.cellSurfaceTemperaturesKelvin[cellIndex];
            temperatures[cellIndex] = skinTemperatureKelvin;
            glm::vec3 cellAlbedo = extracted.cellTopMatteAlbedosRgb[cellIndex];
            if (hasOrbitalMacroImpacts) {
                const auto impactSample = simulation::crustalImpacts::evaluateMacroImpactCratersAtDirection(
                    *extracted.impactCatalog, *extracted.impactSpatialIndex, surfaceGrid.cellDirections[cellIndex],
                    cellIndex, 25'000.0);
                orbitalElevationsMeters[cellIndex] =
                    extracted.cellElevationsMeters[cellIndex] + impactSample.elevationDeltaMeters;
                if (hasStratigraphy &&
                    (impactSample.excavationDepthMeters > 0.0 || impactSample.ejectaThicknessMeters > 0.0 ||
                     impactSample.brecciaDamageBoost > 0.0)) {
                    const float combinedDamage = static_cast<float>(
                        std::clamp(static_cast<double>(extracted.cellPlasticDamages[cellIndex]) +
                                       impactSample.brecciaDamageBoost *
                                           (1.0 - static_cast<double>(extracted.cellPlasticDamages[cellIndex])),
                                   0.0, 1.0));
                    const auto& strata = extracted.cellStratigraphy[cellIndex];
                    std::array<glm::vec3, engine::surfaceExplorer::surfaceStratigraphyLayerCount> modulatedBands{};
                    for (std::size_t slot = 0U; slot < modulatedBands.size(); ++slot) {
                        modulatedBands[slot] = engine::surfaceExplorer::modulateStratumMatteAlbedoRgb(
                            strata.layerMatteAlbedosRgb[slot], combinedDamage,
                            static_cast<float>(skinTemperatureKelvin));
                    }
                    cellAlbedo = engine::surfaceExplorer::evaluateStratigraphicAlbedoAtExhumationDepth(
                        strata.upperLayerThicknessesMeters, modulatedBands, impactSample.excavationDepthMeters);
                    if (impactSample.ejectaThicknessMeters > 0.0) {
                        const double ejectaOpacity =
                            -std::expm1(-std::min(impactSample.ejectaThicknessMeters / 8.0, 24.0));
                        const glm::vec3 ejectaAlbedo =
                            engine::surfaceExplorer::evaluateStratigraphicAlbedoAtExhumationDepth(
                                strata.upperLayerThicknessesMeters, modulatedBands,
                                impactSample.excavatedEjectaStrataDepthMeters);
                        cellAlbedo = glm::mix(cellAlbedo, ejectaAlbedo, static_cast<float>(ejectaOpacity));
                    }
                }
            }
            surfaceMap->naturalAlbedoAndTemperature[cellIndex] =
                glm::vec4{cellAlbedo, static_cast<float>(skinTemperatureKelvin)};

            double surfaceEmissivity = 0.92;
            if (mapFromMantle) {
                const auto& stencilColumns = extracted.mantleMapping->barycentricMantleColumns[cellIndex];
                const auto& stencilWeights = extracted.mantleMapping->barycentricMantleWeights[cellIndex];
                double iron = 0.0;
                double pressure = 0.0;
                double density = 0.0;
                double liquid = 0.0;
                double gravity = 0.0;
                double emissivity = 0.0;
                for (std::size_t corner = 0U; corner < 3U; ++corner) {
                    const auto& properties = mantleProperties[stencilColumns[corner]];
                    const double weight = stencilWeights[corner];
                    iron += weight * properties.ironFraction;
                    pressure += weight * properties.pressureGigapascals;
                    density += weight * properties.densityKilogramsPerCubicMeter;
                    liquid += weight * properties.liquidFraction;
                    gravity += weight * properties.gravityMetersPerSecondSquared;
                    emissivity += weight * properties.surfaceThermalEmissivity;
                }
                ironFractions[cellIndex] = iron;
                pressuresGigapascals[cellIndex] = pressure;
                densities[cellIndex] = density;
                liquidFractions[cellIndex] = liquid;
                gravities[cellIndex] = gravity;
                surfaceEmissivity = std::clamp(emissivity, 0.05, 1.0);
            } else {
                const auto& properties = mantleProperties[cellIndex];
                ironFractions[cellIndex] = properties.ironFraction;
                pressuresGigapascals[cellIndex] = properties.pressureGigapascals;
                densities[cellIndex] = properties.densityKilogramsPerCubicMeter;
                liquidFractions[cellIndex] = properties.liquidFraction;
                gravities[cellIndex] = properties.gravityMetersPerSecondSquared;
                surfaceEmissivity = properties.surfaceThermalEmissivity;
            }

            // Authoritative outgoing surface heat flux [W/m^2]: Stefan-Boltzmann radiative output from the
            // outer radiating skin temperature (which already incorporates emplaced surface-fluid flux in
            // ThinShellLinearAlgebra without double-counting), bounded below by explicit surfaceFluidHeatFlux.
            const double safeSkinKelvin =
                (std::isfinite(skinTemperatureKelvin) && skinTemperatureKelvin > 0.0) ? skinTemperatureKelvin : 0.0;
            const double temperatureSquared = safeSkinKelvin * safeSkinKelvin;
            const double radiativeFluxWattsPerSquareMeter =
                surfaceEmissivity * simulation::material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                (temperatureSquared * temperatureSquared);
            const double surfaceFluidFluxWattsPerSquareMeter =
                (hasSurfaceFluidHeatFlux &&
                 std::isfinite(authoritativeCrustal->surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex]))
                    ? std::max(0.0, static_cast<double>(
                                        authoritativeCrustal->surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex]))
                    : 0.0;
            surfaceHeatFluxesWattsPerSquareMeter[cellIndex] =
                std::max(radiativeFluxWattsPerSquareMeter, surfaceFluidFluxWattsPerSquareMeter);

            const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            localWeightedTemperatureSum += skinTemperatureKelvin * solidAngle;
            localSolidAngleSum += solidAngle;
        }
        chunkWeightedTemperatureSums[chunkIndex] = localWeightedTemperatureSum;
        chunkSolidAngleSums[chunkIndex] = localSolidAngleSum;
    });

    double weightedTemperatureSum = 0.0;
    double solidAngleSum = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        weightedTemperatureSum += chunkWeightedTemperatureSums[chunkIndex];
        solidAngleSum += chunkSolidAngleSums[chunkIndex];
    }

    const std::span<const double> orbitalElevations = hasOrbitalMacroImpacts
                                                          ? std::span<const double>(orbitalElevationsMeters)
                                                          : std::span<const double>(extracted.cellElevationsMeters);
    surfaceMap->surfaceReliefGradientsAndElevations = computeGlobeReliefGradients(
        surfaceGrid, surfaceMap->meanSurfaceRadiusMeters, orbitalElevations, activeWorkQueue);
    surfaceMap->coarseExposureLongitudeBins = orbitalExposureGridLongitudeBins;
    surfaceMap->coarseExposureSineLatitudeBins = orbitalExposureGridSineLatitudeBins;
    surfaceMap->coarseExposureLuminanceGrid =
        buildCoarseOrbitalExposureGrid(surfaceGrid, surfaceMap->naturalAlbedoAndTemperature, activeWorkQueue);

    const auto* authoritativeTectonicSurface = snapshot.tectonicSurface.get();
    const auto* activeMantleMapping = mapFromMantle ? extracted.mantleMapping.get() : nullptr;

    surfaceMap->meanSurfaceTemperatureKelvin = solidAngleSum > 0.0 ? (weightedTemperatureSum / solidAngleSum) : 1350.0;
    static std::atomic<std::uint64_t> nextSurfaceMapBuildSerial{1U};
    surfaceMap->buildSerial = nextSurfaceMapBuildSerial.fetch_add(1U, std::memory_order_relaxed);
    surfaceMap->allDiagnosticLayersBuilt = buildOptions.buildAllDiagnosticLayers;
    using engine::camera::OrbitalDiagnosticOverlayMode;
    using engine::camera::VectorOverlayMode;
    using engine::surfaceExplorer::ScalarDiagnosticPalette;

    const auto buildDiagnosticLayerByIndex = [&](std::size_t layerIndex) {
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
                "Surface atmospheric pressure", "GPa", pressuresGigapascals, ScalarDiagnosticPalette::Pressure);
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
            surfaceMap->elevationLayer = engine::surfaceExplorer::buildElevationDiagnosticLayer(orbitalElevations);
            break;
        case 7U:
            surfaceMap->crustalMotionLayer =
                engine::surfaceExplorer::buildCrustalMotionDiagnosticLayer(authoritativeCrustal, cellCount);
            break;
        case 8U:
            surfaceMap->crustalStrainLayer =
                engine::surfaceExplorer::buildCrustalStrainDiagnosticLayer(authoritativeCrustal, cellCount);
            break;
        case 9U:
            surfaceMap->heatFluxLayer =
                engine::surfaceExplorer::buildHeatFluxDiagnosticLayer(surfaceHeatFluxesWattsPerSquareMeter);
            break;
        case 10U:
            surfaceMap->lowerCrustBasaltLayer =
                engine::surfaceExplorer::buildLowerCrustBasaltDiagnosticLayer(authoritativeCrustal, cellCount);
            break;
        case 11U:
            surfaceMap->upperCrustFelsicLayer =
                engine::surfaceExplorer::buildUpperCrustFelsicDiagnosticLayer(authoritativeCrustal, cellCount);
            break;
        case 12U:
            surfaceMap->thermalLithosphereLayer =
                engine::surfaceExplorer::buildThermalLithosphereDiagnosticLayer(authoritativeCrustal, cellCount);
            break;
        case 13U:
            surfaceMap->plasticDamageLayer =
                engine::surfaceExplorer::buildPlasticDamageDiagnosticLayer(authoritativeCrustal, cellCount);
            break;
        case 14U:
            surfaceMap->cratonicKeelLayer =
                engine::surfaceExplorer::buildCratonicKeelDiagnosticLayer(authoritativeCrustal, cellCount);
            break;
        case 15U:
            surfaceMap->slabPullLayer =
                engine::surfaceExplorer::buildSlabPullDiagnosticLayer(authoritativeCrustal, cellCount);
            break;
        case 16U:
            surfaceMap->mantleFlowLayer = engine::surfaceExplorer::buildMantleFlowDiagnosticLayer(
                surfaceGrid, mantleGrid, activeMantleMapping, authoritativeTectonicSurface);
            break;
        default:
            break;
        }
    };

    if (buildOptions.buildAllDiagnosticLayers) {
        runSurfaceMapTasks(activeWorkQueue, 17U, buildDiagnosticLayerByIndex);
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

    // Populate authoritative world-space tangent vector overlays sequentially using chunk-level WorkQueue dispatch
    // (never nesting WorkQueue::runBatch calls) with exact 1T == NT bitwise determinism.
    if (buildOptions.buildAllDiagnosticLayers ||
        buildOptions.activeVectorOverlayMode == VectorOverlayMode::PlateVelocity) {
        surfaceMap->plateVelocityVectors = engine::surfaceExplorer::buildPlateVelocityVectorOverlay(
            surfaceGrid, authoritativeCrustal, activeWorkQueue);
        surfaceMap->builtVectorOverlayMask |= vectorOverlayBuildMaskBit(VectorOverlayMode::PlateVelocity);
    }
    if (buildOptions.buildAllDiagnosticLayers || buildOptions.activeVectorOverlayMode == VectorOverlayMode::SlabPull) {
        surfaceMap->slabPullVectors =
            engine::surfaceExplorer::buildSlabPullVectorOverlay(surfaceGrid, authoritativeCrustal, activeWorkQueue);
        surfaceMap->builtVectorOverlayMask |= vectorOverlayBuildMaskBit(VectorOverlayMode::SlabPull);
    }
    if (buildOptions.buildAllDiagnosticLayers || buildOptions.activeVectorOverlayMode == VectorOverlayMode::RidgePush) {
        surfaceMap->ridgePushVectors = engine::surfaceExplorer::buildRidgePushVectorOverlay(
            surfaceGrid, surfaceMap->meanSurfaceRadiusMeters, authoritativeCrustal, activeWorkQueue);
        surfaceMap->builtVectorOverlayMask |= vectorOverlayBuildMaskBit(VectorOverlayMode::RidgePush);
    }
    if (buildOptions.buildAllDiagnosticLayers ||
        buildOptions.activeVectorOverlayMode == VectorOverlayMode::MantleVelocity) {
        surfaceMap->mantleVelocityVectors = engine::surfaceExplorer::buildMantleVelocityVectorOverlay(
            surfaceGrid, mantleGrid, activeMantleMapping, authoritativeTectonicSurface, activeWorkQueue);
        surfaceMap->builtVectorOverlayMask |= vectorOverlayBuildMaskBit(VectorOverlayMode::MantleVelocity);
    }
    return surfaceMap;
}

} // namespace derivean::render::world
