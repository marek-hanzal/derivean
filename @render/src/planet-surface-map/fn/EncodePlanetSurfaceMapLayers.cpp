#include "planet-surface-map/fn/EncodePlanetSurfaceMapLayers.hpp"

#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"
#include "surface-relief/fn/BuildDiagnosticVectorOverlays.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>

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

void encodeDiagnosticLayerByIndex(PlanetSurfaceMap& surfaceMap, const simulation::planetColumns::PlanetColumns& columns,
                                  const engine::surfaceExplorer::AuthoritativeCrustalReliefData& extractedRelief,
                                  const PlanetSurfaceMapScalarBuffers& scalarBuffers, std::uint32_t cellCount,
                                  std::size_t layerIndex) {
    using engine::surfaceExplorer::ScalarDiagnosticPalette;
    switch (layerIndex) {
    case 0U:
        surfaceMap.temperatureLayer = engine::surfaceExplorer::buildScalarDiagnosticLayer(
            "Temperature", "K", scalarBuffers.temperaturesKelvin, ScalarDiagnosticPalette::Thermal);
        break;
    case 1U:
        surfaceMap.ironFractionLayer = engine::surfaceExplorer::buildScalarDiagnosticLayer(
            "Iron fraction", "", scalarBuffers.ironFractions, ScalarDiagnosticPalette::Mineral);
        break;
    case 2U:
        surfaceMap.pressureLayer = engine::surfaceExplorer::buildScalarDiagnosticLayer(
            "Surface pressure", "bar", scalarBuffers.pressuresBars, ScalarDiagnosticPalette::Pressure);
        break;
    case 3U:
        surfaceMap.densityLayer = engine::surfaceExplorer::buildScalarDiagnosticLayer(
            "Density", "kg/m^3", scalarBuffers.densitiesKilogramsPerCubicMeter, ScalarDiagnosticPalette::Mineral);
        break;
    case 4U:
        surfaceMap.liquidFractionLayer = engine::surfaceExplorer::buildScalarDiagnosticLayer(
            "Liquid melt fraction", "", scalarBuffers.liquidFractions, ScalarDiagnosticPalette::Liquid);
        break;
    case 5U:
        surfaceMap.gravityLayer = engine::surfaceExplorer::buildScalarDiagnosticLayer(
            "Surface gravity", "m/s^2", scalarBuffers.gravitiesMetersPerSecondSquared,
            ScalarDiagnosticPalette::Pressure);
        break;
    case 6U:
        surfaceMap.elevationLayer =
            engine::surfaceExplorer::buildElevationDiagnosticLayer(extractedRelief.relief.cellElevationsMeters);
        break;
    case 7U:
        surfaceMap.crustalMotionLayer = engine::surfaceExplorer::buildCrustalMotionDiagnosticLayer(&columns, cellCount);
        break;
    case 8U:
        surfaceMap.crustalStrainLayer = engine::surfaceExplorer::buildCrustalStrainDiagnosticLayer(&columns, cellCount);
        break;
    case 9U:
        surfaceMap.heatFluxLayer =
            engine::surfaceExplorer::buildHeatFluxDiagnosticLayer(scalarBuffers.surfaceHeatFluxesWattsPerSquareMeter);
        break;
    case 10U:
        surfaceMap.lowerCrustBasaltLayer =
            engine::surfaceExplorer::buildLowerCrustBasaltDiagnosticLayer(&columns, cellCount);
        break;
    case 11U:
        surfaceMap.upperCrustFelsicLayer =
            engine::surfaceExplorer::buildUpperCrustFelsicDiagnosticLayer(&columns, cellCount);
        break;
    case 12U:
        surfaceMap.thermalLithosphereLayer =
            engine::surfaceExplorer::buildThermalLithosphereDiagnosticLayer(&columns, cellCount);
        break;
    case 13U:
        surfaceMap.plasticDamageLayer = engine::surfaceExplorer::buildPlasticDamageDiagnosticLayer(&columns, cellCount);
        break;
    case 14U:
        surfaceMap.cratonicKeelLayer = engine::surfaceExplorer::buildCratonicKeelDiagnosticLayer(&columns, cellCount);
        break;
    case 15U:
        surfaceMap.slabPullLayer = engine::surfaceExplorer::buildSlabPullDiagnosticLayer(&columns, cellCount);
        break;
    case 16U:
        surfaceMap.mantleFlowLayer = engine::surfaceExplorer::buildMantleFlowDiagnosticLayer(&columns, cellCount);
        break;
    case 17U:
        surfaceMap.waterDepthLayer = engine::surfaceExplorer::buildWaterDepthDiagnosticLayer(&columns, cellCount);
        break;
    case 18U:
        surfaceMap.seaIceLayer = engine::surfaceExplorer::buildSeaIceDiagnosticLayer(&columns, cellCount);
        break;
    case 19U:
        surfaceMap.precipitationLayer = engine::surfaceExplorer::buildPrecipitationDiagnosticLayer(
            &extractedRelief.relief.processFields, cellCount);
        break;
    case 20U:
        surfaceMap.aridityLayer =
            engine::surfaceExplorer::buildAridityDiagnosticLayer(&extractedRelief.relief.processFields, cellCount);
        break;
    case 21U:
        surfaceMap.sedimentCoverLayer = engine::surfaceExplorer::buildSedimentCoverDiagnosticLayer(&columns, cellCount);
        break;
    case 22U:
        surfaceMap.volcanicEdificesLayer =
            engine::surfaceExplorer::buildVolcanicEdificesDiagnosticLayer(&columns, cellCount);
        break;
    case 23U:
        surfaceMap.glacialErosionLayer =
            engine::surfaceExplorer::buildGlacialErosionDiagnosticLayer(&columns, cellCount);
        break;
    case 24U:
        surfaceMap.soilThicknessLayer = engine::surfaceExplorer::buildSoilThicknessDiagnosticLayer(&columns, cellCount);
        break;
    case 25U:
        surfaceMap.vegetationBiomassLayer =
            engine::surfaceExplorer::buildVegetationBiomassDiagnosticLayer(&columns, cellCount);
        break;
    case 26U:
        surfaceMap.biogenicCarbonateLayer =
            engine::surfaceExplorer::buildBiogenicCarbonateDiagnosticLayer(&columns, cellCount);
        break;
    default:
        break;
    }
}

} // namespace

bool populatePlanetSurfaceMapDiagnosticLayers(
    PlanetSurfaceMap& surfaceMap, const simulation::planetColumns::PlanetColumns& columns,
    const engine::surfaceExplorer::AuthoritativeCrustalReliefData& extractedRelief,
    const PlanetSurfaceMapScalarBuffers& scalarBuffers, const PlanetSurfaceMapBuildOptions& buildOptions,
    core::WorkQueue* workQueue, const std::function<bool()>& shouldCancel) {
    const auto isCancelled = [&]() noexcept {
        return static_cast<bool>(shouldCancel) && shouldCancel();
    };
    const auto& surfaceGrid = *extractedRelief.relief.grid;
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;

    const auto buildDiagnosticLayerTask = [&](std::size_t layerIndex) {
        if (isCancelled()) {
            return;
        }
        encodeDiagnosticLayerByIndex(surfaceMap, columns, extractedRelief, scalarBuffers, cellCount, layerIndex);
    };

    if (buildOptions.buildAllDiagnosticLayers) {
        runSurfaceMapTasks(workQueue, planetSurfaceMapDiagnosticLayerCount, buildDiagnosticLayerTask);
    } else if (const auto selectedIndex = mapOverlayModeToDiagnosticLayerIndex(buildOptions.activeOverlayMode);
               selectedIndex.has_value()) {
        buildDiagnosticLayerTask(*selectedIndex);
    }

    if (isCancelled()) {
        return false;
    }

    using engine::camera::VectorOverlayMode;
    if (buildOptions.buildAllDiagnosticLayers ||
        buildOptions.activeVectorOverlayMode == VectorOverlayMode::PlateVelocity) {
        surfaceMap.plateVelocityVectors =
            engine::surfaceExplorer::buildPlateVelocityVectorOverlay(surfaceGrid, &columns, workQueue);
        surfaceMap.builtVectorOverlayMask |= vectorOverlayBuildMaskBit(VectorOverlayMode::PlateVelocity);
    }
    if (isCancelled()) {
        return false;
    }
    if (buildOptions.buildAllDiagnosticLayers || buildOptions.activeVectorOverlayMode == VectorOverlayMode::SlabPull) {
        surfaceMap.slabPullVectors =
            engine::surfaceExplorer::buildSlabPullVectorOverlay(surfaceGrid, &columns, workQueue);
        surfaceMap.builtVectorOverlayMask |= vectorOverlayBuildMaskBit(VectorOverlayMode::SlabPull);
    }
    if (isCancelled()) {
        return false;
    }
    if (buildOptions.buildAllDiagnosticLayers || buildOptions.activeVectorOverlayMode == VectorOverlayMode::RidgePush) {
        surfaceMap.ridgePushVectors = engine::surfaceExplorer::buildRidgePushVectorOverlay(
            surfaceGrid, surfaceMap.meanSurfaceRadiusMeters, &columns, workQueue);
        surfaceMap.builtVectorOverlayMask |= vectorOverlayBuildMaskBit(VectorOverlayMode::RidgePush);
    }
    if (isCancelled()) {
        return false;
    }
    if (buildOptions.buildAllDiagnosticLayers ||
        buildOptions.activeVectorOverlayMode == VectorOverlayMode::MantleVelocity) {
        surfaceMap.mantleVelocityVectors =
            engine::surfaceExplorer::buildMantleVelocityVectorOverlay(surfaceGrid, &columns, workQueue);
        surfaceMap.builtVectorOverlayMask |= vectorOverlayBuildMaskBit(VectorOverlayMode::MantleVelocity);
    }
    return !isCancelled();
}

} // namespace derivean::render::world
