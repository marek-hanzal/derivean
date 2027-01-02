#include "planet-surface/fn/PreparePlanetSurfaceFrame.hpp"

#include "planet-surface/fn/BuildOceanWaveFieldFrameData.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/fn/EvaluatePlanetSurfaceExposure.hpp"
#include "planet-surface/fn/EvaluateSurfaceWeatheringUniforms.hpp"
#include "predictive-streaming/fn/ResolveSurfaceExplorerStreamingMotion.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "worker-pool/fn/WorkerPoolBudget.hpp"

#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <numbers>
#include <utility>

namespace derivean::render::world {

std::unique_ptr<core::WorkQueue> createPlanetSurfaceWorkQueue() {
    return std::make_unique<core::WorkQueue>(engine::workerPool::computeInteractiveWorkQueueThreadCount(),
                                             core::threading::ThreadQualityOfService::PerformanceCore);
}

bool preparePlanetSurfaceFrame(
    SDL_GPUCommandBuffer* commandBuffer, const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    float aspectRatio, const SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief* relief,
    const PlanetSurfaceDrawOptions& options, core::WorkQueue* workQueue, OceanWaveFieldTextures& oceanWaveFieldTextures,
    PlanetSurfaceClockAndExposureState& clockAndExposure, PlanetSurfacePreparedFrame& preparedFrameOut) {
    constexpr auto verticalFieldOfView =
        static_cast<float>(engine::surfaceExplorer::surfaceCameraVerticalFieldOfViewRadians);
    const float tangentHalfAngle = std::tan(0.5f * verticalFieldOfView);
    const auto frameTimestamp = std::chrono::steady_clock::now();
    if (!clockAndExposure.hasDisplayClockOrigin) {
        clockAndExposure.displayClockOrigin = frameTimestamp;
        clockAndExposure.hasDisplayClockOrigin = true;
    }
    const double displayTimeSeconds =
        std::chrono::duration<double>(frameTimestamp - clockAndExposure.displayClockOrigin).count();

    auto explorerView = engine::surfaceExplorer::readSurfaceExplorerView(explorer, radiusMeters, relief);
    explorerView.eyeMeters += options.seismicCameraDisplacementChartMeters;

    const glm::dvec3 viewUp = glm::cross(explorerView.right, explorerView.look);
    const double exposureDeltaSeconds =
        options.exposureAdaptationDeltaSeconds >= 0.0f
            ? static_cast<double>(options.exposureAdaptationDeltaSeconds)
            : (clockAndExposure.hasExposureFrameTimestamp
                   ? std::chrono::duration<double>(frameTimestamp - clockAndExposure.lastExposureFrameTimestamp).count()
                   : 0.0);
    clockAndExposure.lastExposureFrameTimestamp = frameTimestamp;
    clockAndExposure.hasExposureFrameTimestamp = true;
    clockAndExposure.lastCameraExposureScale = resolveAdaptedPlanetSurfaceCameraExposure(
        clockAndExposure.exposureAdaptation, clockAndExposure.cachedExposureMetering, explorer, explorerView, viewUp,
        radiusMeters, tangentHalfAngle, aspectRatio, skyLayout, relief, options, exposureDeltaSeconds,
        clockAndExposure.lastTargetCameraExposureScale, workQueue);

    const PlanetaryReliefElevationBounds reliefBounds = evaluatePlanetaryReliefElevationBounds(relief);
    PlanetSurfaceUniforms surfaceUniforms =
        buildPlanetSurfaceUniforms(explorer, explorerView, viewUp, radiusMeters, aspectRatio, verticalFieldOfView,
                                   skyLayout, options, clockAndExposure.lastCameraExposureScale);
    surfaceUniforms.maximumPlanetaryReliefMeters =
        relief == nullptr ? 32000.0f
                          : std::clamp(static_cast<float>(reliefBounds.highestElevationMeters -
                                                          reliefBounds.lowestElevationMeters + 250.0),
                                       1500.0f, 32000.0f);
    surfaceUniforms =
        withAmbientMoltenSkinUniforms(surfaceUniforms, relief, &clockAndExposure.cachedAmbientMoltenSkinScan);

    OceanWaveFieldFrameData oceanWaveFieldData =
        buildOceanWaveFieldFrameData(explorer, explorerView, radiusMeters, relief, &oceanWaveFieldTextures);
    if (!oceanWaveFieldTextures.update(commandBuffer, oceanWaveFieldData.snapshot)) {
        oceanWaveFieldTextures.finishSubmission(false);
        return false;
    }
    surfaceUniforms.oceanWaveField = oceanWaveFieldData.uniforms;

    preparedFrameOut.displayTimeSeconds = displayTimeSeconds;
    preparedFrameOut.planetRadiusMeters = radiusMeters;
    preparedFrameOut.highestReliefElevationMeters = reliefBounds.highestElevationMeters;
    preparedFrameOut.planetSeed =
        (relief != nullptr && relief->planetaryCells) ? relief->planetaryCells->planetSeed : 0U;
    preparedFrameOut.sourceRunIdentity = relief != nullptr ? relief->sourceRunIdentity : 0U;
    preparedFrameOut.sourceMatterRevision = relief != nullptr ? relief->sourceMatterRevision : 0U;
    preparedFrameOut.reliefBaseRevision = relief != nullptr ? relief->baseRevision : 0U;
    preparedFrameOut.landingGeneration = clockAndExposure.currentLandingGeneration;
    preparedFrameOut.chartEastAxis = explorer.east;
    preparedFrameOut.chartUpAxis = explorer.up;
    preparedFrameOut.chartSouthAxis = explorer.south;
    const glm::dvec3 rawSunDirection{skyLayout.sunDirectionAndIrradianceScale.x,
                                     skyLayout.sunDirectionAndIrradianceScale.y,
                                     skyLayout.sunDirectionAndIrradianceScale.z};
    const double sunDirectionLength = glm::length(rawSunDirection);
    preparedFrameOut.sunDirectionWorldUnit =
        sunDirectionLength > 1.0e-8 ? (rawSunDirection / sunDirectionLength) : glm::dvec3{0.0, 1.0, 0.0};
    preparedFrameOut.explorerView = explorerView;
    preparedFrameOut.observerStreamingMotion =
        engine::predictiveStreaming::resolveSurfaceExplorerStreamingMotion(explorer);
    preparedFrameOut.cameraViewUp = viewUp;
    preparedFrameOut.verticalFieldOfViewRadians = verticalFieldOfView;
    preparedFrameOut.aspectRatio = aspectRatio;
    preparedFrameOut.exposureFrameDeltaSeconds = static_cast<float>(std::clamp(exposureDeltaSeconds, 0.0, 2.0));
    preparedFrameOut.surfaceUniforms = surfaceUniforms;
    preparedFrameOut.skyUniforms = buildPlanetSurfaceSkyUniforms(
        explorer, explorerView, viewUp, radiusMeters, tangentHalfAngle, aspectRatio, skyLayout, options,
        clockAndExposure.lastCameraExposureScale, relief, &reliefBounds);
    return true;
}

bool updatePlanetSurfaceClipmapAndWeathering(
    SDL_GPUCommandBuffer* commandBuffer, const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief, const PlanetSurfaceDrawOptions& options,
    const sparseSdf::SparseSignedDistanceRenderer& sparseSignedDistanceRenderer, SurfaceLightingClipmap& surfaceClipmap,
    PlanetSurfaceClockAndExposureState& clockAndExposure, PlanetSurfacePreparedFrame& preparedFrameInOut) {
    PlanetSurfaceUniforms& surfaceUniforms = preparedFrameInOut.surfaceUniforms;
    const glm::vec4 clipmapSun{glm::vec3(surfaceUniforms.localSunAndCellsPerSide),
                               surfaceUniforms.solarIrradianceAndLightingOptions.x};
    const glm::vec4 clipmapMoon{glm::vec3(surfaceUniforms.localMoonDirectionAndIrradianceScale),
                                surfaceUniforms.localMoonDirectionAndIrradianceScale.w};
    const glm::vec4 clipmapAtmosphericShellParameters{
        options.surfaceAtmosphericPressureScale,
        surfaceUniforms.solarIrradianceAndLightingOptions.w,
        surfaceUniforms.localObserverAndSolarRadiusRadians.w,
        surfaceUniforms.cascadeAnchorSurfacePointAndReserved.w,
    };
    const bool hasValidClipmap = sparseSignedDistanceRenderer.hasValidColumnContextClipmap();
    if (!surfaceClipmap.update(commandBuffer, explorer, radiusMeters, relief, clipmapSun, clipmapMoon,
                               hasValidClipmap ? sparseSignedDistanceRenderer.columnContextClipmapBuffer() : nullptr,
                               hasValidClipmap ? &sparseSignedDistanceRenderer.activeGridUniforms() : nullptr,
                               sparseSignedDistanceRenderer.lastMutatedSolidClipmapRingMask(),
                               sparseSignedDistanceRenderer.columnContextClipmapState().hasAnyHighEmissionCells,
                               clipmapAtmosphericShellParameters, surfaceUniforms.atmosphericOptics,
                               options.allowProgressiveChunkStreaming && options.allowStaggeredClipmapReset)) {
        return false;
    }

    surfaceUniforms.surfaceClipmap = surfaceClipmap.uniforms();
    surfaceUniforms.surfaceWeatheringAndValleyHazeParameters = evaluateSurfaceWeatheringAndValleyHazeParameters(
        explorer, radiusMeters, relief, options.surfaceAtmosphericPressureScale,
        hasValidClipmap ? &sparseSignedDistanceRenderer.columnContextClipmapState() : nullptr,
        &clockAndExposure.cachedWeatheringReliefBounds, sparseSignedDistanceRenderer.lastMutatedSolidClipmapRingMask());
    const float valleyHazeScaleHeightMeters = surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.w;
    if (valleyHazeScaleHeightMeters > 1.0f) {
        const float planetRadiusSingle = std::max(surfaceUniforms.eyeMetersAndRadius.w, 1.0f);
        const float observerRadiusMeters =
            std::max(glm::length(glm::vec3(surfaceUniforms.localObserverAndSolarRadiusRadians)), 1.0f);
        const float eyeHeightAboveFloorMeters = std::max((observerRadiusMeters - planetRadiusSingle) -
                                                             surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.z,
                                                         0.0f);
        surfaceUniforms.flashlightConeAndReferenceDistance.w =
            std::min(eyeHeightAboveFloorMeters / valleyHazeScaleHeightMeters, 32.0f);
    } else {
        surfaceUniforms.flashlightConeAndReferenceDistance.w = 0.0f;
    }
    return true;
}

} // namespace derivean::render::world
