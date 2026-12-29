#include "planet-surface/fn/PreparePlanetSurfaceFrame.hpp"

#include "planet-surface/fn/BuildMagmaCrustShaderUniforms.hpp"
#include "planet-surface/fn/BuildOceanWaveFieldFrameData.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/fn/EvaluatePlanetSurfaceExposure.hpp"
#include "planet-surface/fn/EvaluateSurfaceWeatheringUniforms.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "worker-pool/fn/WorkerPoolBudget.hpp"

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

bool preparePlanetSurfaceFrame(SDL_GPUCommandBuffer* commandBuffer,
                               const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                               float aspectRatio, const SpaceSkyLayout& skyLayout,
                               const engine::surfaceExplorer::SurfaceRelief* relief,
                               const PlanetSurfaceDrawOptions& options, core::WorkQueue* workQueue,
                               SurfaceLightingClipmap& surfaceClipmap, OceanWaveFieldTextures& oceanWaveFieldTextures,
                               CameraExposureAdaptationState& exposureAdaptationState,
                               std::chrono::steady_clock::time_point& displayClockOrigin, bool& hasDisplayClockOrigin,
                               std::chrono::steady_clock::time_point& lastExposureFrameTimestamp,
                               bool& hasExposureFrameTimestamp, float& lastTargetCameraExposureScaleOut,
                               float& lastCameraExposureScaleOut, PlanetSurfacePreparedFrame& preparedFrameOut) {
    constexpr float verticalFieldOfView = 62.0f * std::numbers::pi_v<float> / 180.0f;
    const float tangentHalfAngle = std::tan(0.5f * verticalFieldOfView);
    const auto frameTimestamp = std::chrono::steady_clock::now();
    if (!hasDisplayClockOrigin) {
        displayClockOrigin = frameTimestamp;
        hasDisplayClockOrigin = true;
    }
    const double displayTimeSeconds = std::chrono::duration<double>(frameTimestamp - displayClockOrigin).count();

    auto explorerView = engine::surfaceExplorer::readSurfaceExplorerView(explorer, radiusMeters, relief);
    explorerView.eyeMeters += options.seismicCameraDisplacementChartMeters;

    const glm::dvec3 viewUp = glm::cross(explorerView.right, explorerView.look);
    const double exposureDeltaSeconds =
        options.exposureAdaptationDeltaSeconds >= 0.0f
            ? static_cast<double>(options.exposureAdaptationDeltaSeconds)
            : (hasExposureFrameTimestamp
                   ? std::chrono::duration<double>(frameTimestamp - lastExposureFrameTimestamp).count()
                   : 0.0);
    lastExposureFrameTimestamp = frameTimestamp;
    hasExposureFrameTimestamp = true;
    lastCameraExposureScaleOut = resolveAdaptedPlanetSurfaceCameraExposure(
        exposureAdaptationState, explorer, explorerView, viewUp, radiusMeters, tangentHalfAngle, aspectRatio, skyLayout,
        relief, options, exposureDeltaSeconds, lastTargetCameraExposureScaleOut, workQueue);

    PlanetSurfaceUniforms surfaceUniforms =
        buildPlanetSurfaceUniforms(explorer, explorerView, viewUp, radiusMeters, aspectRatio, verticalFieldOfView,
                                   skyLayout, options, lastCameraExposureScaleOut);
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
    if (!surfaceClipmap.update(commandBuffer, explorer, radiusMeters, relief, clipmapSun, clipmapMoon, workQueue,
                               clipmapAtmosphericShellParameters, surfaceUniforms.atmosphericOptics,
                               options.allowProgressiveChunkStreaming && options.allowStaggeredClipmapReset)) {
        return false;
    }
    surfaceUniforms.surfaceClipmap = surfaceClipmap.uniforms();
    surfaceUniforms.surfaceWeatheringAndValleyHazeParameters = evaluateSurfaceWeatheringAndValleyHazeParameters(
        explorer, radiusMeters, relief, options.surfaceAtmosphericPressureScale, surfaceClipmap.rings());

    OceanWaveFieldFrameData oceanWaveFieldData =
        buildOceanWaveFieldFrameData(explorer, explorerView, radiusMeters, relief);
    if (!oceanWaveFieldTextures.update(commandBuffer, oceanWaveFieldData.snapshot)) {
        oceanWaveFieldTextures.finishSubmission(false);
        surfaceClipmap.finishSubmission(false);
        return false;
    }
    surfaceUniforms.oceanWaveField = oceanWaveFieldData.uniforms;

    preparedFrameOut.displayTimeSeconds = displayTimeSeconds;
    preparedFrameOut.explorerView = explorerView;
    preparedFrameOut.cameraViewUp = viewUp;
    preparedFrameOut.verticalFieldOfViewRadians = verticalFieldOfView;
    preparedFrameOut.aspectRatio = aspectRatio;
    preparedFrameOut.surfaceUniforms = surfaceUniforms;
    preparedFrameOut.skyUniforms =
        buildPlanetSurfaceSkyUniforms(explorer, explorerView, viewUp, radiusMeters, tangentHalfAngle, aspectRatio,
                                      skyLayout, options, lastCameraExposureScaleOut, relief);
    preparedFrameOut.magmaCrustUniforms =
        buildMagmaCrustShaderUniforms(explorer, radiusMeters, relief, options.liveSurfaceElapsedSeconds);
    preparedFrameOut.oceanWaveFieldSnapshot = std::move(oceanWaveFieldData.snapshot);
    return true;
}

} // namespace derivean::render::world
