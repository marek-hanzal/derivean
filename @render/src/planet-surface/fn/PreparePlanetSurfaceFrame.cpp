#include "planet-surface/fn/PreparePlanetSurfaceFrame.hpp"

#include "planet-surface/fn/BuildMagmaCrustShaderUniforms.hpp"
#include "planet-surface/fn/BuildOceanWaveFieldFrameData.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/fn/EvaluatePlanetSurfaceExposure.hpp"
#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/PlanVisibleVolumetricChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <numbers>
#include <thread>

namespace derivean::render::world {

std::unique_ptr<core::WorkQueue> createPlanetSurfaceWorkQueue() {
    const std::size_t hardwareThreads = std::thread::hardware_concurrency();
    const std::size_t workerThreadCount =
        std::clamp<std::size_t>(hardwareThreads > 2U ? (hardwareThreads - 2U) : 1U, 1U, 12U);
    return std::make_unique<core::WorkQueue>(workerThreadCount,
                                             core::threading::ThreadQualityOfService::PerformanceCore);
}

namespace {

[[nodiscard]] bool chunkOverlapsActiveLocalFlow(glm::vec4 chunk,
                                                const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& activeFlow,
                                                const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                double radiusMeters) noexcept {
    const double spacingMeters =
        static_cast<double>(chunk.z) / static_cast<double>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    const double borderPaddingMeters = 2.0 * spacingMeters;
    const glm::dvec2 minimum{static_cast<double>(chunk.x) - borderPaddingMeters,
                             static_cast<double>(chunk.y) - borderPaddingMeters};
    const glm::dvec2 maximum{static_cast<double>(chunk.x) + static_cast<double>(chunk.z) + borderPaddingMeters,
                             static_cast<double>(chunk.y) + static_cast<double>(chunk.z) + borderPaddingMeters};
    return engine::surfaceExplorer::chartBoundsOverlapLocalSurfaceFlow(activeFlow, explorer, radiusMeters, minimum,
                                                                       maximum) &&
           (activeFlow.fluidKind != engine::surfaceExplorer::SurfaceFlowFluidKind::Water ||
            engine::surfaceExplorer::chartBoundsOverlapWetWaterFlowCells(activeFlow, explorer, radiusMeters, minimum,
                                                                         maximum));
}

} // namespace

void partitionVisibleSurfaceChunksByLocalFlow(std::span<const glm::vec4> visibleChunks,
                                              const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& activeFlow,
                                              const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                              double radiusMeters, std::vector<glm::vec4>& staticChunksOut,
                                              std::vector<glm::vec4>& dynamicCandidatesOut) {
    for (const glm::vec4 chunk : visibleChunks) {
        if (chunkOverlapsActiveLocalFlow(chunk, activeFlow, explorer, radiusMeters)) {
            dynamicCandidatesOut.push_back(chunk);
        } else {
            staticChunksOut.push_back(chunk);
        }
    }
}

void collectVolumetricStaticCandidateChunks(const engine::surfaceExplorer::SurfaceChunkStream& stream,
                                            const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* activeFlow,
                                            const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                            double radiusMeters, std::vector<glm::vec4>& volumetricCandidateChunksOut) {
    using namespace engine::surfaceVolumetricTerrain;
    volumetricCandidateChunksOut.clear();
    for (const engine::surfaceExplorer::SurfaceChunk& chunk : stream.chunks) {
        if (chunk.edgeMeters < static_cast<int>(volumetricMinimumBrickEdgeMeters) ||
            chunk.edgeMeters > static_cast<int>(volumetricMaximumBrickEdgeMeters)) {
            continue;
        }
        const double minimumEast = static_cast<double>(chunk.westMeters);
        const double minimumSouth = static_cast<double>(chunk.northMeters);
        const double edgeDouble = static_cast<double>(chunk.edgeMeters);
        if (computeHorizontalChunkDistanceMeters(explorer.chartMeters, minimumEast, minimumEast + edgeDouble,
                                                 minimumSouth,
                                                 minimumSouth + edgeDouble) >= volumetricTerrainCutoffRadiusMeters) {
            continue;
        }
        const unsigned encodedEdgeFlags =
            static_cast<unsigned>(chunk.coarseEdges) | (static_cast<unsigned>(chunk.fineEdges) << 4U);
        const glm::vec4 encodedChunk{static_cast<float>(chunk.westMeters), static_cast<float>(chunk.northMeters),
                                     static_cast<float>(chunk.edgeMeters), static_cast<float>(encodedEdgeFlags)};
        if (activeFlow != nullptr && chunkOverlapsActiveLocalFlow(encodedChunk, *activeFlow, explorer, radiusMeters)) {
            continue;
        }
        volumetricCandidateChunksOut.push_back(encodedChunk);
    }
}

bool preparePlanetSurfaceFrame(
    SDL_GPUCommandBuffer* commandBuffer, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceChunkStream& stream, double radiusMeters, float aspectRatio,
    const SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief* relief,
    const PlanetSurfaceDrawOptions& options, core::WorkQueue* workQueue, SurfaceChunkCullingCache& cullingCache,
    SurfaceLightingClipmap& surfaceClipmap, OceanWaveFieldTextures& oceanWaveFieldTextures,
    CameraExposureAdaptationState& exposureAdaptationState, std::chrono::steady_clock::time_point& displayClockOrigin,
    bool& hasDisplayClockOrigin, std::chrono::steady_clock::time_point& lastExposureFrameTimestamp,
    bool& hasExposureFrameTimestamp, float& lastTargetCameraExposureScaleOut, float& lastCameraExposureScaleOut,
    std::vector<glm::vec4>& visibleChunksOut, PlanetSurfacePreparedFrame& preparedFrameOut) {
    constexpr float verticalFieldOfView = 62.0f * std::numbers::pi_v<float> / 180.0f;
    const float tangentHalfAngle = std::tan(0.5f * verticalFieldOfView);
    const auto frameTimestamp = std::chrono::steady_clock::now();
    if (!hasDisplayClockOrigin) {
        displayClockOrigin = frameTimestamp;
        hasDisplayClockOrigin = true;
    }
    const double displayTimeSeconds = std::chrono::duration<double>(frameTimestamp - displayClockOrigin).count();
    cullingCache.displayTimeSeconds = displayTimeSeconds;

    auto explorerView = engine::surfaceExplorer::readSurfaceExplorerView(explorer, radiusMeters, relief);
    explorerView.eyeMeters += options.seismicCameraDisplacementChartMeters;
    selectVisibleSurfaceChunks(stream, explorerView, radiusMeters, tangentHalfAngle, aspectRatio, visibleChunksOut,
                               relief, &explorer, &cullingCache, workQueue);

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

    const OceanWaveFieldFrameData oceanWaveFieldData =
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
    preparedFrameOut.magmaCrustUniforms = buildMagmaCrustShaderUniforms(explorer, radiusMeters, relief);
    return true;
}

} // namespace derivean::render::world
