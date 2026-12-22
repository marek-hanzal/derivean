// Cohesive 3D planetary surface renderer (386 lines): owns chunk geometry caches, clipmap lighting updates,
// reversed-Z linear HDR surface/sky/volumetric-plume pass recording, and pre-AgX Jimenez (2014) optical bloom resolve.
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"

#include "device/fn/UploadDeviceResources.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/fn/BuildSurfaceIndexGrid.hpp"
#include "planet-surface/fn/EvaluatePlanetSurfaceExposure.hpp"
#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"
#include "planet-surface/fn/SurfaceGeometryBufferOperations.hpp"
#include "planet-surface/fn/WarmRegionalCrustCascade.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "world/fn/ComputeSurfaceDirectSunTransmittance.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>
#include <span>
#include <thread>

namespace derivean::render::world {

using namespace engine::surfaceExplorer;

PlanetSurfaceRenderer::~PlanetSurfaceRenderer() {
    release();
}

void PlanetSurfaceRenderer::release() noexcept {
    volumetricCloudNoise_.release();
    volumetricPlumeRenderer_.release();
    dynamicVoxelRenderer_.release();
    hdrBloom_.release();
    surfaceClipmap_.release();
    releaseSurfaceGeometryGpuBuffer(device_, dynamicBuffer_);
    releaseSurfaceGeometryGpuBuffer(device_, staticBuffer_);
    if (device_ != nullptr && indices_ != nullptr) {
        SDL_ReleaseGPUBuffer(device_, indices_);
        indices_ = nullptr;
    }
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    surfacePipeline_ = skyPipeline_ = sdrSurfacePipeline_ = sdrSkyPipeline_ = nullptr;
    cullingCache_ = {};
    chunkCache_.clear();
    lastUploadedStaticChunks_.clear();
    pendingUploadedStaticChunks_.clear();
    lastUploadedStaticEpoch_ = 0U;
    pendingUploadedStaticEpoch_ = 0U;
    hasUploadedStaticBuffer_ = hasUploadedDynamicBuffer_ = hasPendingStaticUpload_ = hasPendingDynamicUpload_ =
        hasDisplayClockOrigin_ = hasExposureFrameTimestamp_ = false;
    exposureAdaptationState_ = {};
    lastTargetCameraExposureScale_ = lastCameraExposureScale_ = nominalCameraExposureScale;
}

void PlanetSurfaceRenderer::prepareSurfaceGeometry(const SurfaceExplorer& explorer, double radiusMeters,
                                                   const SurfaceRelief* relief, double displayTimeSeconds,
                                                   bool& staticUploadRequiredOut, bool& dynamicUploadRequiredOut) {
    const auto remeshStarted = std::chrono::steady_clock::now();
    chunkCache_.beginFrame(displayTimeSeconds);
    staticChunks_.clear();
    dynamicCandidates_.clear();
    resolvedDynamicEntries_.clear();
    lastRemeshedStaticChunkCount_ = 0U;
    lastRemeshedDynamicChunkCount_ = 0U;

    const LocalSurfaceFlowSnapshot* activeFlow =
        (relief && relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow) &&
         !relief->localFlow->ambientOnly)
            ? relief->localFlow.get()
            : nullptr;
    if (activeFlow == nullptr) {
        staticChunks_.assign(visibleChunks_.begin(), visibleChunks_.end());
        dynamicBuffer_.drawCounts = {};
        hasUploadedDynamicBuffer_ = false;
        hasPendingDynamicUpload_ = false;
        dynamicUploadRequiredOut = false;
    } else {
        for (const glm::vec4 chunk : visibleChunks_) {
            const double spacingMeters = static_cast<double>(chunk.z) / static_cast<double>(cellsPerSurfaceChunkSide);
            const double borderPaddingMeters = 2.0 * spacingMeters;
            const glm::dvec2 minimum{static_cast<double>(chunk.x) - borderPaddingMeters,
                                     static_cast<double>(chunk.y) - borderPaddingMeters};
            const glm::dvec2 maximum{static_cast<double>(chunk.x) + static_cast<double>(chunk.z) + borderPaddingMeters,
                                     static_cast<double>(chunk.y) + static_cast<double>(chunk.z) + borderPaddingMeters};
            if (chartBoundsOverlapLocalSurfaceFlow(*activeFlow, explorer, radiusMeters, minimum, maximum)) {
                dynamicCandidates_.push_back(chunk);
            } else {
                staticChunks_.push_back(chunk);
            }
        }
        bool dynamicChanged = false;
        chunkCache_.resolveDynamicChunks(dynamicCandidates_, explorer, radiusMeters, *relief, *activeFlow,
                                         workQueue_.get(), staticFallbackChunks_, dynamicBakedChunks_,
                                         resolvedDynamicEntries_, lastRemeshedDynamicChunkCount_, dynamicChanged);
        staticChunks_.insert(staticChunks_.end(), staticFallbackChunks_.begin(), staticFallbackChunks_.end());
        if (resolvedDynamicEntries_.empty()) {
            dynamicBuffer_.drawCounts = {};
            hasUploadedDynamicBuffer_ = false;
            hasPendingDynamicUpload_ = false;
            dynamicUploadRequiredOut = false;
        } else {
            dynamicUploadRequiredOut = dynamicChanged || !hasUploadedDynamicBuffer_;
        }
    }

    bool staticTransitionsUpdated = false;
    chunkCache_.resolveStaticChunks(staticChunks_, explorer, radiusMeters, relief, workQueue_.get(),
                                    resolvedStaticEntries_, lastRemeshedStaticChunkCount_, &staticTransitionsUpdated);
    const bool staticUnchanged = hasUploadedStaticBuffer_ && lastRemeshedStaticChunkCount_ == 0U &&
                                 !staticTransitionsUpdated && lastUploadedStaticEpoch_ == chunkCache_.cacheEpoch() &&
                                 lastUploadedStaticChunks_ == staticChunks_;
    staticUploadRequiredOut = !staticUnchanged;
    lastRemeshMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - remeshStarted).count();
}

bool PlanetSurfaceRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    graphicsDevice_ = &graphicsDevice;
    device_ = graphicsDevice.deviceHandle();
    swapchainFormat_ = graphicsDevice.swapchainFormat();
    if (device_ == nullptr) {
        graphicsDevice_ = nullptr;
        return SDL_SetError("PlanetSurfaceRenderer requires an initialized graphics device");
    }
    surfacePipeline_ = acquirePlanetSurfacePipeline(graphicsDevice, false, hdrSceneTextureFormat);
    skyPipeline_ = acquirePlanetSurfacePipeline(graphicsDevice, true, hdrSceneTextureFormat);
    sdrSurfacePipeline_ = acquirePlanetSurfacePipeline(graphicsDevice, false, swapchainFormat_);
    sdrSkyPipeline_ = acquirePlanetSurfacePipeline(graphicsDevice, true, swapchainFormat_);
    constexpr auto indices = buildSurfaceIndexGrid();
    indices_ = device::uploadGpuBuffer(device_, SDL_GPU_BUFFERUSAGE_INDEX, std::as_bytes(std::span{indices}));
    if (!workQueue_) {
        const std::size_t hardwareThreads = std::thread::hardware_concurrency();
        const std::size_t workerThreadCount =
            std::clamp<std::size_t>(hardwareThreads > 2U ? (hardwareThreads - 2U) : 1U, 1U, 12U);
        workQueue_ = std::make_unique<core::WorkQueue>(workerThreadCount,
                                                       core::threading::ThreadQualityOfService::PerformanceCore);
    }
    if (surfacePipeline_ == nullptr || skyPipeline_ == nullptr || sdrSurfacePipeline_ == nullptr ||
        sdrSkyPipeline_ == nullptr || indices_ == nullptr || !surfaceClipmap_.initialize(graphicsDevice) ||
        !hdrBloom_.initialize(graphicsDevice) || !dynamicVoxelRenderer_.initialize(graphicsDevice) ||
        !volumetricPlumeRenderer_.initialize(graphicsDevice) ||
        !volumetricCloudNoise_.initialize(device_, workQueue_.get())) {
        release();
        return false;
    }
    return true;
}

bool PlanetSurfaceRenderer::draw(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget,
                                 SDL_GPUTexture* depthTarget, const SpaceSkyTextures& skyTextures,
                                 const SurfaceExplorer& explorer, const SurfaceChunkStream& stream, double radiusMeters,
                                 float aspectRatio, const SpaceSkyLayout& skyLayout, const SurfaceRelief* relief,
                                 const PlanetSurfaceDrawOptions& options) {
    if (device_ == nullptr || surfacePipeline_ == nullptr || skyPipeline_ == nullptr || colorTarget == nullptr ||
        depthTarget == nullptr) {
        return false;
    }
    constexpr float verticalFieldOfView = 62.0f * std::numbers::pi_v<float> / 180.0f;
    const float tangentHalfAngle = std::tan(0.5f * verticalFieldOfView);
    const auto frameTimestamp = std::chrono::steady_clock::now();
    if (!hasDisplayClockOrigin_) {
        displayClockOrigin_ = frameTimestamp;
        hasDisplayClockOrigin_ = true;
    }
    const double displayTimeSeconds = std::chrono::duration<double>(frameTimestamp - displayClockOrigin_).count();
    cullingCache_.displayTimeSeconds = displayTimeSeconds;
    warmRegionalCrustCascadeForExplorer(relief, explorer, radiusMeters, workQueue_.get());
    auto view = readSurfaceExplorerView(explorer, radiusMeters, relief);
    view.eyeMeters += options.seismicCameraDisplacementChartMeters;
    selectVisibleSurfaceChunks(stream, view, radiusMeters, tangentHalfAngle, aspectRatio, visibleChunks_, relief,
                               &explorer, &cullingCache_, workQueue_.get());
    const glm::dvec3 viewUp = glm::cross(view.right, view.look);
    const double exposureDeltaSeconds =
        options.exposureAdaptationDeltaSeconds >= 0.0f
            ? static_cast<double>(options.exposureAdaptationDeltaSeconds)
            : (hasExposureFrameTimestamp_
                   ? std::chrono::duration<double>(frameTimestamp - lastExposureFrameTimestamp_).count()
                   : 0.0);
    lastExposureFrameTimestamp_ = frameTimestamp;
    hasExposureFrameTimestamp_ = true;
    lastCameraExposureScale_ = resolveAdaptedPlanetSurfaceCameraExposure(
        exposureAdaptationState_, explorer, view, viewUp, radiusMeters, tangentHalfAngle, aspectRatio, skyLayout,
        relief, options, exposureDeltaSeconds, lastTargetCameraExposureScale_, workQueue_.get());
    PlanetSurfaceUniforms surface =
        buildPlanetSurfaceUniforms(explorer, view, viewUp, radiusMeters, aspectRatio, verticalFieldOfView, skyLayout,
                                   options, lastCameraExposureScale_);
    const glm::vec4 clipmapSun{glm::vec3(surface.localSunAndCellsPerSide),
                               options.daylightEnabled ? surface.solarIrradianceAndLightingOptions.x : 0.0f};
    const glm::vec4 clipmapMoon{glm::vec3(surface.localMoonDirectionAndIrradianceScale),
                                options.daylightEnabled ? surface.localMoonDirectionAndIrradianceScale.w : 0.0f};
    const glm::dvec3 localObserverVector(surface.localObserverAndSolarRadiusRadians);
    const glm::dvec3 localSunVector(surface.localSunAndCellsPerSide);
    const double localObserverLength = glm::length(localObserverVector);
    const double localSunLength = glm::length(localSunVector);
    const glm::vec4 clipmapSolarColor =
        (options.daylightEnabled && options.surfaceAtmosphericPressureScale > 0.0f &&
         surface.solarIrradianceAndLightingOptions.x > 0.0f && localObserverLength > 1.0e-12 &&
         localSunLength > 1.0e-12)
            ? computeSurfaceDirectSunTransmittanceRgb(
                  (localObserverVector / localObserverLength) * std::max(radiusMeters, 1.0),
                  localSunVector / localSunLength, radiusMeters,
                  static_cast<double>(surface.solarIrradianceAndLightingOptions.w),
                  options.surfaceAtmosphericPressureScale,
                  static_cast<double>(surface.localObserverAndSolarRadiusRadians.w), surface.atmosphericOptics)
            : glm::vec4{1.0f, 1.0f, 1.0f, 0.0f};
    if (!surfaceClipmap_.update(commands, explorer, radiusMeters, relief, clipmapSun, clipmapMoon, workQueue_.get(),
                                clipmapSolarColor)) {
        return false;
    }
    surface.surfaceClipmap = surfaceClipmap_.uniforms();

    bool staticUploadRequired = false;
    bool dynamicUploadRequired = false;
    prepareSurfaceGeometry(explorer, radiusMeters, relief, displayTimeSeconds, staticUploadRequired,
                           dynamicUploadRequired);

    const auto gpuEncodeStarted = std::chrono::steady_clock::now();
    lastUploadedGeometryBytes_ = 0U;
    if (staticUploadRequired) {
        hasUploadedStaticBuffer_ = false;
        hasPendingStaticUpload_ = false;
    }
    if (dynamicUploadRequired) {
        hasUploadedDynamicBuffer_ = false;
        hasPendingDynamicUpload_ = false;
    }
    if (staticUploadRequired) {
        std::size_t uploadedBytes = 0U;
        if (!uploadCachedSurfaceChunksToGpuBuffer(device_, commands, staticBuffer_, resolvedStaticEntries_,
                                                  uploadedBytes)) {
            surfaceClipmap_.finishSubmission(false);
            return false;
        }
        lastUploadedGeometryBytes_ += uploadedBytes;
    }
    if (dynamicUploadRequired) {
        std::size_t uploadedBytes = 0U;
        if (!uploadCachedSurfaceChunksToGpuBuffer(device_, commands, dynamicBuffer_, resolvedDynamicEntries_,
                                                  uploadedBytes)) {
            surfaceClipmap_.finishSubmission(false);
            return false;
        }
        lastUploadedGeometryBytes_ += uploadedBytes;
    }
    if (!dynamicVoxelRenderer_.uploadInstances(commands, explorer, view, radiusMeters, options.dynamicVoxels)) {
        surfaceClipmap_.finishSubmission(false);
        return false;
    }
    if (!volumetricPlumeRenderer_.uploadInstances(commands, explorer, view, radiusMeters, options.volumetricPlumes)) {
        surfaceClipmap_.finishSubmission(false);
        return false;
    }

    PlanetSurfaceSkyUniforms sky =
        buildPlanetSurfaceSkyUniforms(explorer, view, viewUp, radiusMeters, tangentHalfAngle, aspectRatio, skyLayout,
                                      options, lastCameraExposureScale_, relief);
    const std::uint32_t resolvedDepthWidthPixels =
        options.depthTargetWidthPixels > 0U
            ? options.depthTargetWidthPixels
            : (graphicsDevice_ != nullptr && graphicsDevice_->depthWidthPixels() > 0U
                   ? graphicsDevice_->depthWidthPixels()
                   : (options.viewport ? static_cast<std::uint32_t>(std::max(options.viewport->w, 0)) : 0U));
    const std::uint32_t resolvedDepthHeightPixels =
        options.depthTargetHeightPixels > 0U
            ? options.depthTargetHeightPixels
            : (graphicsDevice_ != nullptr && graphicsDevice_->depthHeightPixels() > 0U
                   ? graphicsDevice_->depthHeightPixels()
                   : (options.viewport ? static_cast<std::uint32_t>(std::max(options.viewport->h, 0)) : 0U));
    SDL_GPUTexture* hdrSceneTarget =
        (graphicsDevice_ != nullptr &&
         ((graphicsDevice_->depthWidthPixels() > 0U && graphicsDevice_->depthHeightPixels() > 0U) ||
          (options.depthTargetWidthPixels > 0U && options.depthTargetHeightPixels > 0U)))
            ? hdrBloom_.prepareSceneTarget(resolvedDepthWidthPixels, resolvedDepthHeightPixels)
            : nullptr;
    const bool useLinearHdrPipeline = hdrSceneTarget != nullptr;
    if (useLinearHdrPipeline) {
        surface.geomorphAndOutputParameters.z = 1.0f;
        sky.atmosphericShellParameters.w = 1.0f;
    }

    const bool hasVolumetricPlumes = volumetricPlumeRenderer_.uploadedInstanceCount() != 0U;
    SDL_GPUColorTargetInfo color{.texture = useLinearHdrPipeline ? hdrSceneTarget : colorTarget,
                                 .clear_color = useLinearHdrPipeline ? SDL_FColor{0.0f, 0.0f, 0.0f, 1.0f}
                                                                     : SDL_FColor{0.010f, 0.012f, 0.018f, 1.0f},
                                 .load_op = SDL_GPU_LOADOP_CLEAR,
                                 .store_op = SDL_GPU_STOREOP_STORE};
    SDL_GPUDepthStencilTargetInfo depth{.texture = depthTarget,
                                        .load_op = SDL_GPU_LOADOP_CLEAR,
                                        .store_op =
                                            hasVolumetricPlumes ? SDL_GPU_STOREOP_STORE : SDL_GPU_STOREOP_DONT_CARE};
    auto* pass = SDL_BeginGPURenderPass(commands, &color, 1U, &depth);
    if (pass == nullptr) {
        surfaceClipmap_.finishSubmission(false);
        return false;
    }
    if (options.viewport && options.viewport->w > 0 && options.viewport->h > 0) {
        const auto& rect = *options.viewport;
        const SDL_GPUViewport gpuViewport{static_cast<float>(rect.x),
                                          static_cast<float>(rect.y),
                                          static_cast<float>(rect.w),
                                          static_cast<float>(rect.h),
                                          0.0f,
                                          1.0f};
        SDL_SetGPUViewport(pass, &gpuViewport);
        SDL_SetGPUScissor(pass, &rect);
    }

    if (staticBuffer_.drawCounts.totalWordCount != 0U || dynamicBuffer_.drawCounts.totalWordCount != 0U) {
        SDL_BindGPUGraphicsPipeline(pass, useLinearHdrPipeline ? surfacePipeline_ : sdrSurfacePipeline_);
        surfaceClipmap_.bind(pass);
        const SDL_GPUBufferBinding indexBinding{indices_, 0U};
        SDL_BindGPUIndexBuffer(pass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
        drawSurfaceGeometryGpuBuffer(pass, commands, withAmbientMoltenSkinUniforms(surface, relief), staticBuffer_);
        drawSurfaceGeometryGpuBuffer(pass, commands, surface, dynamicBuffer_);
    }
    if (dynamicVoxelRenderer_.uploadedInstanceCount() != 0U) {
        dynamicVoxelRenderer_.draw(pass, commands, surface, useLinearHdrPipeline);
    }

    SDL_BindGPUGraphicsPipeline(pass, useLinearHdrPipeline ? skyPipeline_ : sdrSkyPipeline_);
    skyTextures.bind(pass);
    volumetricCloudNoise_.bind(pass, 3U);
    SDL_PushGPUVertexUniformData(commands, 0U, &sky, sizeof(sky));
    SDL_PushGPUFragmentUniformData(commands, 0U, &sky, sizeof(sky));
    SDL_DrawGPUPrimitives(pass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(pass);

    if (hasVolumetricPlumes) {
        const float farPlaneMeters = 4.0f * static_cast<float>(outerSurfaceChartExtentMeters);
        if (!volumetricPlumeRenderer_.drawPass(commands, useLinearHdrPipeline ? hdrSceneTarget : colorTarget,
                                               depthTarget, resolvedDepthWidthPixels, resolvedDepthHeightPixels,
                                               surface, view, 0.06f, farPlaneMeters, useLinearHdrPipeline,
                                               options.viewport)) {
            surfaceClipmap_.finishSubmission(false);
            return false;
        }
    }

    if (useLinearHdrPipeline &&
        !hdrBloom_.applyBloomAndResolve(commands, colorTarget, swapchainFormat_, options.viewport)) {
        surfaceClipmap_.finishSubmission(false);
        return false;
    }
    if (staticUploadRequired) {
        pendingUploadedStaticChunks_ = staticChunks_;
        pendingUploadedStaticEpoch_ = chunkCache_.cacheEpoch();
        hasPendingStaticUpload_ = true;
    }
    if (dynamicUploadRequired) {
        hasPendingDynamicUpload_ = true;
    }
    lastGpuEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - gpuEncodeStarted).count();
    return true;
}

void PlanetSurfaceRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted) {
        if (hasPendingStaticUpload_) {
            lastUploadedStaticChunks_ = std::move(pendingUploadedStaticChunks_);
            lastUploadedStaticEpoch_ = pendingUploadedStaticEpoch_;
            hasUploadedStaticBuffer_ = true;
        }
        if (hasPendingDynamicUpload_) {
            hasUploadedDynamicBuffer_ = true;
        }
    }
    pendingUploadedStaticChunks_.clear();
    pendingUploadedStaticEpoch_ = 0U;
    hasPendingStaticUpload_ = false;
    hasPendingDynamicUpload_ = false;
    surfaceClipmap_.finishSubmission(wasSubmitted);
}

} // namespace derivean::render::world
