// Cohesive RAII GPU service (298 lines): owns GPU fluid meshlet pipelines, opaque/translucent Hi-Z culling dispatches
// (including merged compute-pass dispatch for Async Compute Overlap), and translucent fluid refraction draw lifecycle.
#include "gpu-fluid/service/GpuFluidRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu-fluid/fn/PlanGpuFluidMeshletRings.hpp"
#include "gpu-fluid/fn/RecordGpuFluidPasses.hpp"
#include "gpu-meshlets/fn/RecordGpuTerrainMeshletPasses.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <chrono>

namespace derivean::render::gpuFluid {

GpuFluidRenderer::~GpuFluidRenderer() {
    release();
}

bool GpuFluidRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    graphicsDevice_ = &graphicsDevice;
    device_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    nearestClampSampler_ = graphicsDevice.nearestClampSampler();
    cachedFallbackColorFormat_ = graphicsDevice.swapchainFormat();
    if (device_ == nullptr || linearClampSampler_ == nullptr || nearestClampSampler_ == nullptr) {
        release();
        return false;
    }
    pipelines_ = acquireGpuFluidPipelineSet(graphicsDevice);
    if (!pipelines_.isComplete()) {
        release();
        return false;
    }
    return true;
}

void GpuFluidRenderer::release() noexcept {
    opaqueSceneCopyState_.release(device_);
    releaseGpuFluidBufferResources(device_, resources_);
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    linearClampSampler_ = nearestClampSampler_ = nullptr;
    cachedFallbackColorFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    pipelines_ = {};
    cachedRingPlacements_ = {};
    activeFrameIdentity_ = {};
    resourcesAllocated_ = fallbacksInitialized_ = pendingFallbacksInitialization_ = readyForCurrentFrame_ =
        indirectCommandsResetThisFrame_ = opaqueCulledThisFrame_ = translucentCulledThisFrame_ = hasOpaqueFluid_ =
            hasTranslucentFluid_ = usedPreviousFrameHiZForOpaqueThisFrame_ =
                usedCurrentFrameHiZForTranslucentThisFrame_ = false;
    lastSynthesisEncodeMilliseconds_ = lastCullEncodeMilliseconds_ = lastDrawEncodeMilliseconds_ = 0.0;
}

void GpuFluidRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && pendingFallbacksInitialization_) {
        fallbacksInitialized_ = true;
    } else if (!wasSubmitted) {
        if (pendingFallbacksInitialization_) {
            fallbacksInitialized_ = false;
        }
        for (auto& ring : cachedRingPlacements_) {
            ring.initialized = false;
        }
        readyForCurrentFrame_ = false;
        indirectCommandsResetThisFrame_ = false;
        opaqueCulledThisFrame_ = false;
        translucentCulledThisFrame_ = false;
    }
    pendingFallbacksInitialization_ = false;
}

bool GpuFluidRenderer::ensureResourcesAllocated() noexcept {
    if (resourcesAllocated_) {
        return true;
    }
    if (device_ == nullptr || !createGpuFluidBufferResources(device_, resources_)) {
        return false;
    }
    resourcesAllocated_ = true;
    return true;
}

bool GpuFluidRenderer::ensureFallbacksInitialized(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (fallbacksInitialized_ || pendingFallbacksInitialization_) {
        return true;
    }
    if (!clearGpuFluidFallbackTextures(device_, commandBuffer, resources_)) {
        return false;
    }
    pendingFallbacksInitialization_ = true;
    return true;
}

bool GpuFluidRenderer::ensureIndirectCommandsReset(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (indirectCommandsResetThisFrame_) {
        return true;
    }
    if (!gpuMeshlets::recordGpuIndirectCommandsResetPass(commandBuffer, pipelines_.resetIndirectPipeline,
                                                         resources_.indirectCommandsBuffer,
                                                         resources_.cullCountersBuffer, gpuFluidIndirectSlotCount)) {
        return false;
    }
    indirectCommandsResetThisFrame_ = true;
    return true;
}

bool GpuFluidRenderer::synthesizeDirtyRings(SDL_GPUCommandBuffer* commandBuffer, glm::dvec2 observerChartMeters,
                                            double planetRadiusMeters,
                                            const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms,
                                            SDL_GPUBuffer* columnContextClipmapBuffer,
                                            const terrain::sparseSdf::ColumnContextClipmapState& clipmapState,
                                            const world::SurfaceFrameIdentity& frameIdentity,
                                            std::uint32_t dirtyClipmapRingMask) noexcept {
    readyForCurrentFrame_ = false;
    indirectCommandsResetThisFrame_ = false;
    opaqueCulledThisFrame_ = false;
    translucentCulledThisFrame_ = false;
    hasOpaqueFluid_ = clipmapState.hasAnyOpaqueFluidCells;
    hasTranslucentFluid_ = clipmapState.hasAnyTranslucentFluidCells;
    usedPreviousFrameHiZForOpaqueThisFrame_ = false;
    usedCurrentFrameHiZForTranslucentThisFrame_ = false;
    lastSynthesisEncodeMilliseconds_ = 0.0;
    lastCullEncodeMilliseconds_ = 0.0;
    lastDrawEncodeMilliseconds_ = 0.0;
    if (device_ == nullptr || commandBuffer == nullptr || columnContextClipmapBuffer == nullptr ||
        (!hasOpaqueFluid_ && !hasTranslucentFluid_)) {
        return true;
    }
    if (!ensureResourcesAllocated() || !ensureFallbacksInitialized(commandBuffer)) {
        return false;
    }

    const auto started = std::chrono::steady_clock::now();
    const bool identityChanged =
        !activeFrameIdentity_.initialized || !activeFrameIdentity_.matchesSolidSurface(frameIdentity);
    if (activeFrameIdentity_ != frameIdentity) {
        activeFrameIdentity_ = frameIdentity;
    }
    const GpuFluidMeshletBuildUniforms buildUniforms = planGpuFluidMeshletRings(
        observerChartMeters, planetRadiusMeters, identityChanged, dirtyClipmapRingMask, cachedRingPlacements_);
    if (buildUniforms.dirtyRingMaskAndCounts.x != 0U &&
        !recordGpuFluidSynthesisPass(commandBuffer, pipelines_, resources_, gridUniforms, buildUniforms,
                                     columnContextClipmapBuffer)) {
        return false;
    }

    readyForCurrentFrame_ = true;
    lastSynthesisEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

bool GpuFluidRenderer::cullOpaqueFluid(SDL_GPUCommandBuffer* commandBuffer,
                                       const world::PlanetSurfaceUniforms& surfaceUniforms, float nearPlaneMeters,
                                       float farPlaneMeters, bool enablePreviousHiZ,
                                       SDL_GPUTexture* previousHiZPyramidTexture, std::uint32_t hiZWidthPixels,
                                       std::uint32_t hiZHeightPixels, std::uint32_t hiZMipCount,
                                       const glm::mat4& previousHiZViewProjection,
                                       const glm::vec3& previousHiZEyeProjectedMeters, float guardBandPixels,
                                       const std::optional<SDL_Rect>& previousViewport) noexcept {
    usedPreviousFrameHiZForOpaqueThisFrame_ = false;
    opaqueCulledThisFrame_ = false;
    if (!readyForCurrentFrame_ || commandBuffer == nullptr) {
        return true;
    }
    const auto started = std::chrono::steady_clock::now();
    if (!ensureIndirectCommandsReset(commandBuffer)) {
        return false;
    }
    if (hasOpaqueFluid_) {
        if (!recordGpuFluidOpaqueCull(commandBuffer, pipelines_, resources_, nearestClampSampler_, surfaceUniforms,
                                      nearPlaneMeters, farPlaneMeters, enablePreviousHiZ, previousHiZPyramidTexture,
                                      hiZWidthPixels, hiZHeightPixels, hiZMipCount, previousHiZViewProjection,
                                      previousHiZEyeProjectedMeters, guardBandPixels, previousViewport)) {
            return false;
        }
        opaqueCulledThisFrame_ = true;
        usedPreviousFrameHiZForOpaqueThisFrame_ = enablePreviousHiZ && previousHiZPyramidTexture != nullptr &&
                                                  hiZWidthPixels > 0U && hiZHeightPixels > 0U && hiZMipCount > 0U;
    }

    lastCullEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

void GpuFluidRenderer::dispatchCullTranslucentFluidIntoComputePass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePass* computePass,
    const world::PlanetSurfaceUniforms& surfaceUniforms, float nearPlaneMeters, float farPlaneMeters,
    SDL_GPUTexture* currentHiZPyramidTexture, std::uint32_t hiZWidthPixels, std::uint32_t hiZHeightPixels,
    std::uint32_t hiZMipCount, const std::optional<SDL_Rect>& viewport) noexcept {
    usedCurrentFrameHiZForTranslucentThisFrame_ = false;
    translucentCulledThisFrame_ = false;
    if (!readyForCurrentFrame_ || !hasTranslucentFluid_ || !indirectCommandsResetThisFrame_ ||
        commandBuffer == nullptr || computePass == nullptr) {
        return;
    }
    const auto started = std::chrono::steady_clock::now();
    dispatchGpuFluidMeshletCullIntoComputePass(
        commandBuffer, computePass, pipelines_, resources_, nearestClampSampler_, surfaceUniforms,
        gpuFluidKindTranslucent, gpuFluidIndirectSlotTranslucentCamera, nearPlaneMeters, farPlaneMeters, true,
        currentHiZPyramidTexture, hiZWidthPixels, hiZHeightPixels, hiZMipCount, surfaceUniforms.viewProjection,
        glm::vec3(0.0f), 0.0f, 2.0e-5f, viewport);
    translucentCulledThisFrame_ = true;
    usedCurrentFrameHiZForTranslucentThisFrame_ =
        currentHiZPyramidTexture != nullptr && hiZWidthPixels > 0U && hiZHeightPixels > 0U && hiZMipCount > 0U;
    lastCullEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
}

bool GpuFluidRenderer::cullTranslucentFluidAgainstHiZ(
    SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms, float nearPlaneMeters,
    float farPlaneMeters, SDL_GPUTexture* currentHiZPyramidTexture, std::uint32_t hiZWidthPixels,
    std::uint32_t hiZHeightPixels, std::uint32_t hiZMipCount, const std::optional<SDL_Rect>& viewport) noexcept {
    usedCurrentFrameHiZForTranslucentThisFrame_ = false;
    translucentCulledThisFrame_ = false;
    if (!readyForCurrentFrame_ || !hasTranslucentFluid_ || commandBuffer == nullptr) {
        return true;
    }
    const auto started = std::chrono::steady_clock::now();
    if (!ensureIndirectCommandsReset(commandBuffer)) {
        return false;
    }
    if (!recordGpuFluidTranslucentHiZCull(commandBuffer, pipelines_, resources_, nearestClampSampler_, surfaceUniforms,
                                          nearPlaneMeters, farPlaneMeters, currentHiZPyramidTexture, hiZWidthPixels,
                                          hiZHeightPixels, hiZMipCount, viewport)) {
        return false;
    }
    translucentCulledThisFrame_ = true;
    usedCurrentFrameHiZForTranslucentThisFrame_ =
        currentHiZPyramidTexture != nullptr && hiZWidthPixels > 0U && hiZHeightPixels > 0U && hiZMipCount > 0U;

    lastCullEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

void GpuFluidRenderer::drawOpaqueVisibility(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                            const world::PlanetSurfaceUniforms& surfaceUniforms,
                                            SDL_GPUBuffer* staticMeshletIndexBuffer) const noexcept {
    if (!readyForCurrentFrame_ || !hasOpaqueFluid_ || !opaqueCulledThisFrame_ || renderPass == nullptr ||
        commandBuffer == nullptr || staticMeshletIndexBuffer == nullptr) {
        return;
    }
    const auto started = std::chrono::steady_clock::now();
    recordGpuFluidOpaqueIndexedIndirectDraw(renderPass, commandBuffer, pipelines_.opaqueVisibilityPipeline, resources_,
                                            surfaceUniforms, staticMeshletIndexBuffer,
                                            gpuFluidIndirectSlotOpaqueCamera);
    lastDrawEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
}

void GpuFluidRenderer::attachOpaqueVisibilityChannelBindings(
    visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut,
    SDL_GPUBuffer* staticMeshletIndexBuffer) const noexcept {
    if (!readyForCurrentFrame_ || !hasOpaqueFluid_ || staticMeshletIndexBuffer == nullptr) {
        return;
    }
    channelBindingsInOut.activeChannelMask |=
        visibilityBuffer::visibilityChannelBitMask(visibilityBuffer::VisibilityChannelIdentifier::OpaqueFluid);
    channelBindingsInOut.opaqueFluidVertexBuffer = resources_.fluidMeshletVerticesBuffer;
    channelBindingsInOut.opaqueFluidIndexBuffer = staticMeshletIndexBuffer;
}

bool GpuFluidRenderer::drawTranslucentFluidPass(const GpuFluidTranslucentPassInputs& passInputs) noexcept {
    if (!readyForCurrentFrame_ || !hasTranslucentFluid_ || passInputs.commandBuffer == nullptr ||
        passInputs.colorTarget == nullptr || passInputs.depthTarget == nullptr ||
        passInputs.surfaceClipmap == nullptr || passInputs.volumetricCloudNoise == nullptr ||
        passInputs.oceanWaveFieldTextures == nullptr || passInputs.atmosphereLookupTextures == nullptr ||
        passInputs.surfaceUniforms == nullptr || passInputs.explorerView == nullptr ||
        passInputs.staticMeshletIndexBuffer == nullptr || graphicsDevice_ == nullptr) {
        return true;
    }
    if (!translucentCulledThisFrame_) {
        const std::optional<SDL_Rect> activeViewport =
            passInputs.viewport != nullptr ? std::optional<SDL_Rect>{*passInputs.viewport} : std::nullopt;
        if (!cullTranslucentFluidAgainstHiZ(passInputs.commandBuffer, *passInputs.surfaceUniforms,
                                            passInputs.nearPlaneMeters, passInputs.farPlaneMeters, nullptr, 0U, 0U, 0U,
                                            activeViewport)) {
            return false;
        }
    }
    const auto started = std::chrono::steady_clock::now();
    if (!detail::recordGpuFluidTranslucentRenderPass(*graphicsDevice_, device_, cachedFallbackColorFormat_,
                                                     linearClampSampler_, nearestClampSampler_, pipelines_, resources_,
                                                     opaqueSceneCopyState_, passInputs)) {
        return false;
    }

    lastDrawEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

} // namespace derivean::render::gpuFluid
