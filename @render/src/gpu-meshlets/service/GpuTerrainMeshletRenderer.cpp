#include "gpu-meshlets/service/GpuTerrainMeshletRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu-meshlets/fn/PlanGpuTerrainMeshletRings.hpp"
#include "gpu-meshlets/fn/RecordGpuTerrainMeshletPasses.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <chrono>

namespace derivean::render::gpuMeshlets {

GpuTerrainMeshletRenderer::~GpuTerrainMeshletRenderer() {
    release();
}

bool GpuTerrainMeshletRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    nearestClampSampler_ = graphicsDevice.nearestClampSampler();
    if (device_ == nullptr || nearestClampSampler_ == nullptr) {
        release();
        return false;
    }
    pipelines_ = acquireGpuTerrainMeshletPipelineSet(graphicsDevice);
    if (!pipelines_.isComplete()) {
        release();
        return false;
    }
    return true;
}

void GpuTerrainMeshletRenderer::release() noexcept {
    releaseGpuTerrainMeshletBufferResources(device_, resources_);
    device_ = nullptr;
    nearestClampSampler_ = nullptr;
    pipelines_ = {};
    cachedRingPlacements_ = {};
    activeFrameIdentity_ = {};
    staticResourcesInitialized_ = pendingStaticResourcesInitialization_ = readyForCurrentFrame_ =
        usedTwoPassHiZThisFrame_ = false;
    lastSynthesisEncodeMilliseconds_ = lastCullEncodeMilliseconds_ = lastDrawEncodeMilliseconds_ = 0.0;
}

void GpuTerrainMeshletRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && pendingStaticResourcesInitialization_) {
        staticResourcesInitialized_ = true;
    } else if (!wasSubmitted) {
        if (pendingStaticResourcesInitialization_) {
            staticResourcesInitialized_ = false;
        }
        for (auto& ring : cachedRingPlacements_) {
            ring.initialized = false;
        }
        readyForCurrentFrame_ = false;
    }
    pendingStaticResourcesInitialization_ = false;
}

bool GpuTerrainMeshletRenderer::ensureStaticResourcesUploaded(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (staticResourcesInitialized_ || pendingStaticResourcesInitialization_) {
        return true;
    }
    if (resources_.staticIndexBuffer == nullptr && !createGpuTerrainMeshletBufferResources(device_, resources_)) {
        return false;
    }
    if (!uploadStaticTerrainMeshletIndexTable(device_, commandBuffer, resources_)) {
        return false;
    }
    pendingStaticResourcesInitialization_ = true;
    return true;
}

bool GpuTerrainMeshletRenderer::synthesizeDirtyRings(
    SDL_GPUCommandBuffer* commandBuffer, glm::dvec2 observerChartMeters, double planetRadiusMeters,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms, SDL_GPUBuffer* columnContextClipmapBuffer,
    const world::SurfaceFrameIdentity& frameIdentity, std::uint32_t dirtyClipmapRingMask,
    const terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings& liveMesoBindings) noexcept {
    readyForCurrentFrame_ = false;
    lastSynthesisEncodeMilliseconds_ = 0.0;
    lastCullEncodeMilliseconds_ = 0.0;
    lastDrawEncodeMilliseconds_ = 0.0;
    if (device_ == nullptr || commandBuffer == nullptr || columnContextClipmapBuffer == nullptr ||
        pipelines_.buildMeshletsPipeline == nullptr || liveMesoBindings.elevationDeltaMetersArray == nullptr ||
        liveMesoBindings.linearClampSampler == nullptr) {
        return true;
    }
    if (!ensureStaticResourcesUploaded(commandBuffer)) {
        return false;
    }

    const auto started = std::chrono::steady_clock::now();
    const bool identityChanged =
        !activeFrameIdentity_.initialized || !activeFrameIdentity_.matchesSolidSurface(frameIdentity);
    if (identityChanged) {
        activeFrameIdentity_ = frameIdentity;
    }
    const GpuTerrainMeshletBuildUniforms buildUniforms = planGpuTerrainMeshletRings(
        observerChartMeters, planetRadiusMeters, identityChanged, dirtyClipmapRingMask, cachedRingPlacements_);

    if (buildUniforms.dirtyRingMaskAndCounts.x != 0U &&
        !recordGpuTerrainMeshletSynthesisPass(commandBuffer, pipelines_, resources_, gridUniforms, buildUniforms,
                                              columnContextClipmapBuffer, liveMesoBindings)) {
        return false;
    }

    readyForCurrentFrame_ = true;
    lastSynthesisEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

bool GpuTerrainMeshletRenderer::cullCameraPassOneAndShadows(
    SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const world::CascadeShadowFramePlan& shadowPlan, const glm::vec3& observerChartMeters,
    float bandACutoutRadiusMeters, float nearPlaneMeters, float farPlaneMeters, bool usePreviousFrameHiZ,
    SDL_GPUTexture* hiZPyramidTexture, std::uint32_t hiZWidthPixels, std::uint32_t hiZHeightPixels,
    std::uint32_t hiZMipCount, const glm::mat4& previousHiZViewProjection,
    const glm::vec3& previousHiZEyeProjectedMeters, const std::optional<SDL_Rect>& viewport) noexcept {
    usedTwoPassHiZThisFrame_ = false;
    if (!readyForCurrentFrame_ || commandBuffer == nullptr) {
        return true;
    }
    const auto started = std::chrono::steady_clock::now();
    if (!recordGpuIndirectCommandsResetPass(commandBuffer, pipelines_.resetIndirectPipeline,
                                            resources_.indirectCommandsBuffer, resources_.cullCountersBuffer,
                                            gpuTerrainIndirectSlotCount)) {
        return false;
    }
    const bool enableHiZ = usePreviousFrameHiZ && hiZPyramidTexture != nullptr && hiZWidthPixels > 0U &&
                           hiZHeightPixels > 0U && hiZMipCount > 0U;
    if (!recordGpuTerrainMeshletPassOneAndShadowCulls(
            commandBuffer, pipelines_, resources_, nearestClampSampler_, surfaceUniforms, shadowPlan,
            observerChartMeters, bandACutoutRadiusMeters, nearPlaneMeters, farPlaneMeters, enableHiZ, hiZPyramidTexture,
            hiZWidthPixels, hiZHeightPixels, hiZMipCount, previousHiZViewProjection, previousHiZEyeProjectedMeters,
            viewport)) {
        return false;
    }

    usedTwoPassHiZThisFrame_ = enableHiZ;
    lastCullEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

bool GpuTerrainMeshletRenderer::cullCameraPassTwoDisoccluded(
    SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const glm::vec3& observerChartMeters, float bandACutoutRadiusMeters, float nearPlaneMeters, float farPlaneMeters,
    SDL_GPUTexture* currentHiZPyramidTexture, std::uint32_t hiZWidthPixels, std::uint32_t hiZHeightPixels,
    std::uint32_t hiZMipCount, const std::optional<SDL_Rect>& viewport) noexcept {
    if (!readyForCurrentFrame_ || !usedTwoPassHiZThisFrame_ || commandBuffer == nullptr ||
        currentHiZPyramidTexture == nullptr) {
        return true;
    }
    const auto started = std::chrono::steady_clock::now();
    if (!recordGpuTerrainMeshletPassTwoDisocclusionCull(commandBuffer, pipelines_, resources_, nearestClampSampler_,
                                                        surfaceUniforms, observerChartMeters, bandACutoutRadiusMeters,
                                                        nearPlaneMeters, farPlaneMeters, currentHiZPyramidTexture,
                                                        hiZWidthPixels, hiZHeightPixels, hiZMipCount, viewport)) {
        return false;
    }

    lastCullEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

void GpuTerrainMeshletRenderer::drawVisibilityPassOne(SDL_GPURenderPass* renderPass,
                                                      SDL_GPUCommandBuffer* commandBuffer,
                                                      const world::PlanetSurfaceUniforms& surfaceUniforms,
                                                      const glm::vec3& observerChartMeters,
                                                      float bandACutoutRadiusMeters) const noexcept {
    if (!readyForCurrentFrame_ || renderPass == nullptr || commandBuffer == nullptr) {
        return;
    }
    const auto started = std::chrono::steady_clock::now();
    SDL_GPUGraphicsPipeline* const activePipeline =
        bandACutoutRadiusMeters > 1.0f ? pipelines_.visibilityPipeline : pipelines_.visibilityNoCutoutPipeline;
    recordGpuTerrainMeshletIndexedIndirectDraw(renderPass, commandBuffer, activePipeline, resources_, surfaceUniforms,
                                               gpuTerrainIndirectSlotCameraPassOne, observerChartMeters,
                                               bandACutoutRadiusMeters);
    lastDrawEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
}

void GpuTerrainMeshletRenderer::drawVisibilityPassTwo(SDL_GPURenderPass* renderPass,
                                                      SDL_GPUCommandBuffer* commandBuffer,
                                                      const world::PlanetSurfaceUniforms& surfaceUniforms,
                                                      const glm::vec3& observerChartMeters,
                                                      float bandACutoutRadiusMeters) const noexcept {
    if (!readyForCurrentFrame_ || !usedTwoPassHiZThisFrame_ || renderPass == nullptr || commandBuffer == nullptr) {
        return;
    }
    const auto started = std::chrono::steady_clock::now();
    SDL_GPUGraphicsPipeline* const activePipeline =
        bandACutoutRadiusMeters > 1.0f ? pipelines_.visibilityPipeline : pipelines_.visibilityNoCutoutPipeline;
    recordGpuTerrainMeshletIndexedIndirectDraw(renderPass, commandBuffer, activePipeline, resources_, surfaceUniforms,
                                               gpuTerrainIndirectSlotCameraPassTwo, observerChartMeters,
                                               bandACutoutRadiusMeters);
    lastDrawEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
}

void GpuTerrainMeshletRenderer::drawShadowCascade(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                                  const world::PlanetSurfaceUniforms& cascadeUniforms,
                                                  const glm::vec3& observerChartMeters,
                                                  std::uint32_t cascadeIndex) const noexcept {
    if (!readyForCurrentFrame_ || renderPass == nullptr || commandBuffer == nullptr ||
        cascadeIndex >= gpuTerrainShadowCascadeCount) {
        return;
    }
    recordGpuTerrainMeshletIndexedIndirectDraw(renderPass, commandBuffer, pipelines_.shadowDepthPipeline, resources_,
                                               cascadeUniforms, gpuTerrainIndirectSlotShadowCascadeBase + cascadeIndex,
                                               observerChartMeters, 0.0f);
}

void GpuTerrainMeshletRenderer::attachVisibilityChannelBindings(
    visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut, SDL_GPUBuffer* columnContextClipmapBuffer,
    SDL_GPUBuffer* stackRecipesBuffer, SDL_GPUBuffer* stratigraphyRecordsBuffer,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms) const noexcept {
    if (!readyForCurrentFrame_ || columnContextClipmapBuffer == nullptr || stackRecipesBuffer == nullptr ||
        stratigraphyRecordsBuffer == nullptr) {
        return;
    }
    channelBindingsInOut.activeChannelMask |=
        visibilityBuffer::visibilityChannelBitMask(visibilityBuffer::VisibilityChannelIdentifier::GpuTerrainMeshlet);
    channelBindingsInOut.gpuTerrainMeshletVertexBuffer = resources_.meshletVerticesBuffer;
    channelBindingsInOut.gpuTerrainMeshletIndexBuffer = resources_.staticIndexBuffer;
    channelBindingsInOut.columnContextClipmapBuffer = columnContextClipmapBuffer;
    channelBindingsInOut.stackRecipesBuffer = stackRecipesBuffer;
    channelBindingsInOut.stratigraphyRecordsBuffer = stratigraphyRecordsBuffer;
    channelBindingsInOut.sparseSdfGridUniforms = &gridUniforms;
}

} // namespace derivean::render::gpuMeshlets
