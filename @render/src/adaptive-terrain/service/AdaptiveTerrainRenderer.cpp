#include "adaptive-terrain/service/AdaptiveTerrainRenderer.hpp"

#include "adaptive-terrain/fn/AcquireAdaptiveTerrainPipelines.hpp"
#include "adaptive-terrain/fn/AdaptiveTerrainResourceHelpers.hpp"
#include "adaptive-terrain/fn/RecordAdaptiveTerrainPasses.hpp"
#include "adaptive-terrain/fn/RecordAdaptiveTerrainSoftwareRasterPasses.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <chrono>
#include <cstdint>

namespace derivean::render::adaptiveTerrain {

AdaptiveTerrainRenderer::~AdaptiveTerrainRenderer() {
    release();
}

bool AdaptiveTerrainRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    nearestClampSampler_ = graphicsDevice.nearestClampSampler();
    if (device_ == nullptr || nearestClampSampler_ == nullptr) {
        release();
        return false;
    }
    pipelines_ = acquireAdaptiveTerrainPipelineSet(graphicsDevice);
    if (!pipelines_.isComplete()) {
        release();
        return false;
    }
    return true;
}

void AdaptiveTerrainRenderer::releaseBufferResources() noexcept {
    detail::releaseAdaptiveTerrainResources(device_, resources_);
    staticResourcesUploaded_ = false;
    pendingStaticUpload_ = false;
    readyForCurrentFrame_ = false;
    usedPreviousFrameHiZThisFrame_ = false;
    softwareRasterPreparedThisFrame_ = false;
}

void AdaptiveTerrainRenderer::release() noexcept {
    releaseBufferResources();
    pipelines_ = {};
    device_ = nullptr;
    nearestClampSampler_ = nullptr;
    activeFrameSlotIndex_ = 0U;
    lastBuildEncodeMilliseconds_ = 0.0;
}

void AdaptiveTerrainRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && pendingStaticUpload_) {
        staticResourcesUploaded_ = true;
    } else if (!wasSubmitted) {
        if (pendingStaticUpload_) {
            staticResourcesUploaded_ = false;
        }
        readyForCurrentFrame_ = false;
        usedPreviousFrameHiZThisFrame_ = false;
        softwareRasterPreparedThisFrame_ = false;
    }
    pendingStaticUpload_ = false;
}

bool AdaptiveTerrainRenderer::ensureResourcesUploaded(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (staticResourcesUploaded_ || pendingStaticUpload_) {
        return resources_.isComplete();
    }
    if (device_ == nullptr || commandBuffer == nullptr) {
        return false;
    }
    if (!resources_.isComplete() && !detail::allocateAdaptiveTerrainResources(device_, resources_)) {
        return false;
    }
    if (!detail::uploadAdaptiveTerrainStaticResources(device_, commandBuffer, resources_)) {
        return false;
    }
    pendingStaticUpload_ = true;
    return true;
}

bool AdaptiveTerrainRenderer::prepareAndBuildFrame(
    SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms, SDL_GPUBuffer* columnContextClipmapBuffer,
    const terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings& liveMesoBindings,
    const AdaptiveTerrainHiZCullingInputs& hiZCullingInputs, double planetRadiusMeters,
    float verticalFieldOfViewRadians, std::uint32_t viewportHeightPixels, float observerAltitudeMeters) noexcept {
    readyForCurrentFrame_ = false;
    usedPreviousFrameHiZThisFrame_ = false;
    softwareRasterPreparedThisFrame_ = false;
    lastBuildEncodeMilliseconds_ = 0.0;
    if (device_ == nullptr || commandBuffer == nullptr || columnContextClipmapBuffer == nullptr ||
        nearestClampSampler_ == nullptr || !pipelines_.isComplete() ||
        liveMesoBindings.elevationDeltaMetersArray == nullptr || liveMesoBindings.linearClampSampler == nullptr) {
        return true;
    }
    if (!ensureResourcesUploaded(commandBuffer)) {
        return false;
    }
    activeFrameSlotIndex_ = (activeFrameSlotIndex_ + 1U) % adaptiveTerrainFrameSlotCount;
    const AdaptiveTerrainFrameSlot& frameSlot = resources_.frameSlots[activeFrameSlotIndex_];

    const auto started = std::chrono::steady_clock::now();
    if (!recordAdaptiveTerrainSubdivideAndBuildPasses(
            commandBuffer, pipelines_, frameSlot, resources_.dummyIndirectDispatchBuffer, resources_.fallbackHiZTexture,
            nearestClampSampler_, surfaceUniforms, gridUniforms, columnContextClipmapBuffer, liveMesoBindings,
            hiZCullingInputs, planetRadiusMeters, verticalFieldOfViewRadians, viewportHeightPixels,
            observerAltitudeMeters, usedPreviousFrameHiZThisFrame_)) {
        return false;
    }
    readyForCurrentFrame_ = true;
    lastBuildEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

bool AdaptiveTerrainRenderer::classifyVisibilityRasterQueues(
    SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms, bool enableSoftwareRasterizer,
    float maximumTriangleSpanPixelsOverride, float maximumMeshletExtentPixelsOverride) noexcept {
    softwareRasterPreparedThisFrame_ = false;
    if (!readyForCurrentFrame_ || commandBuffer == nullptr || !pipelines_.isComplete()) {
        return true;
    }
    const AdaptiveTerrainFrameSlot& frameSlot = resources_.frameSlots[activeFrameSlotIndex_];
    return recordAdaptiveTerrainClassifyRasterQueuesPasses(
        commandBuffer, pipelines_, frameSlot, surfaceUniforms, cameraFrameUniforms, enableSoftwareRasterizer,
        maximumTriangleSpanPixelsOverride, maximumMeshletExtentPixelsOverride);
}

bool AdaptiveTerrainRenderer::recordSoftwareRasterizeVisibility(
    SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    SDL_GPUBuffer* softwareVisibilityBuffer) noexcept {
    softwareRasterPreparedThisFrame_ = false;
    if (!readyForCurrentFrame_ || commandBuffer == nullptr || softwareVisibilityBuffer == nullptr ||
        !pipelines_.isComplete()) {
        return true;
    }
    const AdaptiveTerrainFrameSlot& frameSlot = resources_.frameSlots[activeFrameSlotIndex_];
    if (!recordAdaptiveTerrainSoftwareRasterDispatchPasses(
            commandBuffer, pipelines_, frameSlot, softwareVisibilityBuffer, surfaceUniforms, cameraFrameUniforms)) {
        return false;
    }
    softwareRasterPreparedThisFrame_ = true;
    return true;
}

bool AdaptiveTerrainRenderer::classifyAndSoftwareRasterizeVisibility(
    SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms, SDL_GPUBuffer* softwareVisibilityBuffer,
    bool enableSoftwareRasterizer, float maximumTriangleSpanPixelsOverride,
    float maximumMeshletExtentPixelsOverride) noexcept {
    const bool runSoftwareRasterizer = enableSoftwareRasterizer && softwareVisibilityBuffer != nullptr;
    if (!classifyVisibilityRasterQueues(commandBuffer, surfaceUniforms, cameraFrameUniforms, runSoftwareRasterizer,
                                        maximumTriangleSpanPixelsOverride, maximumMeshletExtentPixelsOverride)) {
        return false;
    }
    if (!runSoftwareRasterizer) {
        return true;
    }
    return recordSoftwareRasterizeVisibility(commandBuffer, surfaceUniforms, cameraFrameUniforms,
                                             softwareVisibilityBuffer);
}

void AdaptiveTerrainRenderer::drawVisibility(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                             const world::PlanetSurfaceUniforms& surfaceUniforms) const noexcept {
    if (!readyForCurrentFrame_ || renderPass == nullptr || commandBuffer == nullptr ||
        pipelines_.visibilityPipeline == nullptr) {
        return;
    }
    recordAdaptiveTerrainIndirectDraw(renderPass, commandBuffer, pipelines_.visibilityPipeline,
                                      resources_.frameSlots[activeFrameSlotIndex_], resources_.staticPatchIndexBuffer,
                                      surfaceUniforms);
}

void AdaptiveTerrainRenderer::attachVisibilityChannelBindings(
    visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut, SDL_GPUBuffer* columnContextClipmapBuffer,
    SDL_GPUBuffer* stackRecipesBuffer, SDL_GPUBuffer* stratigraphyRecordsBuffer,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms) const noexcept {
    if (!readyForCurrentFrame_ || columnContextClipmapBuffer == nullptr || stackRecipesBuffer == nullptr ||
        stratigraphyRecordsBuffer == nullptr) {
        return;
    }
    const AdaptiveTerrainFrameSlot& frameSlot = resources_.frameSlots[activeFrameSlotIndex_];
    channelBindingsInOut.activeChannelMask |=
        visibilityBuffer::visibilityChannelBitMask(visibilityBuffer::VisibilityChannelIdentifier::GpuTerrainMeshlet);
    channelBindingsInOut.gpuTerrainMeshletVertexBuffer = frameSlot.patchVerticesBuffer;
    channelBindingsInOut.gpuTerrainMeshletQuantizationBoundsBuffer = frameSlot.patchQuantizationBoundsBuffer;
    channelBindingsInOut.gpuTerrainMeshletIndexBuffer = resources_.staticPatchIndexBuffer;
    channelBindingsInOut.columnContextClipmapBuffer = columnContextClipmapBuffer;
    channelBindingsInOut.stackRecipesBuffer = stackRecipesBuffer;
    channelBindingsInOut.stratigraphyRecordsBuffer = stratigraphyRecordsBuffer;
    channelBindingsInOut.sparseSdfGridUniforms = &gridUniforms;
}

} // namespace derivean::render::adaptiveTerrain
