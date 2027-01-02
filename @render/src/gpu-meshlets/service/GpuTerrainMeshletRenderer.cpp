// Cohesive RAII GPU meshlet synthesis, two-pass Hi-Z occlusion culling, two-queue HW/SW software rasterization, and
// Visibility Buffer indirect draw coordinator for the 14-ring Band B/C GPU terrain meshlet renderer (265 lines).
#include "gpu-meshlets/service/GpuTerrainMeshletRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu-meshlets/fn/PlanGpuTerrainMeshletRings.hpp"
#include "gpu-meshlets/fn/RecordGpuMeshletSoftwareRasterPasses.hpp"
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

bool GpuTerrainMeshletRenderer::cullCameraPassOne(
    SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const glm::vec3& observerChartMeters, float bandACutoutRadiusMeters, float nearPlaneMeters, float farPlaneMeters,
    bool usePreviousFrameHiZ, SDL_GPUTexture* hiZPyramidTexture, std::uint32_t hiZWidthPixels,
    std::uint32_t hiZHeightPixels, std::uint32_t hiZMipCount, const glm::mat4& previousHiZViewProjection,
    const glm::vec3& previousHiZEyeProjectedMeters, const std::optional<SDL_Rect>& viewport,
    std::uint32_t renderTargetWidthPixels, std::uint32_t renderTargetHeightPixels,
    float softwareRasterMaximumTriangleSpanPixels, float softwareRasterMaximumMeshletExtentPixels) noexcept {
    usedTwoPassHiZThisFrame_ = false;
    if (!readyForCurrentFrame_ || commandBuffer == nullptr) {
        return true;
    }
    const auto started = std::chrono::steady_clock::now();
    if (!recordGpuIndirectCommandsResetPass(commandBuffer, pipelines_.resetIndirectPipeline,
                                            resources_.indirectCommandsBuffer, resources_.cullCountersBuffer,
                                            gpuTerrainIndirectSlotCount, true)) {
        return false;
    }
    const bool enableHiZ = usePreviousFrameHiZ && hiZPyramidTexture != nullptr && hiZWidthPixels > 0U &&
                           hiZHeightPixels > 0U && hiZMipCount > 0U;
    if (!recordGpuTerrainMeshletPassOneCull(
            commandBuffer, pipelines_, resources_, nearestClampSampler_, surfaceUniforms, observerChartMeters,
            bandACutoutRadiusMeters, nearPlaneMeters, farPlaneMeters, enableHiZ, hiZPyramidTexture, hiZWidthPixels,
            hiZHeightPixels, hiZMipCount, previousHiZViewProjection, previousHiZEyeProjectedMeters, viewport,
            renderTargetWidthPixels, renderTargetHeightPixels, softwareRasterMaximumTriangleSpanPixels,
            softwareRasterMaximumMeshletExtentPixels)) {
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
    std::uint32_t hiZMipCount, const std::optional<SDL_Rect>& viewport, std::uint32_t renderTargetWidthPixels,
    std::uint32_t renderTargetHeightPixels, float softwareRasterMaximumTriangleSpanPixels,
    float softwareRasterMaximumMeshletExtentPixels) noexcept {
    if (!readyForCurrentFrame_ || !usedTwoPassHiZThisFrame_ || commandBuffer == nullptr ||
        currentHiZPyramidTexture == nullptr) {
        return true;
    }
    const auto started = std::chrono::steady_clock::now();
    if (!recordGpuTerrainMeshletPassTwoDisocclusionCull(
            commandBuffer, pipelines_, resources_, nearestClampSampler_, surfaceUniforms, observerChartMeters,
            bandACutoutRadiusMeters, nearPlaneMeters, farPlaneMeters, currentHiZPyramidTexture, hiZWidthPixels,
            hiZHeightPixels, hiZMipCount, viewport, renderTargetWidthPixels, renderTargetHeightPixels,
            softwareRasterMaximumTriangleSpanPixels, softwareRasterMaximumMeshletExtentPixels)) {
        return false;
    }

    lastCullEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

bool GpuTerrainMeshletRenderer::recordSoftwareRasterizePassOne(
    SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    SDL_GPUBuffer* softwareVisibilityBuffer) const noexcept {
    if (!readyForCurrentFrame_ || commandBuffer == nullptr || softwareVisibilityBuffer == nullptr) {
        return true;
    }
    return recordGpuMeshletSoftwareRasterPasses(
        commandBuffer, surfaceUniforms, cameraFrameUniforms,
        GpuMeshletSoftwareRasterDispatchInputs{
            .clearSoftwareVisibilityPipeline = pipelines_.clearSoftwareVisibilityPipeline,
            .softwareRasterizePipeline = pipelines_.softwareRasterizePipeline,
            .softwareVisibilityBuffer = softwareVisibilityBuffer,
            .softwareVisibleMeshletIndicesBuffer = resources_.softwareVisibleMeshletIndicesBuffer,
            .meshletVerticesBuffer = resources_.meshletVerticesBuffer,
            .meshletQuantizationBoundsBuffer = resources_.meshletQuantizationBoundsBuffer,
            .indirectDispatchBuffer = resources_.cullCountersBuffer,
            .softwareListBaseOffset = 0U,
            .softwareCountWordOffset = gpuTerrainSoftwarePassOneDispatchWordOffset,
            .softwareDispatchByteOffset = gpuTerrainSoftwarePassOneDispatchByteOffset,
            .clearDispatchByteOffset = gpuTerrainSoftwareClearDispatchByteOffset,
            .maximumMeshletCount = gpuTerrainMeshletTotalCount,
            .recordClearPass = true,
        });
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
    // Draw all non-straddling meshlets (Rings 1..13 + outer Ring 0) FIRST with zero-discard Hardware Early-Z.
    recordGpuTerrainMeshletIndexedIndirectDraw(renderPass, commandBuffer, pipelines_.visibilityNoCutoutPipeline,
                                               resources_, surfaceUniforms, gpuTerrainIndirectSlotCameraPassOneNoCutout,
                                               observerChartMeters, 0.0f);
    if (bandACutoutRadiusMeters > 1.0f) {
        recordGpuTerrainMeshletIndexedIndirectDraw(renderPass, commandBuffer, pipelines_.visibilityPipeline, resources_,
                                                   surfaceUniforms, gpuTerrainIndirectSlotCameraPassOneCutout,
                                                   observerChartMeters, bandACutoutRadiusMeters);
    }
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
    recordGpuTerrainMeshletIndexedIndirectDraw(renderPass, commandBuffer, pipelines_.visibilityNoCutoutPipeline,
                                               resources_, surfaceUniforms, gpuTerrainIndirectSlotCameraPassTwoNoCutout,
                                               observerChartMeters, 0.0f);
    if (bandACutoutRadiusMeters > 1.0f) {
        recordGpuTerrainMeshletIndexedIndirectDraw(renderPass, commandBuffer, pipelines_.visibilityPipeline, resources_,
                                                   surfaceUniforms, gpuTerrainIndirectSlotCameraPassTwoCutout,
                                                   observerChartMeters, bandACutoutRadiusMeters);
    }
    lastDrawEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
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
    channelBindingsInOut.gpuTerrainMeshletQuantizationBoundsBuffer = resources_.meshletQuantizationBoundsBuffer;
    channelBindingsInOut.gpuTerrainMeshletIndexBuffer = resources_.staticIndexBuffer;
    channelBindingsInOut.columnContextClipmapBuffer = columnContextClipmapBuffer;
    channelBindingsInOut.stackRecipesBuffer = stackRecipesBuffer;
    channelBindingsInOut.stratigraphyRecordsBuffer = stratigraphyRecordsBuffer;
    channelBindingsInOut.sparseSdfGridUniforms = &gridUniforms;
}

} // namespace derivean::render::gpuMeshlets
