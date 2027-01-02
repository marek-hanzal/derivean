// Cohesive RAII GPU service (253 lines): owns lazy-initialized 3D surfel scatter/tile-bin/raster compute pipelines,
// persistent brick/surfel/tile-list GPU buffers, and readback synchronization for Band A volumetric surfels.
#include "gpu-surfels/service/GpuSurfelRenderer.hpp"

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu-meshlets/fn/ExtractFrustumPlanes.hpp"
#include "gpu-meshlets/fn/GpuTerrainMeshletBufferResources.hpp"
#include "gpu-surfels/fn/CollectActiveSurfelBricks.hpp"
#include "gpu-surfels/fn/RecordGpuSurfelRasterPasses.hpp"
#include "gpu-surfels/fn/RecordGpuSurfelScatterPasses.hpp"
#include "gpu-surfels/schema/GpuSurfelFrameUniforms.hpp"
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>

namespace derivean::render::gpuSurfels {

GpuSurfelRenderer::~GpuSurfelRenderer() {
    release();
}

bool GpuSurfelRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return supported_;
    }
    graphicsDevice_ = &graphicsDevice;
    device_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    nearestClampSampler_ = graphicsDevice.nearestClampSampler();
    if (device_ == nullptr || linearClampSampler_ == nullptr || nearestClampSampler_ == nullptr) {
        release();
        return false;
    }

    // Lazily acquire compute pipelines and allocate GPU buffers on first active surfel pass so landings with surfels
    // disabled or zero active bricks incur zero surfel PSO acquisition or buffer overhead.
    pipelinesInitialized_ = false;
    supported_ = true;
    needsFullActiveRescatter_ = true;
    return true;
}

bool GpuSurfelRenderer::ensurePipelinesInitialized() noexcept {
    if (pipelinesInitialized_) {
        return true;
    }
    if (graphicsDevice_ == nullptr || !supported_) {
        return false;
    }
    pipelines_ = acquireGpuSurfelPipelineSet(*graphicsDevice_);
    if (!pipelines_.isComplete()) {
        std::fprintf(stderr, "[gpu-surfels] failed initializing compute pipelines.\n");
        pipelines_ = {};
        supported_ = false;
        return false;
    }
    pipelinesInitialized_ = true;
    return true;
}

void GpuSurfelRenderer::release() noexcept {
    releaseGpuSurfelBufferResources(device_, resources_);
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    linearClampSampler_ = nearestClampSampler_ = nullptr;
    pipelines_ = {};
    supported_ = pipelinesInitialized_ = resourcesAllocated_ = activeForCurrentFrame_ = hasPendingGpuSubmission_ =
        false;
    needsFullActiveRescatter_ = true;
    synchronizedBrickPoolGeneration_ = 0U;
    activeBrickCount_ = lastScatteredBrickCount_ = 0U;
    lastScatterEncodeMilliseconds_ = lastRasterEncodeMilliseconds_ = 0.0;
    scratchActiveBricks_.clear();
    scratchFullScatterJobs_.clear();
}

void GpuSurfelRenderer::setInactiveForCurrentFrame() noexcept {
    activeForCurrentFrame_ = false;
    needsFullActiveRescatter_ = true;
    synchronizedBrickPoolGeneration_ = 0U;
    activeBrickCount_ = 0U;
    lastScatteredBrickCount_ = 0U;
    lastScatterEncodeMilliseconds_ = 0.0;
    lastRasterEncodeMilliseconds_ = 0.0;
}

bool GpuSurfelRenderer::prepareAndScatterFrame(SDL_GPUCommandBuffer* commandBuffer,
                                               const sparseSdf::SparseSignedDistanceRenderer& sparseSdfRenderer) {
    activeForCurrentFrame_ = false;
    lastScatteredBrickCount_ = 0U;
    lastScatterEncodeMilliseconds_ = 0.0;
    lastRasterEncodeMilliseconds_ = 0.0;
    if (!supported_ || commandBuffer == nullptr || !sparseSdfRenderer.isActiveForCurrentFrame() ||
        sparseSdfRenderer.activeBrickCount() == 0U) {
        if (sparseSdfRenderer.frameIdentityChangedThisFrame()) {
            needsFullActiveRescatter_ = true;
            synchronizedBrickPoolGeneration_ = 0U;
            activeBrickCount_ = 0U;
        }
        return true;
    }

    if (!ensurePipelinesInitialized()) {
        return false;
    }
    if (!resourcesAllocated_) {
        if (!createGpuSurfelBufferResources(device_, resources_)) {
            return false;
        }
        resourcesAllocated_ = true;
        needsFullActiveRescatter_ = true;
    }

    const auto started = std::chrono::steady_clock::now();
    hasPendingGpuSubmission_ = true;

    if (!resources_.fallbackHiZInitialized && !resources_.pendingFallbackHiZInitialization) {
        if (!device::clearSinglePixelFallbackTexture(commandBuffer, resources_.fallbackHiZTexture, 0.0f)) {
            return false;
        }
        resources_.pendingFallbackHiZInitialization = true;
    }

    const bool identityChanged = sparseSdfRenderer.frameIdentityChangedThisFrame();
    const std::uint64_t brickPoolGeneration = sparseSdfRenderer.brickPoolGeneration();
    const bool needsMetadataRefresh =
        identityChanged || needsFullActiveRescatter_ || (brickPoolGeneration != synchronizedBrickPoolGeneration_);
    const bool needsFullScatter = identityChanged || needsFullActiveRescatter_;

    if (needsMetadataRefresh) {
        collectActiveSurfelBricks(sparseSdfRenderer.brickPoolState(), scratchActiveBricks_,
                                  needsFullScatter ? &scratchFullScatterJobs_ : nullptr);
        activeBrickCount_ = static_cast<std::uint32_t>(scratchActiveBricks_.size());
        if (!uploadActiveSurfelBrickMetadata(device_, commandBuffer, resources_, scratchActiveBricks_)) {
            return false;
        }
        synchronizedBrickPoolGeneration_ = brickPoolGeneration;
    }

    const std::span<const terrain::sparseSdf::SparseSdfBrickBakeJob> scatterJobs =
        needsFullScatter ? std::span<const terrain::sparseSdf::SparseSdfBrickBakeJob>{scratchFullScatterJobs_}
                         : sparseSdfRenderer.lastBakedBrickJobs();
    if (!scatterJobs.empty()) {
        if (!recordSparseSdfSurfelScatterDispatches(
                device_, commandBuffer, pipelines_.scatterSurfelsPipeline, resources_, linearClampSampler_,
                sparseSdfRenderer.brickAtlasTexture(), sparseSdfRenderer.indirectionClipmapTexture(),
                sparseSdfRenderer.columnContextClipmapBuffer(), sparseSdfRenderer.stackRecipesBuffer(),
                sparseSdfRenderer.stratigraphyRecordsBuffer(), sparseSdfRenderer.activeGridUniforms(), scatterJobs)) {
            return false;
        }
        lastScatteredBrickCount_ = static_cast<std::uint32_t>(scatterJobs.size());
    }

    needsFullActiveRescatter_ = false;
    activeForCurrentFrame_ = activeBrickCount_ > 0U;
    lastScatterEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

bool GpuSurfelRenderer::recordSurfelVisibilityPasses(
    SDL_GPUCommandBuffer* commandBuffer, const visibilityBuffer::VisibilityBufferResources& visibilityResources,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const sparseSdf::SparseSignedDistanceRenderer& sparseSdfRenderer, SDL_GPUTexture* hiZPyramidTexture,
    std::uint32_t hiZWidthPixels, std::uint32_t hiZHeightPixels, std::uint32_t hiZMipCount, float nearPlaneMeters,
    float farPlaneMeters, const std::optional<SDL_Rect>& viewport) noexcept {
    lastRasterEncodeMilliseconds_ = 0.0;
    if (!activeForCurrentFrame_ || !pipelinesInitialized_ || !resourcesAllocated_ || activeBrickCount_ == 0U ||
        commandBuffer == nullptr || visibilityResources.visibilityPayloadTexture == nullptr ||
        visibilityResources.visibilityDepthBuffer == nullptr || visibilityResources.resolvedSurfaceBuffer == nullptr ||
        visibilityResources.visibilitySurfelWinnerBuffer == nullptr ||
        sparseSdfRenderer.indirectionClipmapTexture() == nullptr) {
        return true;
    }

    const std::uint32_t viewportWidth = cameraFrameUniforms.viewportExtentAndReserved.x;
    const std::uint32_t viewportHeight = cameraFrameUniforms.viewportExtentAndReserved.y;
    const std::uint32_t targetWidth = cameraFrameUniforms.targetAndViewportDimensions.x;
    const std::uint32_t targetHeight = cameraFrameUniforms.targetAndViewportDimensions.y;
    if (viewportWidth == 0U || viewportHeight == 0U || targetWidth == 0U || targetHeight == 0U) {
        return true;
    }

    const std::uint32_t tileCountX = (viewportWidth + gpuSurfelTileSizePixels - 1U) / gpuSurfelTileSizePixels;
    const std::uint32_t tileCountY = (viewportHeight + gpuSurfelTileSizePixels - 1U) / gpuSurfelTileSizePixels;
    const std::uint64_t totalTileCountWide =
        static_cast<std::uint64_t>(tileCountX) * static_cast<std::uint64_t>(tileCountY);
    if (totalTileCountWide == 0U || totalTileCountWide > gpuSurfelMaximumSupportedTileCount) {
        // Gracefully skip surfel visibility on extreme (> 5K / 8K) render targets without aborting surface draw.
        return true;
    }
    const std::uint32_t totalTileCount = static_cast<std::uint32_t>(totalTileCountWide);
    if (!ensureGpuSurfelScreenTileBuffersAllocated(device_, totalTileCount, resources_)) {
        return false;
    }

    const auto started = std::chrono::steady_clock::now();
    const bool enableHiZ =
        hiZPyramidTexture != nullptr && hiZWidthPixels > 0U && hiZHeightPixels > 0U && hiZMipCount > 0U;
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms = sparseSdfRenderer.activeGridUniforms();
    const GpuSurfelFrameUniforms frameUniforms{
        .viewProjection = surfaceUniforms.viewProjection,
        .frustumPlanes = gpuMeshlets::extractNormalizedFrustumPlanesZeroToOneDepth(surfaceUniforms.viewProjection),
        .eyeProjectedMetersAndRadius = surfaceUniforms.eyeMetersAndRadius,
        .observerChartAndElapsedSeconds = gridUniforms.observerChartAndElapsedSeconds,
        .hiZViewportOriginAndScaleNormalized = enableHiZ ? gpuMeshlets::computeHiZViewportNormalizedOriginAndScale(
                                                               viewport, hiZWidthPixels, hiZHeightPixels)
                                                         : glm::vec4{0.0f, 0.0f, 1.0f, 1.0f},
        .nearFarAndWindParameters = {nearPlaneMeters, farPlaneMeters, gpuSurfelMaximumRenderDistanceMeters,
                                     gpuSurfelSmallDiameterThresholdPixels},
        .viewportDimensionsAndTileGrid = {cameraFrameUniforms.targetAndViewportDimensions.z,
                                          cameraFrameUniforms.targetAndViewportDimensions.w, tileCountX, tileCountY},
        .targetAndHiZDimensions = {targetWidth, targetHeight, std::max(hiZWidthPixels, 1U),
                                   std::max(hiZHeightPixels, 1U)},
        .countsAndHiZMipCount = {activeBrickCount_, enableHiZ ? hiZMipCount : 0U, viewportWidth, viewportHeight},
    };

    const std::uint32_t pixelCount = targetWidth * targetHeight;
    if (!recordGpuSurfelResetPass(commandBuffer, pipelines_.resetStatePipeline, resources_,
                                  visibilityResources.visibilitySurfelWinnerBuffer, totalTileCount, pixelCount) ||
        !recordGpuSurfelBrickCullAndBinPasses(commandBuffer, pipelines_, resources_, nearestClampSampler_,
                                              enableHiZ ? hiZPyramidTexture : nullptr,
                                              sparseSdfRenderer.indirectionClipmapTexture(), frameUniforms,
                                              cameraFrameUniforms, surfaceUniforms, gridUniforms) ||
        !recordGpuSurfelRasterAndResolvePasses(commandBuffer, pipelines_, resources_, visibilityResources,
                                               frameUniforms, cameraFrameUniforms, surfaceUniforms)) {
        return false;
    }

    lastRasterEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

void GpuSurfelRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && resources_.pendingFallbackHiZInitialization) {
        resources_.fallbackHiZInitialized = true;
    }
    resources_.pendingFallbackHiZInitialization = false;
    if (!wasSubmitted && hasPendingGpuSubmission_) {
        needsFullActiveRescatter_ = true;
        synchronizedBrickPoolGeneration_ = 0U;
        activeBrickCount_ = 0U;
        activeForCurrentFrame_ = false;
    }
    hasPendingGpuSubmission_ = false;
}

} // namespace derivean::render::gpuSurfels
