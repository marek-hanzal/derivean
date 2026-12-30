// Cohesive RAII GPU service (517 lines): owns 100% GPU-Driven Fluid Meshlets (2,944 meshlets across 0.5 m .. 524 km
// in ~25.5 MiB VRAM), compute synthesis from ColumnContextClipmap, frustum + Reversed-Z Hi-Z culling, and
// single-command SDL_DrawGPUIndexedPrimitivesIndirect (draw_count=1, first_instance=0) for opaque visibility/shadows
// and translucent water refraction/JONSWAP passes.
#include "gpu-fluid/service/GpuFluidRenderer.hpp"

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu-fluid/fn/PlanGpuFluidMeshletRings.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/fn/ExtractFrustumPlanes.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <algorithm>
#include <array>
#include <chrono>

namespace derivean::render::gpuFluid {
namespace {

void releaseBuffer(SDL_GPUDevice* device, SDL_GPUBuffer*& buffer) noexcept {
    if (device != nullptr && buffer != nullptr) {
        SDL_ReleaseGPUBuffer(device, buffer);
    }
    buffer = nullptr;
}

[[nodiscard]] glm::vec4 computeFluidViewportUvOriginAndScale(const std::optional<SDL_Rect>& viewport,
                                                             std::uint32_t hiZWidthPixels,
                                                             std::uint32_t hiZHeightPixels) noexcept {
    if (!viewport || viewport->w <= 0 || viewport->h <= 0 || hiZWidthPixels == 0U || hiZHeightPixels == 0U) {
        return {0.0f, 0.0f, 1.0f, 1.0f};
    }
    const float inverseWidth = 1.0f / static_cast<float>(hiZWidthPixels);
    const float inverseHeight = 1.0f / static_cast<float>(hiZHeightPixels);
    return {
        static_cast<float>(std::max(viewport->x, 0)) * inverseWidth,
        static_cast<float>(std::max(viewport->y, 0)) * inverseHeight,
        static_cast<float>(viewport->w) * inverseWidth,
        static_cast<float>(viewport->h) * inverseHeight,
    };
}

} // namespace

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
    swapchainFormat_ = graphicsDevice.swapchainFormat();
    if (device_ == nullptr || linearClampSampler_ == nullptr || nearestClampSampler_ == nullptr) {
        release();
        return false;
    }

    const auto makeBuffer = [&](SDL_GPUBufferUsageFlags usage, std::uint32_t byteSize) noexcept {
        const SDL_GPUBufferCreateInfo info{usage, byteSize, 0U};
        return SDL_CreateGPUBuffer(device_, &info);
    };

    constexpr std::uint32_t verticesBytes = gpuFluidMeshletTotalCount * gpuMeshlets::gpuTerrainMeshletTotalVertexCount *
                                            static_cast<std::uint32_t>(sizeof(GpuFluidMeshletVertex));
    constexpr std::uint32_t descriptorsBytes =
        gpuFluidMeshletTotalCount * static_cast<std::uint32_t>(sizeof(GpuFluidMeshletDescriptor));
    constexpr std::uint32_t visibleIndicesBytes =
        gpuFluidIndirectSlotCount * gpuFluidMeshletTotalCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    constexpr std::uint32_t indirectBytes =
        gpuFluidIndirectSlotCount * static_cast<std::uint32_t>(sizeof(SDL_GPUIndexedIndirectDrawCommand));
    constexpr std::uint32_t countersBytes = 16U;

    fluidMeshletVerticesBuffer_ =
        makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                       SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                   verticesBytes);
    fluidMeshletDescriptorsBuffer_ = makeBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, descriptorsBytes);
    visibleFluidIndicesBuffer_ = makeBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, visibleIndicesBytes);
    indirectCommandsBuffer_ =
        makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_INDIRECT, indirectBytes);
    cullCountersBuffer_ =
        makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, countersBytes);

    constexpr SDL_GPUTextureUsageFlags fallbackUsage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    fallbackColorTexture2d_ = device::createTexture2d(device_, 1U, 1U, gpuFluidHdrColorFormat, fallbackUsage);
    fallbackDepthTexture2d_ = device::createTexture2d(device_, 1U, 1U, gpuFluidDepthCopyFormat, fallbackUsage);
    fallbackHiZTexture_ = device::createTexture2d(device_, 1U, 1U, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, fallbackUsage);
    pipelines_ = acquireGpuFluidPipelineSet(graphicsDevice);

    const bool allCreated = fluidMeshletVerticesBuffer_ != nullptr && fluidMeshletDescriptorsBuffer_ != nullptr &&
                            visibleFluidIndicesBuffer_ != nullptr && indirectCommandsBuffer_ != nullptr &&
                            cullCountersBuffer_ != nullptr && fallbackColorTexture2d_ != nullptr &&
                            fallbackDepthTexture2d_ != nullptr && fallbackHiZTexture_ != nullptr &&
                            pipelines_.isComplete();
    if (!allCreated) {
        release();
        return false;
    }

    allocatedBaseGpuBytes_ = static_cast<std::size_t>(verticesBytes) + descriptorsBytes + visibleIndicesBytes +
                             indirectBytes + countersBytes;
    return true;
}

void GpuFluidRenderer::release() noexcept {
    opaqueSceneCopyState_.release(device_);
    if (device_ != nullptr) {
        releaseBuffer(device_, fluidMeshletVerticesBuffer_);
        releaseBuffer(device_, fluidMeshletDescriptorsBuffer_);
        releaseBuffer(device_, visibleFluidIndicesBuffer_);
        releaseBuffer(device_, indirectCommandsBuffer_);
        releaseBuffer(device_, cullCountersBuffer_);
        device::releaseTextureIfValid(device_, fallbackColorTexture2d_);
        device::releaseTextureIfValid(device_, fallbackDepthTexture2d_);
        device::releaseTextureIfValid(device_, fallbackHiZTexture_);
    }
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    linearClampSampler_ = nearestClampSampler_ = nullptr;
    swapchainFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    pipelines_ = {};
    cachedRingPlacements_ = {};
    activeFrameIdentity_ = {};
    fallbacksInitialized_ = pendingFallbacksInit_ = readyForCurrentFrame_ = hasOpaqueFluid_ = hasTranslucentFluid_ =
        false;
    allocatedBaseGpuBytes_ = 0U;
    lastSynthesisEncodeMilliseconds_ = lastCullEncodeMilliseconds_ = lastDrawEncodeMilliseconds_ = 0.0;
}

void GpuFluidRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && pendingFallbacksInit_) {
        fallbacksInitialized_ = true;
    } else if (!wasSubmitted) {
        if (pendingFallbacksInit_) {
            fallbacksInitialized_ = false;
        }
        for (auto& ring : cachedRingPlacements_) {
            ring.initialized = false;
        }
        readyForCurrentFrame_ = false;
    }
    pendingFallbacksInit_ = false;
}

bool GpuFluidRenderer::ensureFallbacksInitialized(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (fallbacksInitialized_ || pendingFallbacksInit_) {
        return true;
    }
    if (!device::clearSinglePixelFallbackTexture(commandBuffer, fallbackColorTexture2d_, 0.0f) ||
        !device::clearSinglePixelFallbackTexture(commandBuffer, fallbackDepthTexture2d_, 0.0f) ||
        !device::clearSinglePixelFallbackTexture(commandBuffer, fallbackHiZTexture_, 0.0f)) {
        return false;
    }
    pendingFallbacksInit_ = true;
    return true;
}

bool GpuFluidRenderer::synthesizeDirtyRings(SDL_GPUCommandBuffer* commandBuffer, glm::dvec2 observerChartMeters,
                                            double planetRadiusMeters,
                                            const sparseSdf::SparseSdfGridUniforms& gridUniforms,
                                            SDL_GPUBuffer* columnContextClipmapBuffer,
                                            const sparseSdf::ColumnContextClipmapState& clipmapState,
                                            const world::SurfaceFrameIdentity& frameIdentity,
                                            std::uint32_t dirtyClipmapRingMask) noexcept {
    readyForCurrentFrame_ = false;
    hasOpaqueFluid_ = clipmapState.hasAnyOpaqueFluidCells;
    hasTranslucentFluid_ = clipmapState.hasAnyTranslucentFluidCells;
    lastSynthesisEncodeMilliseconds_ = 0.0;
    lastCullEncodeMilliseconds_ = 0.0;
    lastDrawEncodeMilliseconds_ = 0.0;
    if (device_ == nullptr || commandBuffer == nullptr || columnContextClipmapBuffer == nullptr ||
        (!hasOpaqueFluid_ && !hasTranslucentFluid_)) {
        return true;
    }
    if (!ensureFallbacksInitialized(commandBuffer)) {
        return false;
    }

    const auto started = std::chrono::steady_clock::now();
    const bool identityChanged = !activeFrameIdentity_.initialized || activeFrameIdentity_ != frameIdentity;
    if (identityChanged) {
        activeFrameIdentity_ = frameIdentity;
    }
    const GpuFluidMeshletBuildUniforms buildUniforms = planGpuFluidMeshletRings(
        observerChartMeters, planetRadiusMeters, identityChanged, dirtyClipmapRingMask, cachedRingPlacements_);
    if (buildUniforms.dirtyRingMaskAndCounts.x != 0U) {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> writeBindings{{
            {.buffer = fluidMeshletVerticesBuffer_, .cycle = false},
            {.buffer = fluidMeshletDescriptorsBuffer_, .cycle = false},
        }};
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(), 2U);
        if (pass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(pass, pipelines_.buildMeshletsPipeline);
        SDL_BindGPUComputeStorageBuffers(pass, 0U, &columnContextClipmapBuffer, 1U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &gridUniforms, sizeof(gridUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &buildUniforms, sizeof(buildUniforms));
        SDL_DispatchGPUCompute(pass, gpuFluidMeshletTotalCount, 1U, 1U);
        SDL_EndGPUComputePass(pass);
    }

    readyForCurrentFrame_ = true;
    lastSynthesisEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

bool GpuFluidRenderer::cullOpaqueAndShadowFluid(SDL_GPUCommandBuffer* commandBuffer,
                                                const world::PlanetSurfaceUniforms& surfaceUniforms,
                                                const world::CascadeShadowFramePlan& shadowPlan, float nearPlaneMeters,
                                                float farPlaneMeters) noexcept {
    if (!readyForCurrentFrame_ || commandBuffer == nullptr) {
        return true;
    }
    const auto started = std::chrono::steady_clock::now();

    // Always reset all 6 indirect command slots before culling opaque & later translucent fluid passes.
    {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> resetBindings{{
            {.buffer = indirectCommandsBuffer_, .cycle = false},
            {.buffer = cullCountersBuffer_, .cycle = false},
        }};
        SDL_GPUComputePass* resetPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, resetBindings.data(), 2U);
        if (resetPass == nullptr) {
            return false;
        }
        const gpuMeshlets::ResetGpuIndirectUniforms resetUniforms{
            .countsAndIndices = {gpuFluidIndirectSlotCount, gpuMeshlets::gpuTerrainMeshletTotalIndexCount, 1U, 0U},
        };
        SDL_BindGPUComputePipeline(resetPass, pipelines_.resetIndirectPipeline);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &resetUniforms, sizeof(resetUniforms));
        SDL_DispatchGPUCompute(resetPass, 1U, 1U, 1U);
        SDL_EndGPUComputePass(resetPass);
    }

    if (hasOpaqueFluid_) {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> cullWriteBindings{{
            {.buffer = visibleFluidIndicesBuffer_, .cycle = false},
            {.buffer = indirectCommandsBuffer_, .cycle = false},
        }};
        SDL_GPUComputePass* cullPass =
            SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cullWriteBindings.data(), 2U);
        if (cullPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(cullPass, pipelines_.cullMeshletsPipeline);
        const SDL_GPUTextureSamplerBinding hiZBinding{fallbackHiZTexture_, nearestClampSampler_};
        SDL_BindGPUComputeSamplers(cullPass, 0U, &hiZBinding, 1U);
        SDL_BindGPUComputeStorageBuffers(cullPass, 0U, &fluidMeshletDescriptorsBuffer_, 1U);

        const std::uint32_t dispatchGroups = (gpuFluidMeshletTotalCount + 63U) / 64U;
        const GpuFluidMeshletCullUniforms cameraUniforms{
            .cullViewProjection = surfaceUniforms.viewProjection,
            .hiZViewProjection = surfaceUniforms.viewProjection,
            .frustumPlanes = gpuMeshlets::extractNormalizedFrustumPlanesZeroToOneDepth(surfaceUniforms.viewProjection),
            .eyeProjectedMetersAndRadius = surfaceUniforms.eyeMetersAndRadius,
            .hiZDimensionsAndTargetKind = {1U, 1U, 1U, gpuFluidKindOpaque},
            .bufferOffsetsAndCounts = {gpuFluidMeshletTotalCount,
                                       gpuFluidIndirectSlotOpaqueCamera * gpuFluidMeshletTotalCount,
                                       gpuFluidIndirectSlotOpaqueCamera, 0U},
            .hiZViewportOriginAndScaleUv = {0.0f, 0.0f, 1.0f, 1.0f},
            .hiZNearFarAndOptions = {nearPlaneMeters, farPlaneMeters, 0.0f, 0.0f},
        };
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraUniforms, sizeof(cameraUniforms));
        SDL_DispatchGPUCompute(cullPass, dispatchGroups, 1U, 1U);

        if (shadowPlan.shadowPassActive) {
            for (std::uint32_t cascadeIndex = 0U; cascadeIndex < gpuFluidShadowCascadeCount; ++cascadeIndex) {
                const std::uint32_t slot = gpuFluidIndirectSlotOpaqueShadowBase + cascadeIndex;
                const glm::mat4& lightViewProjection =
                    shadowPlan.shaderUniforms.lightViewProjectionMatrices[cascadeIndex];
                const GpuFluidMeshletCullUniforms shadowUniforms{
                    .cullViewProjection = lightViewProjection,
                    .hiZViewProjection = lightViewProjection,
                    .frustumPlanes = gpuMeshlets::extractNormalizedFrustumPlanesZeroToOneDepth(lightViewProjection),
                    .eyeProjectedMetersAndRadius = surfaceUniforms.eyeMetersAndRadius,
                    .hiZDimensionsAndTargetKind = {1U, 1U, 1U, gpuFluidKindOpaque},
                    .bufferOffsetsAndCounts = {gpuFluidMeshletTotalCount, slot * gpuFluidMeshletTotalCount, slot, 0U},
                    .hiZViewportOriginAndScaleUv = {0.0f, 0.0f, 1.0f, 1.0f},
                    .hiZNearFarAndOptions = {nearPlaneMeters, farPlaneMeters, 0.0f, 0.0f},
                };
                SDL_PushGPUComputeUniformData(commandBuffer, 0U, &shadowUniforms, sizeof(shadowUniforms));
                SDL_DispatchGPUCompute(cullPass, dispatchGroups, 1U, 1U);
            }
        }
        SDL_EndGPUComputePass(cullPass);
    }

    lastCullEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

bool GpuFluidRenderer::cullTranslucentFluidAgainstHiZ(
    SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms, float nearPlaneMeters,
    float farPlaneMeters, SDL_GPUTexture* currentHiZPyramidTexture, std::uint32_t hiZWidthPixels,
    std::uint32_t hiZHeightPixels, std::uint32_t hiZMipCount, const std::optional<SDL_Rect>& viewport) noexcept {
    if (!readyForCurrentFrame_ || !hasTranslucentFluid_ || commandBuffer == nullptr) {
        return true;
    }
    const auto started = std::chrono::steady_clock::now();
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> cullWriteBindings{{
        {.buffer = visibleFluidIndicesBuffer_, .cycle = false},
        {.buffer = indirectCommandsBuffer_, .cycle = false},
    }};
    SDL_GPUComputePass* cullPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cullWriteBindings.data(), 2U);
    if (cullPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(cullPass, pipelines_.cullMeshletsPipeline);
    const bool enableHiZ =
        currentHiZPyramidTexture != nullptr && hiZWidthPixels > 0U && hiZHeightPixels > 0U && hiZMipCount > 0U;
    const SDL_GPUTextureSamplerBinding hiZBinding{enableHiZ ? currentHiZPyramidTexture : fallbackHiZTexture_,
                                                  nearestClampSampler_};
    SDL_BindGPUComputeSamplers(cullPass, 0U, &hiZBinding, 1U);
    SDL_BindGPUComputeStorageBuffers(cullPass, 0U, &fluidMeshletDescriptorsBuffer_, 1U);

    const GpuFluidMeshletCullUniforms translucentUniforms{
        .cullViewProjection = surfaceUniforms.viewProjection,
        .hiZViewProjection = surfaceUniforms.viewProjection,
        .frustumPlanes = gpuMeshlets::extractNormalizedFrustumPlanesZeroToOneDepth(surfaceUniforms.viewProjection),
        .eyeProjectedMetersAndRadius = surfaceUniforms.eyeMetersAndRadius,
        .hiZDimensionsAndTargetKind = {std::max(hiZWidthPixels, 1U), std::max(hiZHeightPixels, 1U),
                                       std::max(hiZMipCount, 1U), gpuFluidKindTranslucent},
        .bufferOffsetsAndCounts = {gpuFluidMeshletTotalCount,
                                   gpuFluidIndirectSlotTranslucentCamera * gpuFluidMeshletTotalCount,
                                   gpuFluidIndirectSlotTranslucentCamera, 0U},
        .hiZViewportOriginAndScaleUv = computeFluidViewportUvOriginAndScale(viewport, hiZWidthPixels, hiZHeightPixels),
        .hiZNearFarAndOptions = {nearPlaneMeters, farPlaneMeters, enableHiZ ? 1.0f : 0.0f, 0.0f},
    };
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &translucentUniforms, sizeof(translucentUniforms));
    SDL_DispatchGPUCompute(cullPass, (gpuFluidMeshletTotalCount + 63U) / 64U, 1U, 1U);
    SDL_EndGPUComputePass(cullPass);

    lastCullEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

void GpuFluidRenderer::drawOpaqueVisibility(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                            const world::PlanetSurfaceUniforms& surfaceUniforms,
                                            SDL_GPUBuffer* staticMeshletIndexBuffer) const noexcept {
    if (!readyForCurrentFrame_ || !hasOpaqueFluid_ || renderPass == nullptr || commandBuffer == nullptr ||
        staticMeshletIndexBuffer == nullptr) {
        return;
    }
    const auto started = std::chrono::steady_clock::now();
    SDL_BindGPUGraphicsPipeline(renderPass, pipelines_.opaqueVisibilityPipeline);
    const std::array<SDL_GPUBuffer*, 2U> vertexBuffers{visibleFluidIndicesBuffer_, fluidMeshletVerticesBuffer_};
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexBuffers.data(), 2U);
    const SDL_GPUBufferBinding indexBinding{staticMeshletIndexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    const GpuFluidIndirectDrawUniforms drawUniforms{
        .visibleBaseOffsetAndReserved = {gpuFluidIndirectSlotOpaqueCamera * gpuFluidMeshletTotalCount, 0U, 0U, 0U},
    };
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUVertexUniformData(commandBuffer, 1U, &drawUniforms, sizeof(drawUniforms));
    SDL_DrawGPUIndexedPrimitivesIndirect(
        renderPass, indirectCommandsBuffer_,
        gpuFluidIndirectSlotOpaqueCamera * static_cast<std::uint32_t>(sizeof(SDL_GPUIndexedIndirectDrawCommand)), 1U);
    lastDrawEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
}

void GpuFluidRenderer::drawOpaqueShadowCascade(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                               const world::PlanetSurfaceUniforms& cascadeUniforms,
                                               SDL_GPUBuffer* staticMeshletIndexBuffer,
                                               std::uint32_t cascadeIndex) const noexcept {
    if (!readyForCurrentFrame_ || !hasOpaqueFluid_ || renderPass == nullptr || commandBuffer == nullptr ||
        staticMeshletIndexBuffer == nullptr || cascadeIndex >= gpuFluidShadowCascadeCount) {
        return;
    }
    const std::uint32_t slot = gpuFluidIndirectSlotOpaqueShadowBase + cascadeIndex;
    SDL_BindGPUGraphicsPipeline(renderPass, pipelines_.opaqueShadowDepthPipeline);
    const std::array<SDL_GPUBuffer*, 2U> vertexBuffers{visibleFluidIndicesBuffer_, fluidMeshletVerticesBuffer_};
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexBuffers.data(), 2U);
    const SDL_GPUBufferBinding indexBinding{staticMeshletIndexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    const GpuFluidIndirectDrawUniforms drawUniforms{
        .visibleBaseOffsetAndReserved = {slot * gpuFluidMeshletTotalCount, 0U, 0U, 0U},
    };
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &cascadeUniforms, sizeof(cascadeUniforms));
    SDL_PushGPUVertexUniformData(commandBuffer, 1U, &drawUniforms, sizeof(drawUniforms));
    SDL_DrawGPUIndexedPrimitivesIndirect(renderPass, indirectCommandsBuffer_,
                                         slot * static_cast<std::uint32_t>(sizeof(SDL_GPUIndexedIndirectDrawCommand)),
                                         1U);
}

void GpuFluidRenderer::attachOpaqueVisibilityChannelBindings(
    visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut,
    SDL_GPUBuffer* staticMeshletIndexBuffer) const noexcept {
    if (!readyForCurrentFrame_ || !hasOpaqueFluid_ || staticMeshletIndexBuffer == nullptr) {
        return;
    }
    channelBindingsInOut.activeChannelMask |=
        visibilityBuffer::visibilityChannelBitMask(visibilityBuffer::VisibilityChannelIdentifier::OpaqueFluid);
    channelBindingsInOut.opaqueFluidVertexBuffer = fluidMeshletVerticesBuffer_;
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
    const auto started = std::chrono::steady_clock::now();
    const SDL_GPUTextureFormat resolvedColorFormat =
        passInputs.colorTargetFormat != SDL_GPU_TEXTUREFORMAT_INVALID
            ? passInputs.colorTargetFormat
            : (passInputs.useLinearHdrPipeline ? gpuFluidHdrColorFormat : swapchainFormat_);
    SDL_GPUGraphicsPipeline* pipeline =
        (passInputs.useLinearHdrPipeline && resolvedColorFormat == gpuFluidHdrColorFormat)
            ? pipelines_.translucentHdrPipeline
            : ((!passInputs.useLinearHdrPipeline && resolvedColorFormat == swapchainFormat_)
                   ? pipelines_.translucentSdrPipeline
                   : acquireTranslucentGpuFluidPipeline(*graphicsDevice_, resolvedColorFormat));
    if (pipeline == nullptr) {
        return false;
    }

    const std::uint32_t halfWidthPixels = std::max(1U, (passInputs.depthWidthPixels + 1U) / 2U);
    const std::uint32_t halfHeightPixels = std::max(1U, (passInputs.depthHeightPixels + 1U) / 2U);
    SDL_GPUGraphicsPipeline* downsamplePipeline =
        resolvedColorFormat == gpuFluidHdrColorFormat
            ? pipelines_.downsampleHdrPipeline
            : acquireOpaqueSceneDownsamplePipeline(*graphicsDevice_, resolvedColorFormat);
    const bool copyOpaqueScene = passInputs.useLinearHdrPipeline && passInputs.depthWidthPixels > 0U &&
                                 passInputs.depthHeightPixels > 0U && downsamplePipeline != nullptr &&
                                 detail::ensureOpaqueSceneCopyTextures(device_, halfWidthPixels, halfHeightPixels,
                                                                       resolvedColorFormat, opaqueSceneCopyState_);
    if (copyOpaqueScene && !detail::recordOpaqueSceneDownsample(
                               passInputs.commandBuffer, downsamplePipeline, passInputs.colorTarget,
                               opaqueSceneCopyState_.colorCopyTexture, passInputs.depthTarget,
                               opaqueSceneCopyState_.depthCopyTexture, linearClampSampler_, nearestClampSampler_)) {
        return false;
    }

    const bool storeDepthAfterPass = passInputs.surfaceUniforms->regionalGeometry.z != 0U;
    const SDL_GPUColorTargetInfo colorTargetInfo{
        .texture = passInputs.colorTarget, .load_op = SDL_GPU_LOADOP_LOAD, .store_op = SDL_GPU_STOREOP_STORE};
    const SDL_GPUDepthStencilTargetInfo depthTargetInfo{.texture = passInputs.depthTarget,
                                                        .load_op = SDL_GPU_LOADOP_LOAD,
                                                        .store_op = storeDepthAfterPass ? SDL_GPU_STOREOP_STORE
                                                                                        : SDL_GPU_STOREOP_DONT_CARE};
    SDL_GPURenderPass* renderPass =
        SDL_BeginGPURenderPass(passInputs.commandBuffer, &colorTargetInfo, 1U, &depthTargetInfo);
    if (renderPass == nullptr) {
        return false;
    }
    if (passInputs.viewport != nullptr && passInputs.viewport->w > 0 && passInputs.viewport->h > 0) {
        const SDL_Rect& bounds = *passInputs.viewport;
        const SDL_GPUViewport gpuViewport{static_cast<float>(bounds.x),
                                          static_cast<float>(bounds.y),
                                          static_cast<float>(bounds.w),
                                          static_cast<float>(bounds.h),
                                          0.0f,
                                          1.0f};
        SDL_SetGPUViewport(renderPass, &gpuViewport);
        SDL_SetGPUScissor(renderPass, &bounds);
    }

    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    passInputs.oceanWaveFieldTextures->bindVertex(renderPass, 0U);
    passInputs.surfaceClipmap->bind(renderPass);
    passInputs.volumetricCloudNoise->bind(renderPass, 3U);
    passInputs.oceanWaveFieldTextures->bind(renderPass, 5U);
    const std::array<SDL_GPUTextureSamplerBinding, 2U> opaqueSceneBindings{{
        {copyOpaqueScene ? opaqueSceneCopyState_.colorCopyTexture : fallbackColorTexture2d_, linearClampSampler_},
        {copyOpaqueScene ? opaqueSceneCopyState_.depthCopyTexture : fallbackDepthTexture2d_, nearestClampSampler_},
    }};
    SDL_BindGPUFragmentSamplers(renderPass, 7U, opaqueSceneBindings.data(), 2U);
    passInputs.atmosphereLookupTextures->bind(renderPass, 9U);

    const world::AtmosphereLookupSamplingUniforms lookupUniforms =
        passInputs.atmosphereLookupTextures->samplingUniforms();
    const GpuTranslucentFluidPassUniforms passUniforms = detail::buildTranslucentFluidPassUniforms(
        copyOpaqueScene ? passInputs.depthWidthPixels : 0U, copyOpaqueScene ? passInputs.depthHeightPixels : 0U,
        *passInputs.explorerView, passInputs.nearPlaneMeters, passInputs.farPlaneMeters,
        passInputs.useLinearHdrPipeline, copyOpaqueScene, passInputs.viewport,
        gpuFluidIndirectSlotTranslucentCamera * gpuFluidMeshletTotalCount);
    SDL_PushGPUVertexUniformData(passInputs.commandBuffer, 0U, passInputs.surfaceUniforms,
                                 sizeof(*passInputs.surfaceUniforms));
    SDL_PushGPUVertexUniformData(passInputs.commandBuffer, 1U, &passUniforms, sizeof(passUniforms));
    SDL_PushGPUFragmentUniformData(passInputs.commandBuffer, 0U, passInputs.surfaceUniforms,
                                   sizeof(*passInputs.surfaceUniforms));
    SDL_PushGPUFragmentUniformData(passInputs.commandBuffer, 1U, &passUniforms, sizeof(passUniforms));
    SDL_PushGPUFragmentUniformData(passInputs.commandBuffer, 2U, &lookupUniforms, sizeof(lookupUniforms));

    const std::array<SDL_GPUBuffer*, 2U> vertexBuffers{visibleFluidIndicesBuffer_, fluidMeshletVerticesBuffer_};
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexBuffers.data(), 2U);
    const SDL_GPUBufferBinding indexBinding{passInputs.staticMeshletIndexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_DrawGPUIndexedPrimitivesIndirect(renderPass, indirectCommandsBuffer_,
                                         gpuFluidIndirectSlotTranslucentCamera *
                                             static_cast<std::uint32_t>(sizeof(SDL_GPUIndexedIndirectDrawCommand)),
                                         1U);
    SDL_EndGPURenderPass(renderPass);

    lastDrawEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

} // namespace derivean::render::gpuFluid
