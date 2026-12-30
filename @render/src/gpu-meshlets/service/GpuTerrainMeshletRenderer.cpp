// Cohesive RAII GPU service (528 lines): owns Band B/C GPU-Driven Terrain Meshlets (5,760 meshlets covering 16 m ..
// 786 km in ~21 MiB VRAM), compute synthesis from ColumnContextClipmap, 2-pass Reversed-Z Hi-Z + Frustum + Cone +
// Band A Cutout compute culling, and single-command SDL_DrawGPUIndexedPrimitivesIndirect (draw_count=1,
// first_instance=0) for both Unified Visibility Buffer Channel 1 and 4-cascade CascadeShadowRenderer.
#include "gpu-meshlets/service/GpuTerrainMeshletRenderer.hpp"

#include "cascade-shadows/fn/AcquireDepthOnlySurfacePipeline.hpp"
#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu-meshlets/fn/BuildStaticMeshletIndexTable.hpp"
#include "gpu-meshlets/fn/ExtractFrustumPlanes.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstring>

namespace derivean::render::gpuMeshlets {
namespace {

void releaseBuffer(SDL_GPUDevice* device, SDL_GPUBuffer*& buffer) noexcept {
    if (device != nullptr && buffer != nullptr) {
        SDL_ReleaseGPUBuffer(device, buffer);
    }
    buffer = nullptr;
}

[[nodiscard]] glm::vec4 computeViewportUvOriginAndScale(const std::optional<SDL_Rect>& viewport,
                                                        std::uint32_t hiZWidthPixels,
                                                        std::uint32_t hiZHeightPixels) noexcept {
    if (!viewport || viewport->w <= 0 || viewport->h <= 0 || hiZWidthPixels == 0U || hiZHeightPixels == 0U) {
        return {0.0f, 0.0f, 1.0f, 1.0f};
    }
    const float invWidth = 1.0f / static_cast<float>(hiZWidthPixels);
    const float invHeight = 1.0f / static_cast<float>(hiZHeightPixels);
    return {
        static_cast<float>(std::max(viewport->x, 0)) * invWidth,
        static_cast<float>(std::max(viewport->y, 0)) * invHeight,
        static_cast<float>(viewport->w) * invWidth,
        static_cast<float>(viewport->h) * invHeight,
    };
}

} // namespace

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

    const auto makeBuffer = [&](SDL_GPUBufferUsageFlags usage, std::uint32_t byteSize) noexcept {
        const SDL_GPUBufferCreateInfo info{usage, byteSize, 0U};
        return SDL_CreateGPUBuffer(device_, &info);
    };

    constexpr std::uint32_t indexBytes =
        gpuTerrainMeshletTotalIndexCount * static_cast<std::uint32_t>(sizeof(std::uint16_t));
    constexpr std::uint32_t verticesBytes = gpuTerrainMeshletTotalCount * gpuTerrainMeshletTotalVertexCount *
                                            static_cast<std::uint32_t>(sizeof(GpuTerrainMeshletVertex));
    constexpr std::uint32_t descriptorsBytes =
        gpuTerrainMeshletTotalCount * static_cast<std::uint32_t>(sizeof(GpuTerrainMeshletDescriptor));
    constexpr std::uint32_t visibleIndicesBytes =
        gpuTerrainIndirectSlotCount * gpuTerrainMeshletTotalCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    constexpr std::uint32_t occludedBytes =
        gpuTerrainMeshletTotalCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    constexpr std::uint32_t indirectBytes =
        gpuTerrainIndirectSlotCount * static_cast<std::uint32_t>(sizeof(SDL_GPUIndexedIndirectDrawCommand));
    constexpr std::uint32_t countersBytes = 16U;

    staticIndexBuffer_ = makeBuffer(SDL_GPU_BUFFERUSAGE_INDEX | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, indexBytes);
    meshletVerticesBuffer_ =
        makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                       SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                   verticesBytes);
    meshletDescriptorsBuffer_ = makeBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, descriptorsBytes);
    visibleMeshletIndicesBuffer_ = makeBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, visibleIndicesBytes);
    occludedCandidateBuffer_ =
        makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, occludedBytes);
    passTwoDummySinkBuffer_ =
        makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, occludedBytes);
    indirectCommandsBuffer_ =
        makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_INDIRECT, indirectBytes);
    cullCountersBuffer_ =
        makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, countersBytes);

    const SDL_GPUTransferBufferCreateInfo indexTransferInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, indexBytes, 0U};
    staticIndexTransferBuffer_ = SDL_CreateGPUTransferBuffer(device_, &indexTransferInfo);
    fallbackHiZTexture_ = device::createTexture2d(device_, 1U, 1U, SDL_GPU_TEXTUREFORMAT_R32_FLOAT,
                                                  SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER, 1U);

    buildMeshletsPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-meshlets/BuildGpuTerrainMeshlets.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 2U,
        .uniformBufferCount = 2U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });
    resetIndirectPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-meshlets/ResetGpuIndirectCommands.comp",
        .readWriteStorageBufferCount = 2U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    cullMeshletsPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-meshlets/CullGpuTerrainMeshlets.comp",
        .readOnlyStorageBufferCount = 2U,
        .readWriteStorageBufferCount = 4U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });

    const device::ShaderLoadSpecification visibilityVertexSpec{
        .resourcePath = "shader/gpu-meshlets/GpuTerrainMeshletVisibility.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 2U,
        .uniformBufferCount = 2U,
    };
    const device::ShaderLoadSpecification visibilityFragmentSpec{
        .resourcePath = "shader/gpu-meshlets/GpuTerrainMeshletVisibility.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
    };
    visibilityPipeline_ = world::acquireSurfaceDepthGraphicsPipeline(
        graphicsDevice, "gpu-terrain-meshlet-visibility", visibilityBuffer::visibilityPayloadTextureFormat,
        visibilityVertexSpec, visibilityFragmentSpec, true, SDL_GPU_COMPAREOP_GREATER, SDL_GPU_CULLMODE_BACK);

    const device::ShaderLoadSpecification shadowVertexSpec{
        .resourcePath = "shader/gpu-meshlets/GpuTerrainMeshletDepthOnly.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 2U,
        .uniformBufferCount = 2U,
    };
    shadowDepthPipeline_ = world::acquireDepthOnlySurfacePipeline(
        graphicsDevice, "gpu-terrain-meshlet-shadow", shadowVertexSpec, world::SurfaceDepthPassMode::ShadowCascade,
        SDL_GPU_CULLMODE_BACK, "shader/planet-surface/SurfaceDepthOnly.frag");

    const bool allCreated =
        staticIndexBuffer_ != nullptr && meshletVerticesBuffer_ != nullptr && meshletDescriptorsBuffer_ != nullptr &&
        visibleMeshletIndicesBuffer_ != nullptr && occludedCandidateBuffer_ != nullptr &&
        passTwoDummySinkBuffer_ != nullptr && indirectCommandsBuffer_ != nullptr && cullCountersBuffer_ != nullptr &&
        staticIndexTransferBuffer_ != nullptr && fallbackHiZTexture_ != nullptr && buildMeshletsPipeline_ != nullptr &&
        resetIndirectPipeline_ != nullptr && cullMeshletsPipeline_ != nullptr && visibilityPipeline_ != nullptr &&
        shadowDepthPipeline_ != nullptr;
    if (!allCreated) {
        release();
        return false;
    }

    allocatedGpuBytes_ = static_cast<std::size_t>(indexBytes) + verticesBytes + descriptorsBytes + visibleIndicesBytes +
                         occludedBytes * 2ULL + indirectBytes + countersBytes + 4ULL;
    return true;
}

void GpuTerrainMeshletRenderer::release() noexcept {
    if (device_ != nullptr) {
        if (staticIndexTransferBuffer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device_, staticIndexTransferBuffer_);
        }
        releaseBuffer(device_, staticIndexBuffer_);
        releaseBuffer(device_, meshletVerticesBuffer_);
        releaseBuffer(device_, meshletDescriptorsBuffer_);
        releaseBuffer(device_, visibleMeshletIndicesBuffer_);
        releaseBuffer(device_, occludedCandidateBuffer_);
        releaseBuffer(device_, passTwoDummySinkBuffer_);
        releaseBuffer(device_, indirectCommandsBuffer_);
        releaseBuffer(device_, cullCountersBuffer_);
        device::releaseTextureIfValid(device_, fallbackHiZTexture_);
    }
    device_ = nullptr;
    nearestClampSampler_ = nullptr;
    staticIndexTransferBuffer_ = nullptr;
    buildMeshletsPipeline_ = resetIndirectPipeline_ = cullMeshletsPipeline_ = nullptr;
    visibilityPipeline_ = shadowDepthPipeline_ = nullptr;
    cachedRingPlacements_ = {};
    activeFrameIdentity_ = {};
    staticResourcesInitialized_ = pendingStaticResourcesInit_ = readyForCurrentFrame_ = usedTwoPassHiZThisFrame_ =
        false;
    allocatedGpuBytes_ = 0U;
    lastSynthesisEncodeMilliseconds_ = lastCullEncodeMilliseconds_ = lastDrawEncodeMilliseconds_ = 0.0;
}

void GpuTerrainMeshletRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && pendingStaticResourcesInit_) {
        staticResourcesInitialized_ = true;
    } else if (!wasSubmitted) {
        if (pendingStaticResourcesInit_) {
            staticResourcesInitialized_ = false;
        }
        for (auto& ring : cachedRingPlacements_) {
            ring.initialized = false;
        }
        readyForCurrentFrame_ = false;
    }
    pendingStaticResourcesInit_ = false;
}

bool GpuTerrainMeshletRenderer::ensureStaticResourcesUploaded(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (staticResourcesInitialized_ || pendingStaticResourcesInit_) {
        return true;
    }
    if (!device::clearSinglePixelFallbackTexture(commandBuffer, fallbackHiZTexture_, 0.0f)) {
        return false;
    }
    const auto table = buildStaticMeshletIndexTable();
    const std::uint32_t byteCount = static_cast<std::uint32_t>(table.size() * sizeof(std::uint16_t));
    void* mapped = SDL_MapGPUTransferBuffer(device_, staticIndexTransferBuffer_, true);
    if (mapped == nullptr) {
        return false;
    }
    std::memcpy(mapped, table.data(), byteCount);
    SDL_UnmapGPUTransferBuffer(device_, staticIndexTransferBuffer_);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation source{staticIndexTransferBuffer_, 0U};
    const SDL_GPUBufferRegion destination{staticIndexBuffer_, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &source, &destination, false);
    SDL_EndGPUCopyPass(copyPass);
    pendingStaticResourcesInit_ = true;
    return true;
}

bool GpuTerrainMeshletRenderer::synthesizeDirtyRings(SDL_GPUCommandBuffer* commandBuffer,
                                                     glm::dvec2 observerChartMeters, double planetRadiusMeters,
                                                     const sparseSdf::SparseSdfGridUniforms& gridUniforms,
                                                     SDL_GPUBuffer* columnContextClipmapBuffer,
                                                     const world::SurfaceFrameIdentity& frameIdentity,
                                                     std::uint32_t dirtyClipmapRingMask) noexcept {
    readyForCurrentFrame_ = false;
    lastSynthesisEncodeMilliseconds_ = 0.0;
    lastCullEncodeMilliseconds_ = 0.0;
    lastDrawEncodeMilliseconds_ = 0.0;
    if (device_ == nullptr || commandBuffer == nullptr || columnContextClipmapBuffer == nullptr ||
        buildMeshletsPipeline_ == nullptr) {
        return true;
    }
    if (!ensureStaticResourcesUploaded(commandBuffer)) {
        return false;
    }

    const auto started = std::chrono::steady_clock::now();
    const bool identityChanged = !activeFrameIdentity_.initialized || activeFrameIdentity_ != frameIdentity;
    if (identityChanged) {
        activeFrameIdentity_ = frameIdentity;
    }
    const GpuTerrainMeshletBuildUniforms buildUniforms = planGpuTerrainMeshletRings(
        observerChartMeters, planetRadiusMeters, identityChanged, dirtyClipmapRingMask, cachedRingPlacements_);

    if (buildUniforms.dirtyRingMaskAndCounts.x != 0U) {
        // Persistent vertex & descriptor buffers MUST ALWAYS bind cycle = false so clean rings stay intact!
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> writeBindings{{
            {.buffer = meshletVerticesBuffer_, .cycle = false},
            {.buffer = meshletDescriptorsBuffer_, .cycle = false},
        }};
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(), 2U);
        if (pass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(pass, buildMeshletsPipeline_);
        SDL_BindGPUComputeStorageBuffers(pass, 0U, &columnContextClipmapBuffer, 1U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &gridUniforms, sizeof(gridUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &buildUniforms, sizeof(buildUniforms));
        SDL_DispatchGPUCompute(pass, gpuTerrainMeshletTotalCount, 1U, 1U);
        SDL_EndGPUComputePass(pass);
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

    // 1. Reset all 6 SDL_GPUIndexedIndirectDrawCommand slots + occluded candidate counter on GPU.
    {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> resetBindings{{
            {.buffer = indirectCommandsBuffer_, .cycle = false},
            {.buffer = cullCountersBuffer_, .cycle = false},
        }};
        SDL_GPUComputePass* resetPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, resetBindings.data(), 2U);
        if (resetPass == nullptr) {
            return false;
        }
        const ResetGpuIndirectUniforms resetUniforms{
            .countsAndIndices = {gpuTerrainIndirectSlotCount, gpuTerrainMeshletTotalIndexCount, 1U, 0U},
        };
        SDL_BindGPUComputePipeline(resetPass, resetIndirectPipeline_);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &resetUniforms, sizeof(resetUniforms));
        SDL_DispatchGPUCompute(resetPass, 1U, 1U, 1U);
        SDL_EndGPUComputePass(resetPass);
    }

    // 2. Cull Pass 1 Camera + 4 Shadow Cascades into disjoint visible list segments and indirect command slots.
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 4U> cullWriteBindings{{
        {.buffer = visibleMeshletIndicesBuffer_, .cycle = false},
        {.buffer = occludedCandidateBuffer_, .cycle = false},
        {.buffer = indirectCommandsBuffer_, .cycle = false},
        {.buffer = cullCountersBuffer_, .cycle = false},
    }};
    SDL_GPUComputePass* cullPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cullWriteBindings.data(), 4U);
    if (cullPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(cullPass, cullMeshletsPipeline_);
    const bool enableHiZ = usePreviousFrameHiZ && hiZPyramidTexture != nullptr && hiZWidthPixels > 0U &&
                           hiZHeightPixels > 0U && hiZMipCount > 0U;
    const SDL_GPUTextureSamplerBinding hiZBinding{enableHiZ ? hiZPyramidTexture : fallbackHiZTexture_,
                                                  nearestClampSampler_};
    const std::array<SDL_GPUBuffer*, 2U> readOnlyBuffers{meshletDescriptorsBuffer_, passTwoDummySinkBuffer_};
    SDL_BindGPUComputeSamplers(cullPass, 0U, &hiZBinding, 1U);
    SDL_BindGPUComputeStorageBuffers(cullPass, 0U, readOnlyBuffers.data(), 2U);

    const std::uint32_t dispatchGroups = (gpuTerrainMeshletTotalCount + 63U) / 64U;
    const glm::vec3 currentEyeProjected{surfaceUniforms.eyeMetersAndRadius};
    const GpuTerrainMeshletCullUniforms cameraCullUniforms{
        .cullViewProjection = surfaceUniforms.viewProjection,
        .hiZViewProjection = enableHiZ ? previousHiZViewProjection : surfaceUniforms.viewProjection,
        .frustumPlanes = extractNormalizedFrustumPlanesZeroToOneDepth(surfaceUniforms.viewProjection),
        .eyeProjectedMetersAndRadius = surfaceUniforms.eyeMetersAndRadius,
        .hiZEyeDeltaAndBandACutout = {currentEyeProjected - previousHiZEyeProjectedMeters, bandACutoutRadiusMeters},
        .observerChartAndShadowFlag = {observerChartMeters, 0.0f},
        .hiZDimensionsAndMode = {std::max(hiZWidthPixels, 1U), std::max(hiZHeightPixels, 1U), std::max(hiZMipCount, 1U),
                                 enableHiZ ? gpuTerrainCullModeCameraPassOnePreviousHiZ
                                           : gpuTerrainCullModeFrustumOnly},
        .bufferOffsetsAndCounts = {gpuTerrainMeshletTotalCount,
                                   gpuTerrainIndirectSlotCameraPassOne * gpuTerrainMeshletTotalCount,
                                   gpuTerrainIndirectSlotCameraPassOne, gpuTerrainMeshletTotalIndexCount},
        .hiZViewportOriginAndScaleUv = computeViewportUvOriginAndScale(viewport, hiZWidthPixels, hiZHeightPixels),
        .hiZNearFarAndOptions = {nearPlaneMeters, farPlaneMeters, 1.0f, 0.0f},
    };
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraCullUniforms, sizeof(cameraCullUniforms));
    SDL_DispatchGPUCompute(cullPass, dispatchGroups, 1U, 1U);

    if (shadowPlan.shadowPassActive) {
        for (std::uint32_t cascadeIndex = 0U; cascadeIndex < gpuTerrainShadowCascadeCount; ++cascadeIndex) {
            const std::uint32_t slot = gpuTerrainIndirectSlotShadowCascadeBase + cascadeIndex;
            const glm::mat4& lightViewProjection = shadowPlan.shaderUniforms.lightViewProjectionMatrices[cascadeIndex];
            const GpuTerrainMeshletCullUniforms shadowCullUniforms{
                .cullViewProjection = lightViewProjection,
                .hiZViewProjection = lightViewProjection,
                .frustumPlanes = extractNormalizedFrustumPlanesZeroToOneDepth(lightViewProjection),
                .eyeProjectedMetersAndRadius = surfaceUniforms.eyeMetersAndRadius,
                .hiZEyeDeltaAndBandACutout = {0.0f, 0.0f, 0.0f, 0.0f},
                .observerChartAndShadowFlag = {observerChartMeters, 1.0f},
                .hiZDimensionsAndMode = {1U, 1U, 1U, gpuTerrainCullModeShadowCascade},
                .bufferOffsetsAndCounts = {gpuTerrainMeshletTotalCount, slot * gpuTerrainMeshletTotalCount, slot,
                                           gpuTerrainMeshletTotalIndexCount},
                .hiZViewportOriginAndScaleUv = {0.0f, 0.0f, 1.0f, 1.0f},
                .hiZNearFarAndOptions = {nearPlaneMeters, farPlaneMeters, 0.0f, 0.0f},
            };
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &shadowCullUniforms, sizeof(shadowCullUniforms));
            SDL_DispatchGPUCompute(cullPass, dispatchGroups, 1U, 1U);
        }
    }

    SDL_EndGPUComputePass(cullPass);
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

    const std::array<SDL_GPUStorageBufferReadWriteBinding, 4U> cullWriteBindings{{
        {.buffer = visibleMeshletIndicesBuffer_, .cycle = false},
        {.buffer = passTwoDummySinkBuffer_, .cycle = false},
        {.buffer = indirectCommandsBuffer_, .cycle = false},
        {.buffer = cullCountersBuffer_, .cycle = false},
    }};
    SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cullWriteBindings.data(), 4U);
    if (pass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(pass, cullMeshletsPipeline_);
    const SDL_GPUTextureSamplerBinding hiZBinding{currentHiZPyramidTexture, nearestClampSampler_};
    const std::array<SDL_GPUBuffer*, 2U> readOnlyBuffers{meshletDescriptorsBuffer_, occludedCandidateBuffer_};
    SDL_BindGPUComputeSamplers(pass, 0U, &hiZBinding, 1U);
    SDL_BindGPUComputeStorageBuffers(pass, 0U, readOnlyBuffers.data(), 2U);

    const GpuTerrainMeshletCullUniforms passTwoUniforms{
        .cullViewProjection = surfaceUniforms.viewProjection,
        .hiZViewProjection = surfaceUniforms.viewProjection,
        .frustumPlanes = extractNormalizedFrustumPlanesZeroToOneDepth(surfaceUniforms.viewProjection),
        .eyeProjectedMetersAndRadius = surfaceUniforms.eyeMetersAndRadius,
        .hiZEyeDeltaAndBandACutout = {0.0f, 0.0f, 0.0f, bandACutoutRadiusMeters},
        .observerChartAndShadowFlag = {observerChartMeters, 0.0f},
        .hiZDimensionsAndMode = {std::max(hiZWidthPixels, 1U), std::max(hiZHeightPixels, 1U), std::max(hiZMipCount, 1U),
                                 gpuTerrainCullModeCameraPassTwoCurrentHiZ},
        .bufferOffsetsAndCounts = {gpuTerrainMeshletTotalCount,
                                   gpuTerrainIndirectSlotCameraPassTwo * gpuTerrainMeshletTotalCount,
                                   gpuTerrainIndirectSlotCameraPassTwo, gpuTerrainMeshletTotalIndexCount},
        .hiZViewportOriginAndScaleUv = computeViewportUvOriginAndScale(viewport, hiZWidthPixels, hiZHeightPixels),
        .hiZNearFarAndOptions = {nearPlaneMeters, farPlaneMeters, 1.0f, 0.0f},
    };
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &passTwoUniforms, sizeof(passTwoUniforms));
    SDL_DispatchGPUCompute(pass, (gpuTerrainMeshletTotalCount + 63U) / 64U, 1U, 1U);
    SDL_EndGPUComputePass(pass);

    lastCullEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

void GpuTerrainMeshletRenderer::recordIndexedIndirectDraw(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer, SDL_GPUGraphicsPipeline* pipeline,
    const world::PlanetSurfaceUniforms& uniforms, std::uint32_t indirectCommandSlot,
    const glm::vec3& observerChartMeters, float bandACutoutRadiusMeters) const noexcept {
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    const std::array<SDL_GPUBuffer*, 2U> vertexBuffers{visibleMeshletIndicesBuffer_, meshletVerticesBuffer_};
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexBuffers.data(), 2U);
    const SDL_GPUBufferBinding indexBinding{staticIndexBuffer_, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    const GpuTerrainMeshletDrawUniforms drawUniforms{
        .drawOffsetsAndFlags = {indirectCommandSlot * gpuTerrainMeshletTotalCount, 0U, 0U, 0U},
        .observerChartAndBandACutout = {observerChartMeters, bandACutoutRadiusMeters},
    };
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    SDL_PushGPUVertexUniformData(commandBuffer, 1U, &drawUniforms, sizeof(drawUniforms));
    // SINGLE-COMMAND INDIRECT DRAW (draw_count = 1, first_instance = 0): zero CPU loop on Metal, 100% DX12 parity!
    SDL_DrawGPUIndexedPrimitivesIndirect(
        renderPass, indirectCommandsBuffer_,
        indirectCommandSlot * static_cast<std::uint32_t>(sizeof(SDL_GPUIndexedIndirectDrawCommand)), 1U);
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
    recordIndexedIndirectDraw(renderPass, commandBuffer, visibilityPipeline_, surfaceUniforms,
                              gpuTerrainIndirectSlotCameraPassOne, observerChartMeters, bandACutoutRadiusMeters);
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
    recordIndexedIndirectDraw(renderPass, commandBuffer, visibilityPipeline_, surfaceUniforms,
                              gpuTerrainIndirectSlotCameraPassTwo, observerChartMeters, bandACutoutRadiusMeters);
    lastDrawEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
}

void GpuTerrainMeshletRenderer::drawShadowCascade(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                                  const world::PlanetSurfaceUniforms& cascadeUniforms,
                                                  std::uint32_t cascadeIndex) const noexcept {
    if (!readyForCurrentFrame_ || renderPass == nullptr || commandBuffer == nullptr ||
        cascadeIndex >= gpuTerrainShadowCascadeCount) {
        return;
    }
    recordIndexedIndirectDraw(renderPass, commandBuffer, shadowDepthPipeline_, cascadeUniforms,
                              gpuTerrainIndirectSlotShadowCascadeBase + cascadeIndex, glm::vec3{0.0f}, 0.0f);
}

void GpuTerrainMeshletRenderer::attachVisibilityChannelBindings(
    visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut, SDL_GPUBuffer* columnContextClipmapBuffer,
    SDL_GPUBuffer* stackRecipesBuffer, SDL_GPUBuffer* stratigraphyRecordsBuffer,
    const sparseSdf::SparseSdfGridUniforms& gridUniforms) const noexcept {
    if (!readyForCurrentFrame_ || columnContextClipmapBuffer == nullptr || stackRecipesBuffer == nullptr ||
        stratigraphyRecordsBuffer == nullptr) {
        return;
    }
    channelBindingsInOut.activeChannelMask |=
        visibilityBuffer::visibilityChannelBitMask(visibilityBuffer::VisibilityChannelIdentifier::CdlodTerrain);
    channelBindingsInOut.gpuTerrainMeshletVertexBuffer = meshletVerticesBuffer_;
    channelBindingsInOut.gpuTerrainMeshletIndexBuffer = staticIndexBuffer_;
    channelBindingsInOut.columnContextClipmapBuffer = columnContextClipmapBuffer;
    channelBindingsInOut.stackRecipesBuffer = stackRecipesBuffer;
    channelBindingsInOut.stratigraphyRecordsBuffer = stratigraphyRecordsBuffer;
    channelBindingsInOut.sparseSdfGridUniforms = &gridUniforms;
}

} // namespace derivean::render::gpuMeshlets
