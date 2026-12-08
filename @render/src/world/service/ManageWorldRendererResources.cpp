#include "world/service/WorldRenderer.hpp"
#include "gpu/fn/BuildHorizonSeamPatch.hpp"
#include "surface/visibility/constant/SurfaceQuadCapacity.hpp"
#include "surface/visibility/fn/RecordSurfaceQuadDrawFinalization.hpp"
#include "surface/visibility/type/SurfaceQuadDrawCommand.hpp"
#include "surface/color/type/CameraSubmergenceState.hpp"
#include <cstdio>
#include <cstring>

namespace derivean::render::world {

WorldRenderer::~WorldRenderer() {
    shutdown();
}

bool WorldRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    gpuDevice_ = graphicsDevice.deviceHandle();
    if (gpuDevice_ == nullptr) {
        return false;
    }
    acquireWorldGraphicsPipelines(graphicsDevice);

    SDL_GPUTextureCreateInfo shadowTexInfo{};
    shadowTexInfo.type = SDL_GPU_TEXTURETYPE_2D;
    shadowTexInfo.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    shadowTexInfo.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    shadowTexInfo.width = kShadowCascadeResolution;
    shadowTexInfo.height = kShadowCascadeResolution;
    shadowTexInfo.layer_count_or_depth = 1U;
    shadowTexInfo.num_levels = 1U;
    shadowTexInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
    bool allShadowMapsCreated = true;
    for (SDL_GPUTexture*& shadowTex : shadowMapTextures_) {
        shadowTex = SDL_CreateGPUTexture(gpuDevice_, &shadowTexInfo);
        allShadowMapsCreated = allShadowMapsCreated && (shadowTex != nullptr);
    }

    SDL_GPUSamplerCreateInfo samplerInfo{};
    samplerInfo.min_filter = SDL_GPU_FILTER_NEAREST;
    samplerInfo.mag_filter = SDL_GPU_FILTER_NEAREST;
    samplerInfo.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
    samplerInfo.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerInfo.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerInfo.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    shadowNearestClampSampler_ = SDL_CreateGPUSampler(gpuDevice_, &samplerInfo);

    surfaceEmitQuadsPipeline_ = graphicsDevice.acquireCachedComputePipeline(surfaceQuadEmissionPipelineSpecification);
    surfaceFinalizeQuadDrawPipeline_ =
        graphicsDevice.acquireCachedComputePipeline(surfaceQuadFinalizationPipelineSpecification);

    SDL_GPUBufferCreateInfo visibleQuadsInfo{
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        kMaximumVisibleQuadCapacity * kSurfaceRenderQuadByteSize,
        0U,
    };
    SDL_GPUBufferCreateInfo indirectBufferInfo{
        SDL_GPU_BUFFERUSAGE_INDIRECT | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
        static_cast<std::uint32_t>(sizeof(SurfaceQuadDrawCommand)),
        0U,
    };
    SDL_GPUTransferBufferCreateInfo resetTransferInfo{
        SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        static_cast<std::uint32_t>(sizeof(SurfaceQuadDrawCommand)),
        0U,
    };
    SDL_GPUBufferCreateInfo cameraSubmergenceBufferInfo{
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        static_cast<std::uint32_t>(sizeof(CameraSubmergenceState)),
        0U,
    };
    SDL_GPUTransferBufferCreateInfo cameraSubmergenceResetInfo{
        SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        static_cast<std::uint32_t>(sizeof(CameraSubmergenceState)),
        0U,
    };
    const std::uint32_t seamPatchBytes =
        engine::gpu::kMaxHorizonSeamTriangles * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuHorizonSeamTriangle));
    SDL_GPUBufferCreateInfo seamPatchBufferInfo{
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        seamPatchBytes,
        0U,
    };
    SDL_GPUTransferBufferCreateInfo seamPatchTransferInfo{
        SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        seamPatchBytes,
        0U,
    };

    visibleQuadsBuffer_ = SDL_CreateGPUBuffer(gpuDevice_, &visibleQuadsInfo);
    indirectDrawCommandBuffer_ = SDL_CreateGPUBuffer(gpuDevice_, &indirectBufferInfo);
    indirectResetTransferBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &resetTransferInfo);
    cameraSubmergenceBuffer_ = SDL_CreateGPUBuffer(gpuDevice_, &cameraSubmergenceBufferInfo);
    cameraSubmergenceResetTransferBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &cameraSubmergenceResetInfo);
    horizonSeamPatchBuffer_ = SDL_CreateGPUBuffer(gpuDevice_, &seamPatchBufferInfo);
    horizonSeamPatchUploadBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &seamPatchTransferInfo);

    if (orbitalGlobePipeline_ == nullptr || orbitalPlayerMarkerPipeline_ == nullptr || surfaceColumnsPipeline_ == nullptr ||
        surfaceShadowPipeline_ == nullptr || surfaceQuadShadowPipeline_ == nullptr || skyDomePipeline_ == nullptr || !allShadowMapsCreated ||
        shadowNearestClampSampler_ == nullptr ||
        surfaceEmitQuadsPipeline_ == nullptr || surfaceFinalizeQuadDrawPipeline_ == nullptr || visibleQuadsBuffer_ == nullptr ||
        indirectDrawCommandBuffer_ == nullptr || indirectResetTransferBuffer_ == nullptr ||
        cameraSubmergenceBuffer_ == nullptr || cameraSubmergenceResetTransferBuffer_ == nullptr ||
        horizonSeamPatchBuffer_ == nullptr || horizonSeamPatchUploadBuffer_ == nullptr) {
        std::fprintf(stderr, "[render] Failed to initialize WorldRenderer GPU indirect pipelines: %s\n", SDL_GetError());
        shutdown();
        return false;
    }
    // The reset payload stays immutable across frames and both emission passes.
    void* mappedReset = SDL_MapGPUTransferBuffer(gpuDevice_, indirectResetTransferBuffer_, false);
    if (mappedReset == nullptr) {
        std::fprintf(stderr, "[render] Failed to map terrain draw reset: %s\n", SDL_GetError());
        shutdown();
        return false;
    }
    const SurfaceQuadDrawCommand resetCommand{};
    std::memcpy(mappedReset, &resetCommand, sizeof(resetCommand));
    SDL_UnmapGPUTransferBuffer(gpuDevice_, indirectResetTransferBuffer_);

    void* mappedSubmergenceReset = SDL_MapGPUTransferBuffer(gpuDevice_, cameraSubmergenceResetTransferBuffer_, false);
    if (mappedSubmergenceReset == nullptr) {
        std::fprintf(stderr, "[render] Failed to map camera submergence reset: %s\n", SDL_GetError());
        shutdown();
        return false;
    }
    const CameraSubmergenceState zeroSubmergenceState{};
    std::memcpy(mappedSubmergenceReset, &zeroSubmergenceState, sizeof(zeroSubmergenceState));
    SDL_UnmapGPUTransferBuffer(gpuDevice_, cameraSubmergenceResetTransferBuffer_);

    // Queue texture initialization independently so a cancelled first frame cannot discard the clears.
    SDL_GPUCommandBuffer* shadowInitialization = SDL_AcquireGPUCommandBuffer(gpuDevice_);
    if (shadowInitialization == nullptr) {
        std::fprintf(stderr, "[render] Failed to acquire the shadow initialization command buffer: %s\n", SDL_GetError());
        shutdown();
        return false;
    }
    for (SDL_GPUTexture* shadowMap : shadowMapTextures_) {
        SDL_GPUDepthStencilTargetInfo clearTarget{};
        clearTarget.texture = shadowMap;
        clearTarget.clear_depth = 1.0f;
        clearTarget.load_op = SDL_GPU_LOADOP_CLEAR;
        clearTarget.store_op = SDL_GPU_STOREOP_STORE;
        SDL_GPURenderPass* clearPass = SDL_BeginGPURenderPass(shadowInitialization, nullptr, 0U, &clearTarget);
        if (clearPass == nullptr) {
            std::fprintf(stderr, "[render] Failed to record a shadow map clear: %s\n", SDL_GetError());
            SDL_CancelGPUCommandBuffer(shadowInitialization);
            shutdown();
            return false;
        }
        SDL_EndGPURenderPass(clearPass);
    }
    if (!SDL_SubmitGPUCommandBuffer(shadowInitialization)) {
        std::fprintf(stderr, "[render] Failed to submit the shadow map clears: %s\n", SDL_GetError());
        shutdown();
        return false;
    }
    return true;
}

void WorldRenderer::shutdown() noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    // Graphics and compute pipelines are owned by GraphicsDevice's pipeline cache.
    orbitalGlobePipeline_ = nullptr;
    orbitalPlayerMarkerPipeline_ = nullptr;
    surfaceColumnsPipeline_ = nullptr;
    surfaceShadowPipeline_ = nullptr;
    surfaceQuadShadowPipeline_ = nullptr;
    skyDomePipeline_ = nullptr;
    for (SDL_GPUTexture*& shadowTex : shadowMapTextures_) {
        if (shadowTex != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice_, shadowTex);
            shadowTex = nullptr;
        }
    }
    if (shadowNearestClampSampler_ != nullptr) {
        SDL_ReleaseGPUSampler(gpuDevice_, shadowNearestClampSampler_);
        shadowNearestClampSampler_ = nullptr;
    }
    surfaceEmitQuadsPipeline_ = nullptr;
    surfaceFinalizeQuadDrawPipeline_ = nullptr;
    if (visibleQuadsBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, visibleQuadsBuffer_);
        visibleQuadsBuffer_ = nullptr;
    }
    if (indirectDrawCommandBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, indirectDrawCommandBuffer_);
        indirectDrawCommandBuffer_ = nullptr;
    }
    if (indirectResetTransferBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, indirectResetTransferBuffer_);
        indirectResetTransferBuffer_ = nullptr;
    }
    if (cameraSubmergenceBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, cameraSubmergenceBuffer_);
        cameraSubmergenceBuffer_ = nullptr;
    }
    if (cameraSubmergenceResetTransferBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, cameraSubmergenceResetTransferBuffer_);
        cameraSubmergenceResetTransferBuffer_ = nullptr;
    }
    if (horizonGlobeVertexBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, horizonGlobeVertexBuffer_);
        horizonGlobeVertexBuffer_ = nullptr;
    }
    if (horizonGlobeUploadBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, horizonGlobeUploadBuffer_);
        horizonGlobeUploadBuffer_ = nullptr;
    }
    if (nearHorizonGlobeVertexBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, nearHorizonGlobeVertexBuffer_);
        nearHorizonGlobeVertexBuffer_ = nullptr;
    }
    if (nearHorizonGlobeUploadBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, nearHorizonGlobeUploadBuffer_);
        nearHorizonGlobeUploadBuffer_ = nullptr;
    }
    if (horizonSeamPatchBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, horizonSeamPatchBuffer_);
        horizonSeamPatchBuffer_ = nullptr;
    }
    if (horizonSeamPatchUploadBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, horizonSeamPatchUploadBuffer_);
        horizonSeamPatchUploadBuffer_ = nullptr;
    }
    horizonUploadCommandBuffer_ = nullptr;
    horizonGlobeVertexCapacity_ = 0U;
    horizonGlobeVertexCount_ = 0U;
    nearHorizonGlobeVertexCapacity_ = 0U;
    nearHorizonGlobeVertexCount_ = 0U;
    horizonSeamPatchCache_ = {};
    cachedHorizonCapAnchor_ = glm::vec3{0.0f, 0.0f, 0.0f};
    cachedNearHorizonCapAnchor_ = glm::vec3{0.0f, 0.0f, 0.0f};
    cachedHorizonPlanetCellCount_ = 0U;
    cachedHorizonCapTier_ = UINT32_MAX;
    cachedHorizonFirstCellDirection_ = glm::vec3{0.0f, 0.0f, 0.0f};
    gpuDevice_ = nullptr;
}

} // namespace derivean::render::world
