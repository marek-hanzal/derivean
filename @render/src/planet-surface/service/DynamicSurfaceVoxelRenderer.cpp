// Cohesion note (~271 lines): owns the dynamic surface voxel GPU buffer lifecycle, uploads, depth prepass, and Pass 1
// draw binding for falling boulders and displaced debris.
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"

#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "device/fn/UploadDeviceBuffers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "planet-surface/fn/AcquireDynamicSurfaceVoxelPipeline.hpp"
#include "planet-surface/fn/BuildDynamicBoulderAtlas.hpp"
#include "planet-surface/fn/PackDynamicBoulderInstances.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <glm/vec4.hpp>

namespace derivean::render::world {

DynamicSurfaceVoxelRenderer::~DynamicSurfaceVoxelRenderer() {
    release();
}

bool DynamicSurfaceVoxelRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr) {
        return false;
    }
    hdrDepthEqualPipeline_ = acquireDynamicSurfaceVoxelPipeline(graphicsDevice, hdrSceneTextureFormat, true);
    sdrDepthEqualPipeline_ = acquireDynamicSurfaceVoxelPipeline(graphicsDevice, graphicsDevice.swapchainFormat(), true);
    hdrDepthWritePipeline_ = acquireDynamicSurfaceVoxelPipeline(graphicsDevice, hdrSceneTextureFormat, false);
    sdrDepthWritePipeline_ =
        acquireDynamicSurfaceVoxelPipeline(graphicsDevice, graphicsDevice.swapchainFormat(), false);
    shadowDepthPipeline_ = acquireDynamicSurfaceVoxelDepthPipeline(graphicsDevice, SurfaceDepthPassMode::ShadowCascade);
    prepassDepthPipeline_ =
        acquireDynamicSurfaceVoxelDepthPipeline(graphicsDevice, SurfaceDepthPassMode::CameraDepthPrepass);
    if (hdrDepthEqualPipeline_ == nullptr || sdrDepthEqualPipeline_ == nullptr || hdrDepthWritePipeline_ == nullptr ||
        sdrDepthWritePipeline_ == nullptr || shadowDepthPipeline_ == nullptr || prepassDepthPipeline_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void DynamicSurfaceVoxelRenderer::release() noexcept {
    if (device_ != nullptr) {
        if (transferBuffer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device_, transferBuffer_);
        }
        if (storageBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, storageBuffer_);
        }
        if (boulderVertexBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, boulderVertexBuffer_);
        }
        if (boulderIndexBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, boulderIndexBuffer_);
        }
    }
    device_ = nullptr;
    hdrDepthEqualPipeline_ = sdrDepthEqualPipeline_ = hdrDepthWritePipeline_ = sdrDepthWritePipeline_ =
        shadowDepthPipeline_ = prepassDepthPipeline_ = nullptr;
    storageBuffer_ = boulderVertexBuffer_ = boulderIndexBuffer_ = nullptr;
    transferBuffer_ = nullptr;
    archetypeRanges_ = {};
    archetypeBuckets_ = {};
    capacityBytes_ = uploadedInstanceCount_ = 0U;
    hasPendingBoulderAtlasUpload_ = false;
}

bool DynamicSurfaceVoxelRenderer::ensureBufferCapacity(std::uint32_t requiredBytes) {
    if (capacityBytes_ >= requiredBytes) {
        return true;
    }
    const std::uint32_t nextCapacity = std::bit_ceil(std::max(requiredBytes, 4096U));
    const SDL_GPUBufferCreateInfo storageInformation{SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, nextCapacity, 0U};
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, nextCapacity, 0U};
    auto* storage = SDL_CreateGPUBuffer(device_, &storageInformation);
    if (storage == nullptr) {
        return false;
    }
    auto* transfer = SDL_CreateGPUTransferBuffer(device_, &transferInformation);
    if (transfer == nullptr) {
        SDL_ReleaseGPUBuffer(device_, storage);
        return false;
    }
    if (transferBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device_, transferBuffer_);
    }
    if (storageBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(device_, storageBuffer_);
    }
    storageBuffer_ = storage;
    transferBuffer_ = transfer;
    capacityBytes_ = nextCapacity;
    return true;
}

bool DynamicSurfaceVoxelRenderer::ensureBoulderAtlasUploaded(SDL_GPUCopyPass* copyPass) {
    if (boulderVertexBuffer_ != nullptr && boulderIndexBuffer_ != nullptr) {
        return true;
    }
    const DynamicBoulderAtlasData& atlas = acquireSharedDynamicBoulderAtlas();
    if (atlas.packedVertexWords.empty() || atlas.triangleIndices.empty()) {
        return false;
    }

    SDL_GPUBuffer* vertexBuffer = device::uploadGpuBuffer(device_, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                                                          std::as_bytes(std::span{atlas.packedVertexWords}), copyPass);
    if (vertexBuffer == nullptr) {
        return false;
    }
    SDL_GPUBuffer* indexBuffer = device::uploadGpuBuffer(device_, SDL_GPU_BUFFERUSAGE_INDEX,
                                                         std::as_bytes(std::span{atlas.triangleIndices}), copyPass);
    if (indexBuffer == nullptr) {
        SDL_ReleaseGPUBuffer(device_, vertexBuffer);
        return false;
    }
    boulderVertexBuffer_ = vertexBuffer;
    boulderIndexBuffer_ = indexBuffer;
    archetypeRanges_ = atlas.archetypeRanges;
    hasPendingBoulderAtlasUpload_ = true;
    return true;
}

bool DynamicSurfaceVoxelRenderer::uploadInstances(
    SDL_GPUCommandBuffer* commands, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceExplorerView& view, double radiusMeters,
    std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance> instances) {
    uploadedInstanceCount_ = 0U;
    archetypeBuckets_ = {};
    if (device_ == nullptr || commands == nullptr || instances.empty()) {
        return true;
    }

    const std::uint32_t instanceCount = static_cast<std::uint32_t>(instances.size());
    const std::uint32_t byteCount =
        instanceCount * wordsPerDynamicBoulderInstance * static_cast<std::uint32_t>(sizeof(glm::vec4));
    if (!ensureBufferCapacity(byteCount)) {
        return false;
    }

    void* mappedMemory = SDL_MapGPUTransferBuffer(device_, transferBuffer_, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    const auto stagedBuckets = packBucketedDynamicBoulderInstances(explorer, view, radiusMeters, instances,
                                                                   static_cast<glm::vec4*>(mappedMemory));
    SDL_UnmapGPUTransferBuffer(device_, transferBuffer_);

    auto* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        return false;
    }
    if (!ensureBoulderAtlasUploaded(copyPass)) {
        SDL_EndGPUCopyPass(copyPass);
        return false;
    }
    const SDL_GPUTransferBufferLocation source{transferBuffer_, 0U};
    const SDL_GPUBufferRegion destination{storageBuffer_, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &source, &destination, true);
    SDL_EndGPUCopyPass(copyPass);

    archetypeBuckets_ = stagedBuckets;
    uploadedInstanceCount_ = instanceCount;
    return true;
}

void DynamicSurfaceVoxelRenderer::drawArchetypeBatches(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                                                       const PlanetSurfaceUniforms& uniforms) const noexcept {
    const std::array<SDL_GPUBuffer*, 2U> vertexStorageBuffers{storageBuffer_, boulderVertexBuffer_};
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexStorageBuffers.data(),
                                    static_cast<std::uint32_t>(vertexStorageBuffers.size()));
    const SDL_GPUBufferBinding indexBinding{boulderIndexBuffer_, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_PushGPUVertexUniformData(commands, 0U, &uniforms, sizeof(uniforms));

    for (std::uint32_t archetypeIndex = 0U; archetypeIndex < dynamicBoulderArchetypeCount; ++archetypeIndex) {
        const DynamicBoulderInstanceBucket& bucket = archetypeBuckets_[archetypeIndex];
        const DynamicBoulderArchetypeRange& range = archetypeRanges_[archetypeIndex];
        if (bucket.instanceCount == 0U || range.indexCount == 0U) {
            continue;
        }
        const DynamicSurfaceVoxelBatchUniforms batchUniforms{.firstInstanceOffset = bucket.firstInstance};
        SDL_PushGPUVertexUniformData(commands, 1U, &batchUniforms, sizeof(batchUniforms));
        SDL_DrawGPUIndexedPrimitives(renderPass, range.indexCount, bucket.instanceCount, range.firstIndex, 0, 0U);
    }
}

void DynamicSurfaceVoxelRenderer::drawDepthOnly(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                                                const PlanetSurfaceUniforms& uniforms,
                                                SurfaceDepthPassMode depthPassMode) const noexcept {
    if (uploadedInstanceCount_ == 0U || storageBuffer_ == nullptr || boulderVertexBuffer_ == nullptr ||
        boulderIndexBuffer_ == nullptr) {
        return;
    }
    SDL_GPUGraphicsPipeline* pipeline =
        depthPassMode == SurfaceDepthPassMode::ShadowCascade ? shadowDepthPipeline_ : prepassDepthPipeline_;
    if (pipeline == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    drawArchetypeBatches(renderPass, commands, uniforms);
}

void DynamicSurfaceVoxelRenderer::draw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                                       const PlanetSurfaceUniforms& uniforms,
                                       const AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
                                       const CascadeShadowShaderUniforms& cascadeShadowUniforms,
                                       const CascadeShadowRenderer* cascadeShadowRenderer,
                                       const ScreenSpaceAmbientOcclusion* screenSpaceOcclusion,
                                       const VolumetricCloudNoiseTextures* volumetricCloudNoise,
                                       const AtmosphereLookupTextures* atmosphereLookupTextures,
                                       bool useLinearHdrPipeline, bool reusePrepassDepth) const noexcept {
    if (uploadedInstanceCount_ == 0U || storageBuffer_ == nullptr || boulderVertexBuffer_ == nullptr ||
        boulderIndexBuffer_ == nullptr) {
        return;
    }
    SDL_GPUGraphicsPipeline* pipeline = reusePrepassDepth
                                            ? (useLinearHdrPipeline ? hdrDepthEqualPipeline_ : sdrDepthEqualPipeline_)
                                            : (useLinearHdrPipeline ? hdrDepthWritePipeline_ : sdrDepthWritePipeline_);
    if (pipeline == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    if (cascadeShadowRenderer != nullptr) {
        cascadeShadowRenderer->bindShadowMap(renderPass, 0U);
    }
    if (screenSpaceOcclusion != nullptr) {
        screenSpaceOcclusion->bind(renderPass, 1U);
    }
    if (volumetricCloudNoise != nullptr) {
        volumetricCloudNoise->bind(renderPass, 2U);
    }
    if (atmosphereLookupTextures != nullptr) {
        atmosphereLookupTextures->bind(renderPass, 4U);
    }
    const AtmosphereLookupSamplingUniforms resolvedLookup =
        atmosphereLookupUniforms != nullptr ? *atmosphereLookupUniforms : AtmosphereLookupSamplingUniforms{};
    SDL_PushGPUFragmentUniformData(commands, 0U, &uniforms, sizeof(uniforms));
    SDL_PushGPUFragmentUniformData(commands, 1U, &cascadeShadowUniforms, sizeof(cascadeShadowUniforms));
    SDL_PushGPUFragmentUniformData(commands, 2U, &resolvedLookup, sizeof(resolvedLookup));
    drawArchetypeBatches(renderPass, commands, uniforms);
}

void DynamicSurfaceVoxelRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (!wasSubmitted) {
        uploadedInstanceCount_ = 0U;
        archetypeBuckets_ = {};
        if (hasPendingBoulderAtlasUpload_ && device_ != nullptr) {
            if (boulderVertexBuffer_ != nullptr) {
                SDL_ReleaseGPUBuffer(device_, boulderVertexBuffer_);
            }
            if (boulderIndexBuffer_ != nullptr) {
                SDL_ReleaseGPUBuffer(device_, boulderIndexBuffer_);
            }
            boulderVertexBuffer_ = boulderIndexBuffer_ = nullptr;
            archetypeRanges_ = {};
        }
    }
    hasPendingBoulderAtlasUpload_ = false;
}

} // namespace derivean::render::world
