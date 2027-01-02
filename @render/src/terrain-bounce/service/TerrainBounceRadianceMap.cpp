#include "terrain-bounce/service/TerrainBounceRadianceMap.hpp"

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "terrain-bounce/fn/BuildTerrainBounceUniforms.hpp"

#include <array>
#include <chrono>

namespace derivean::render::terrainBounce {

TerrainBounceRadianceMap::~TerrainBounceRadianceMap() {
    release();
}

bool TerrainBounceRadianceMap::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    SDL_GPUSampler* sampler = graphicsDevice.linearClampSampler();
    if (gpuDevice == nullptr || sampler == nullptr) {
        return SDL_SetError("TerrainBounceRadianceMap requires an initialized graphics device");
    }
    device_ = gpuDevice;
    linearClampSampler_ = sampler;
    bakePipeline_ = graphicsDevice.acquireCachedComputePipeline(bakeTerrainBounceRadiancePipelineSpecification);
    fallbackZeroTexture_ = device::createTexture2d(device_, 1U, 1U, terrainBounceTextureFormat,
                                                   SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER);
    fallbackClipmapArrayTexture_ = device::createFallbackTexture2dArray(device_, terrainBounceTextureFormat);
    fallbackInitialized_ = false;
    pendingFallbackInitialization_ = false;
    hasPendingFrame_ = false;
    samplingUniforms_ = {};
    committedSamplingUniforms_ = {};
    lastBakeEncodeMilliseconds_ = 0.0;
    if (bakePipeline_ == nullptr || fallbackZeroTexture_ == nullptr || fallbackClipmapArrayTexture_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void TerrainBounceRadianceMap::release() noexcept {
    device::releaseTextureIfValid(device_, radianceTexture_);
    device::releaseTextureIfValid(device_, fallbackZeroTexture_);
    device::releaseTextureIfValid(device_, fallbackClipmapArrayTexture_);
    device_ = nullptr;
    bakePipeline_ = nullptr;
    linearClampSampler_ = nullptr;
    samplingUniforms_ = {};
    committedSamplingUniforms_ = {};
    fallbackInitialized_ = false;
    pendingFallbackInitialization_ = false;
    hasPendingFrame_ = false;
    lastBakeEncodeMilliseconds_ = 0.0;
}

void TerrainBounceRadianceMap::finishSubmission(bool wasSubmitted) noexcept {
    if (pendingFallbackInitialization_) {
        if (wasSubmitted) {
            fallbackInitialized_ = true;
        }
        pendingFallbackInitialization_ = false;
    }
    if (hasPendingFrame_) {
        if (wasSubmitted) {
            committedSamplingUniforms_ = samplingUniforms_;
        } else {
            samplingUniforms_ = committedSamplingUniforms_;
        }
        hasPendingFrame_ = false;
    }
}

bool TerrainBounceRadianceMap::ensureRadianceTextureAllocated() noexcept {
    if (radianceTexture_ != nullptr) {
        return true;
    }
    if (device_ == nullptr) {
        return false;
    }
    const SDL_GPUTextureCreateInfo textureDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = terrainBounceTextureFormat,
        .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE,
        .width = terrainBounceMapResolutionTexels,
        .height = terrainBounceMapResolutionTexels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    radianceTexture_ = SDL_CreateGPUTexture(device_, &textureDescription);
    return radianceTexture_ != nullptr;
}

bool TerrainBounceRadianceMap::ensureFallbackZeroInitialized(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (fallbackInitialized_ || pendingFallbackInitialization_) {
        return true;
    }
    if (commandBuffer == nullptr || fallbackZeroTexture_ == nullptr || fallbackClipmapArrayTexture_ == nullptr) {
        return false;
    }
    if (!device::clearSinglePixelFallbackTexture(commandBuffer, fallbackZeroTexture_, 0.0f) ||
        !device::clearSinglePixelFallbackTexture(commandBuffer, fallbackClipmapArrayTexture_, 0.0f)) {
        return false;
    }
    pendingFallbackInitialization_ = true;
    return true;
}

bool TerrainBounceRadianceMap::update(SDL_GPUCommandBuffer* commandBuffer,
                                      const world::PlanetSurfacePreparedFrame& preparedFrame,
                                      const world::SurfaceLightingClipmap* surfaceClipmap,
                                      const world::VolumetricPlumeRenderer* volumetricPlumeRenderer) noexcept {
    lastBakeEncodeMilliseconds_ = 0.0;
    hasPendingFrame_ = true;
    if (device_ == nullptr || commandBuffer == nullptr || bakePipeline_ == nullptr || linearClampSampler_ == nullptr) {
        samplingUniforms_ = {};
        return false;
    }
    if (!ensureFallbackZeroInitialized(commandBuffer)) {
        samplingUniforms_ = {};
        return false;
    }

    TerrainBounceBakeUniforms bakeUniforms{};
    buildTerrainBounceUniforms(preparedFrame, surfaceClipmap, volumetricPlumeRenderer, bakeUniforms, samplingUniforms_);
    if (bakeUniforms.originChartAndTexelSpacingMeters.w <= 0.5f) {
        return true;
    }
    if (!ensureRadianceTextureAllocated()) {
        return false;
    }

    const auto encodeStarted = std::chrono::steady_clock::now();
    const bool clipmapReady = surfaceClipmap != nullptr && surfaceClipmap->hasBakedLighting() &&
                              surfaceClipmap->heightRadianceTexture() != nullptr &&
                              surfaceClipmap->albedoTexture() != nullptr && surfaceClipmap->sampler() != nullptr;
    const std::array<SDL_GPUTextureSamplerBinding, 2U> inputSamplers{{
        {clipmapReady ? surfaceClipmap->heightRadianceTexture() : fallbackClipmapArrayTexture_,
         clipmapReady ? surfaceClipmap->sampler() : linearClampSampler_},
        {clipmapReady ? surfaceClipmap->albedoTexture() : fallbackClipmapArrayTexture_,
         clipmapReady ? surfaceClipmap->sampler() : linearClampSampler_},
    }};
    const SDL_GPUStorageTextureReadWriteBinding outputBinding{
        .texture = radianceTexture_,
        .mip_level = 0U,
        .layer = 0U,
        .cycle = true,
    };
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, &outputBinding, 1U, nullptr, 0U);
    if (computePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(computePass, bakePipeline_);
    SDL_BindGPUComputeSamplers(computePass, 0U, inputSamplers.data(), static_cast<std::uint32_t>(inputSamplers.size()));
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &bakeUniforms, sizeof(bakeUniforms));
    constexpr std::uint32_t groupCount = terrainBounceMapResolutionTexels / terrainBounceMapThreadGroupSize;
    SDL_DispatchGPUCompute(computePass, groupCount, groupCount, 1U);
    SDL_EndGPUComputePass(computePass);
    lastBakeEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
    return true;
}

} // namespace derivean::render::terrainBounce
