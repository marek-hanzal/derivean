#include "volumetric-shadows/service/VolumetricShadowMapRenderer.hpp"

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "volumetric-clouds/service/VolumetricCloudAdvectionGrid.hpp"
#include "volumetric-shadows/fn/BuildVolumetricShadowMapUniforms.hpp"

#include <array>
#include <chrono>
#include <cstring>

namespace derivean::render::volumetricShadows {

VolumetricShadowMapRenderer::~VolumetricShadowMapRenderer() {
    release();
}

bool VolumetricShadowMapRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    SDL_GPUSampler* sampler = graphicsDevice.linearClampSampler();
    if (gpuDevice == nullptr || sampler == nullptr) {
        return SDL_SetError("VolumetricShadowMapRenderer requires an initialized graphics device");
    }
    device_ = gpuDevice;
    linearClampSampler_ = sampler;
    bakePipeline_ = graphicsDevice.acquireCachedComputePipeline(bakeVolumetricBeerShadowMapPipelineSpecification);
    const SDL_GPUBufferCreateInfo fallbackBufferDescription{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        .size = volumetricBeerShadowFallbackBufferByteSize,
        .props = 0U,
    };
    fallbackInactiveBuffer_ = SDL_CreateGPUBuffer(device_, &fallbackBufferDescription);
    fallbackAdvectionVolume_ =
        device::createFallbackTexture3d(device_, volumetricClouds::volumetricCloudDensityGridFormat);
    fallbackTerrainBounceTexture_ =
        device::createTexture2d(device_, 1U, 1U, device::fallbackHdrColorTextureFormat,
                                SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER);
    fallbackInitialized_ = false;
    pendingFallbackInitialization_ = false;
    isActiveForCurrentFrame_ = false;
    committedActiveForCurrentFrame_ = false;
    hasPendingFrame_ = false;
    lastBakeEncodeMilliseconds_ = 0.0;
    if (bakePipeline_ == nullptr || fallbackInactiveBuffer_ == nullptr || fallbackAdvectionVolume_ == nullptr ||
        fallbackTerrainBounceTexture_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void VolumetricShadowMapRenderer::release() noexcept {
    if (device_ != nullptr) {
        if (shadowMapBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, shadowMapBuffer_);
        }
        if (fallbackInactiveBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, fallbackInactiveBuffer_);
        }
    }
    device::releaseTextureIfValid(device_, fallbackAdvectionVolume_);
    device::releaseTextureIfValid(device_, fallbackTerrainBounceTexture_);
    device_ = nullptr;
    bakePipeline_ = nullptr;
    linearClampSampler_ = nullptr;
    shadowMapBuffer_ = nullptr;
    fallbackInactiveBuffer_ = nullptr;
    fallbackInitialized_ = false;
    pendingFallbackInitialization_ = false;
    isActiveForCurrentFrame_ = false;
    committedActiveForCurrentFrame_ = false;
    hasPendingFrame_ = false;
    lastBakeEncodeMilliseconds_ = 0.0;
}

void VolumetricShadowMapRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (pendingFallbackInitialization_) {
        if (wasSubmitted) {
            fallbackInitialized_ = true;
        }
        pendingFallbackInitialization_ = false;
    }
    if (hasPendingFrame_) {
        if (wasSubmitted) {
            committedActiveForCurrentFrame_ = isActiveForCurrentFrame_;
        } else {
            isActiveForCurrentFrame_ = committedActiveForCurrentFrame_;
        }
        hasPendingFrame_ = false;
    }
}

bool VolumetricShadowMapRenderer::ensureShadowMapBufferAllocated() noexcept {
    if (shadowMapBuffer_ != nullptr) {
        return true;
    }
    if (device_ == nullptr) {
        return false;
    }
    const SDL_GPUBufferCreateInfo shadowBufferDescription{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                 SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        .size = volumetricBeerShadowBufferByteSize,
        .props = 0U,
    };
    shadowMapBuffer_ = SDL_CreateGPUBuffer(device_, &shadowBufferDescription);
    return shadowMapBuffer_ != nullptr;
}

bool VolumetricShadowMapRenderer::ensureFallbackInitialized(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (fallbackInitialized_ || pendingFallbackInitialization_) {
        return true;
    }
    if (device_ == nullptr || commandBuffer == nullptr || fallbackInactiveBuffer_ == nullptr ||
        fallbackAdvectionVolume_ == nullptr || fallbackTerrainBounceTexture_ == nullptr) {
        return false;
    }
    if (!device::clearSinglePixelFallbackTexture(commandBuffer, fallbackAdvectionVolume_, 0.0f) ||
        !device::clearSinglePixelFallbackTexture(commandBuffer, fallbackTerrainBounceTexture_, 0.0f) ||
        !device::uploadZeroedFallbackStorageBuffer(device_, commandBuffer, fallbackInactiveBuffer_,
                                                   volumetricBeerShadowFallbackBufferByteSize)) {
        return false;
    }
    pendingFallbackInitialization_ = true;
    return true;
}

bool VolumetricShadowMapRenderer::update(SDL_GPUCommandBuffer* commandBuffer,
                                         const world::PlanetSurfacePreparedFrame& preparedFrame,
                                         const world::VolumetricCloudNoiseTextures& volumetricCloudNoise,
                                         const volumetricClouds::VolumetricCloudAdvectionGrid* advectionGrid,
                                         const terrainBounce::TerrainBounceSamplingUniforms& terrainBounceSampling,
                                         const world::VolumetricPlumeRenderer* volumetricPlumeRenderer,
                                         bool clayGeometryMode, SDL_GPUTexture* terrainBounceRadianceTexture) noexcept {
    lastBakeEncodeMilliseconds_ = 0.0;
    isActiveForCurrentFrame_ = false;
    hasPendingFrame_ = true;
    if (device_ == nullptr || commandBuffer == nullptr || bakePipeline_ == nullptr || linearClampSampler_ == nullptr) {
        return false;
    }
    if (!ensureFallbackInitialized(commandBuffer)) {
        return false;
    }

    const volumetricClouds::VolumetricCloudAdvectionSamplingUniforms advectionSampling =
        advectionGrid != nullptr ? advectionGrid->samplingUniforms()
                                 : volumetricClouds::VolumetricCloudAdvectionSamplingUniforms{};
    VolumetricBeerShadowBakeUniforms bakeUniforms{};
    buildVolumetricBeerShadowBakeUniforms(preparedFrame, advectionSampling, terrainBounceSampling,
                                          volumetricPlumeRenderer, clayGeometryMode, bakeUniforms,
                                          terrainBounceRadianceTexture != nullptr);
    if (bakeUniforms.header.lightDirectionWorldAndActiveFlag.w <= 0.5f) {
        return true;
    }
    if (!ensureShadowMapBufferAllocated()) {
        return false;
    }

    const auto encodeStarted = std::chrono::steady_clock::now();
    const SDL_GPUStorageBufferReadWriteBinding outputBinding{
        .buffer = shadowMapBuffer_,
        .cycle = true,
    };
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &outputBinding, 1U);
    if (computePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(computePass, bakePipeline_);
    // Slot 0: VolumetricCloudNoise shape 3D texture, Slot 1: 3D GPU advection density volume, Slot 2: 64x64 bounce map.
    volumetricCloudNoise.bindComputeShapeOnly(computePass, 0U);
    const std::array<SDL_GPUTextureSamplerBinding, 2U> extraBindings{{
        {(advectionGrid != nullptr && advectionGrid->isActiveForCurrentFrame()) ? advectionGrid->currentDensityVolume()
                                                                                : fallbackAdvectionVolume_,
         linearClampSampler_},
        {terrainBounceRadianceTexture != nullptr ? terrainBounceRadianceTexture : fallbackTerrainBounceTexture_,
         linearClampSampler_},
    }};
    SDL_BindGPUComputeSamplers(computePass, 1U, extraBindings.data(), static_cast<std::uint32_t>(extraBindings.size()));
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &bakeUniforms, sizeof(bakeUniforms));
    constexpr std::uint32_t groupCount = volumetricBeerShadowResolutionTexels / volumetricBeerShadowThreadGroupSize;
    SDL_DispatchGPUCompute(computePass, groupCount, groupCount, volumetricBeerShadowCascadeCount);
    SDL_EndGPUComputePass(computePass);

    isActiveForCurrentFrame_ = true;
    lastBakeEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
    return true;
}

} // namespace derivean::render::volumetricShadows
