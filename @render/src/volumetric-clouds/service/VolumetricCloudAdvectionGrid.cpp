// Cohesive RAII toroidal 3D GPU volumetric cloud advection service (295 lines): owns lazy 192x192x32 fp16 density
// and 96x96x16 fp16 velocity ping-pong volumes, fallback zero textures, rollback-safe submission state, paused-clock
// skip optimization, and the 2-pass velocity + semi-Lagrangian advection compute dispatches.
// References: Stam (1999); Schneider (2017, 2023 Nubis) (docs/credits.md).
#include "volumetric-clouds/service/VolumetricCloudAdvectionGrid.hpp"

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"

#include <array>
#include <chrono>
#include <cmath>

namespace derivean::render::volumetricClouds {
namespace {

[[nodiscard]] SDL_GPUTexture* createVolumeTexture3d(SDL_GPUDevice* device, std::uint32_t widthVoxels,
                                                    std::uint32_t heightVoxels, std::uint32_t depthVoxels,
                                                    SDL_GPUTextureFormat format) noexcept {
    const SDL_GPUTextureCreateInfo textureDescription{
        .type = SDL_GPU_TEXTURETYPE_3D,
        .format = format,
        .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE,
        .width = widthVoxels,
        .height = heightVoxels,
        .layer_count_or_depth = depthVoxels,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(device, &textureDescription);
}

} // namespace

VolumetricCloudAdvectionGrid::~VolumetricCloudAdvectionGrid() {
    release();
}

bool VolumetricCloudAdvectionGrid::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    SDL_GPUSampler* sampler = graphicsDevice.linearClampSampler();
    if (gpuDevice == nullptr || sampler == nullptr) {
        return SDL_SetError("VolumetricCloudAdvectionGrid requires an initialized graphics device");
    }
    device_ = gpuDevice;
    linearClampSampler_ = sampler;
    stepVelocityPipeline_ =
        graphicsDevice.acquireCachedComputePipeline(stepVolumetricCloudVelocityPipelineSpecification);
    stepAdvectionPipeline_ =
        graphicsDevice.acquireCachedComputePipeline(stepVolumetricCloudAdvectionPipelineSpecification);
    fallbackDensityVolume_ = device::createFallbackTexture3d(device_, volumetricCloudDensityGridFormat);
    fallbackVelocityVolume_ = device::createFallbackTexture3d(device_, volumetricCloudVelocityGridFormat);
    fallbackClipmapArrayTexture_ = device::createFallbackTexture2dArray(device_, volumetricCloudVelocityGridFormat);
    resetSimulationState();
    fallbackInitialized_ = false;
    pendingFallbackInitialization_ = false;
    if (stepVelocityPipeline_ == nullptr || stepAdvectionPipeline_ == nullptr || fallbackDensityVolume_ == nullptr ||
        fallbackVelocityVolume_ == nullptr || fallbackClipmapArrayTexture_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void VolumetricCloudAdvectionGrid::release() noexcept {
    for (SDL_GPUTexture*& texture : densityVolumes_) {
        device::releaseTextureIfValid(device_, texture);
    }
    for (SDL_GPUTexture*& texture : velocityVolumes_) {
        device::releaseTextureIfValid(device_, texture);
    }
    device::releaseTextureIfValid(device_, fallbackDensityVolume_);
    device::releaseTextureIfValid(device_, fallbackVelocityVolume_);
    device::releaseTextureIfValid(device_, fallbackClipmapArrayTexture_);
    device_ = nullptr;
    stepVelocityPipeline_ = nullptr;
    stepAdvectionPipeline_ = nullptr;
    linearClampSampler_ = nullptr;
    fallbackInitialized_ = false;
    pendingFallbackInitialization_ = false;
    resetSimulationState();
}

void VolumetricCloudAdvectionGrid::resetSimulationState() noexcept {
    activeReadIndex_ = 0U;
    previousReadIndex_ = 0U;
    pendingReadIndex_ = 0U;
    hasPendingStep_ = false;
    hasPendingSamplingUpdate_ = false;
    tracking_ = {};
    stagedTracking_ = {};
    samplingUniforms_ = {};
    committedSamplingUniforms_ = {};
    lastStepEncodeMilliseconds_ = 0.0;
}

void VolumetricCloudAdvectionGrid::finishSubmission(bool wasSubmitted) noexcept {
    if (pendingFallbackInitialization_) {
        if (wasSubmitted) {
            fallbackInitialized_ = true;
        }
        pendingFallbackInitialization_ = false;
    }
    if (hasPendingStep_) {
        if (wasSubmitted) {
            activeReadIndex_ = pendingReadIndex_;
            tracking_ = stagedTracking_;
        } else {
            activeReadIndex_ = previousReadIndex_;
        }
        hasPendingStep_ = false;
    }
    if (hasPendingSamplingUpdate_) {
        if (wasSubmitted) {
            committedSamplingUniforms_ = samplingUniforms_;
        } else {
            samplingUniforms_ = committedSamplingUniforms_;
        }
        hasPendingSamplingUpdate_ = false;
    }
}

bool VolumetricCloudAdvectionGrid::ensureSimulationVolumesAllocated() noexcept {
    if (densityVolumes_[0U] != nullptr && densityVolumes_[1U] != nullptr && velocityVolumes_[0U] != nullptr &&
        velocityVolumes_[1U] != nullptr) {
        return true;
    }
    if (device_ == nullptr) {
        return false;
    }
    for (std::size_t index = 0U; index < 2U; ++index) {
        if (densityVolumes_[index] == nullptr) {
            densityVolumes_[index] = createVolumeTexture3d(
                device_, volumetricCloudDensityGridWidthVoxels, volumetricCloudDensityGridDepthVoxels,
                volumetricCloudDensityGridHeightVoxels, volumetricCloudDensityGridFormat);
        }
        if (velocityVolumes_[index] == nullptr) {
            velocityVolumes_[index] = createVolumeTexture3d(
                device_, volumetricCloudVelocityGridWidthVoxels, volumetricCloudVelocityGridDepthVoxels,
                volumetricCloudVelocityGridHeightVoxels, volumetricCloudVelocityGridFormat);
        }
    }
    return densityVolumes_[0U] != nullptr && densityVolumes_[1U] != nullptr && velocityVolumes_[0U] != nullptr &&
           velocityVolumes_[1U] != nullptr;
}

bool VolumetricCloudAdvectionGrid::ensureFallbacksInitialized(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (fallbackInitialized_ || pendingFallbackInitialization_) {
        return true;
    }
    if (commandBuffer == nullptr || fallbackDensityVolume_ == nullptr || fallbackVelocityVolume_ == nullptr ||
        fallbackClipmapArrayTexture_ == nullptr) {
        return false;
    }
    if (!device::clearSinglePixelFallbackTexture(commandBuffer, fallbackDensityVolume_, 0.0f) ||
        !device::clearSinglePixelFallbackTexture(commandBuffer, fallbackVelocityVolume_, 0.0f) ||
        !device::clearSinglePixelFallbackTexture(commandBuffer, fallbackClipmapArrayTexture_, 0.0f)) {
        return false;
    }
    pendingFallbackInitialization_ = true;
    return true;
}

bool VolumetricCloudAdvectionGrid::step(SDL_GPUCommandBuffer* commandBuffer,
                                        const world::PlanetSurfacePreparedFrame& preparedFrame,
                                        const world::SurfaceLightingClipmap* surfaceClipmap,
                                        const world::VolumetricPlumeRenderer* volumetricPlumeRenderer,
                                        std::span<const VolumetricCloudImpulse> explicitImpulses) noexcept {
    lastStepEncodeMilliseconds_ = 0.0;
    if (device_ == nullptr || commandBuffer == nullptr || stepVelocityPipeline_ == nullptr ||
        stepAdvectionPipeline_ == nullptr || linearClampSampler_ == nullptr) {
        return false;
    }
    if (!ensureFallbacksInitialized(commandBuffer)) {
        return false;
    }

    stagedTracking_ = tracking_;
    VolumetricCloudAdvectionStepUniforms stepUniforms{};
    VolumetricCloudAdvectionSamplingUniforms nextSamplingUniforms{};
    buildVolumetricCloudAdvectionUniforms(preparedFrame, surfaceClipmap, volumetricPlumeRenderer, explicitImpulses,
                                          stagedTracking_, stepUniforms, nextSamplingUniforms);
    samplingUniforms_ = nextSamplingUniforms;
    hasPendingSamplingUpdate_ = true;
    if (samplingUniforms_.verticalMetricsAndActiveFlag.z <= 0.5f) {
        hasPendingStep_ = false;
        return true;
    }
    if (!ensureSimulationVolumesAllocated()) {
        samplingUniforms_ = committedSamplingUniforms_;
        hasPendingSamplingUpdate_ = false;
        return false;
    }

    // Skip 3D velocity & advection compute dispatches cleanly when the clock is paused, the toroidal window has not
    // shifted, and no active impulses or plumes perturb the volume (bit-exact frozen state at 0.00 ms GPU cost).
    const bool isBootstrapStep = stepUniforms.ambientWindAndBootstrapFlag.w > 0.5f;
    const bool originStationary = std::abs(stepUniforms.gridOriginChartAndVerticalExtentMeters.x -
                                           stepUniforms.previousOriginAndStepDeltaSeconds.x) <= 1.0e-3f &&
                                  std::abs(stepUniforms.gridOriginChartAndVerticalExtentMeters.y -
                                           stepUniforms.previousOriginAndStepDeltaSeconds.y) <= 1.0e-3f &&
                                  std::abs(stepUniforms.gridOriginChartAndVerticalExtentMeters.z -
                                           stepUniforms.previousOriginAndStepDeltaSeconds.z) <= 1.0e-3f;
    const bool hasActiveImpulses = stepUniforms.impulseCountClipmapTimeAndRadius.x > 0.5f;
    if (tracking_.initialized && !isBootstrapStep && originStationary && !hasActiveImpulses &&
        stepUniforms.previousOriginAndStepDeltaSeconds.w <= 1.0e-6f) {
        previousReadIndex_ = activeReadIndex_;
        pendingReadIndex_ = activeReadIndex_;
        hasPendingStep_ = true;
        return true;
    }

    const auto encodeStarted = std::chrono::steady_clock::now();
    const std::uint32_t readIndex = activeReadIndex_;
    const std::uint32_t writeIndex = 1U - activeReadIndex_;
    const bool clipmapAvailable = surfaceClipmap != nullptr && surfaceClipmap->heightEmissionTexture() != nullptr &&
                                  surfaceClipmap->sampler() != nullptr;
    SDL_GPUTexture* clipmapHeightTexture =
        clipmapAvailable ? surfaceClipmap->heightEmissionTexture() : fallbackClipmapArrayTexture_;
    SDL_GPUSampler* clipmapSampler = clipmapAvailable ? surfaceClipmap->sampler() : linearClampSampler_;

    // Pass 1: Update 96x96x16 3D airflow velocity & vorticity field (synoptic wind + terrain slip deflection +
    // impulses).
    {
        const SDL_GPUStorageTextureReadWriteBinding velocityOutputBinding{
            .texture = velocityVolumes_[writeIndex],
            .mip_level = 0U,
            .layer = 0U,
            .cycle = true,
        };
        SDL_GPUComputePass* velocityPass =
            SDL_BeginGPUComputePass(commandBuffer, &velocityOutputBinding, 1U, nullptr, 0U);
        if (velocityPass == nullptr) {
            return false;
        }
        const std::array<SDL_GPUTextureSamplerBinding, 2U> velocitySamplers{{
            {velocityVolumes_[readIndex], linearClampSampler_},
            {clipmapHeightTexture, clipmapSampler},
        }};
        SDL_BindGPUComputePipeline(velocityPass, stepVelocityPipeline_);
        SDL_BindGPUComputeSamplers(velocityPass, 0U, velocitySamplers.data(),
                                   static_cast<std::uint32_t>(velocitySamplers.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &stepUniforms, sizeof(stepUniforms));
        SDL_DispatchGPUCompute(velocityPass,
                               volumetricCloudVelocityGridWidthVoxels / volumetricCloudAdvectionThreadGroupSizeX,
                               volumetricCloudVelocityGridDepthVoxels / volumetricCloudAdvectionThreadGroupSizeY, 1U);
        SDL_EndGPUComputePass(velocityPass);
    }

    // Pass 2: Semi-Lagrangian 3D advection (192x192x32) with windward orographic condensation, leeward Foehn drying,
    // zero-rock-clipping terrain clearance, and interactive moisture/buoyancy injection.
    {
        const SDL_GPUStorageTextureReadWriteBinding densityOutputBinding{
            .texture = densityVolumes_[writeIndex],
            .mip_level = 0U,
            .layer = 0U,
            .cycle = true,
        };
        SDL_GPUComputePass* advectionPass =
            SDL_BeginGPUComputePass(commandBuffer, &densityOutputBinding, 1U, nullptr, 0U);
        if (advectionPass == nullptr) {
            return false;
        }
        const std::array<SDL_GPUTextureSamplerBinding, 3U> advectionSamplers{{
            {densityVolumes_[readIndex], linearClampSampler_},
            {velocityVolumes_[writeIndex], linearClampSampler_},
            {clipmapHeightTexture, clipmapSampler},
        }};
        SDL_BindGPUComputePipeline(advectionPass, stepAdvectionPipeline_);
        SDL_BindGPUComputeSamplers(advectionPass, 0U, advectionSamplers.data(),
                                   static_cast<std::uint32_t>(advectionSamplers.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &stepUniforms, sizeof(stepUniforms));
        SDL_DispatchGPUCompute(advectionPass,
                               volumetricCloudDensityGridWidthVoxels / volumetricCloudAdvectionThreadGroupSizeX,
                               volumetricCloudDensityGridDepthVoxels / volumetricCloudAdvectionThreadGroupSizeY, 1U);
        SDL_EndGPUComputePass(advectionPass);
    }

    // Immediately make writeIndex visible to downstream passes recorded in the same command buffer (Beer Shadow Map,
    // Sky Raymarch, Aerial Froxels), and commit tracking on finishSubmission(true).
    previousReadIndex_ = readIndex;
    pendingReadIndex_ = writeIndex;
    activeReadIndex_ = writeIndex;
    hasPendingStep_ = true;
    lastStepEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
    return true;
}

} // namespace derivean::render::volumetricClouds
