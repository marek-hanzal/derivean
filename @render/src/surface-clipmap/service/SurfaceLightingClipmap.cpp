#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"

#include "surface-clipmap/fn/DispatchSurfaceClipmapBake.hpp"
#include "surface-clipmap/fn/SurfaceClipmapGpuResources.hpp"
#include "surface-clipmap/fn/UploadSurfaceClipmapRegions.hpp"

#include <array>
#include <bit>
#include <chrono>
#include <vector>

namespace derivean::render::world {

SurfaceLightingClipmap::~SurfaceLightingClipmap() {
    release();
}

bool SurfaceLightingClipmap::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    if (gpuDevice == nullptr) {
        return SDL_SetError("SurfaceLightingClipmap requires an initialized graphics device");
    }
    device_ = gpuDevice;

    SurfaceClipmapBakeResources createdResources{};
    if (!createSurfaceClipmapBakeResources(graphicsDevice, createdResources)) {
        release();
        return false;
    }
    outgoingRadiancePipeline_ = createdResources.outgoingRadiancePipeline;
    indirectLightingPipeline_ = createdResources.indirectLightingPipeline;
    heightEmissionTexture_ = createdResources.heightEmissionTexture;
    albedoTexture_ = createdResources.albedoTexture;
    heightRadianceTexture_ = createdResources.heightRadianceTexture;
    indirectIrradianceTexture_ = createdResources.indirectIrradianceTexture;
    lightingDirectionTexture_ = createdResources.lightingDirectionTexture;
    sampler_ = createdResources.sampler;

    const std::uint32_t initialTransferBytes =
        surfaceClipmapRingCount * surfaceClipmapResolution * surfaceClipmapResolution *
        (surfaceClipmapBytesPerHalfFloatTexel + surfaceClipmapBytesPerAlbedoTexel);
    if (!ensureTransferBufferCapacity(initialTransferBytes)) {
        release();
        return false;
    }
    return true;
}

void SurfaceLightingClipmap::release() noexcept {
    if (device_ != nullptr) {
        if (transferBuffer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device_, transferBuffer_);
        }
        SurfaceClipmapBakeResources resources{
            .outgoingRadiancePipeline = outgoingRadiancePipeline_,
            .indirectLightingPipeline = indirectLightingPipeline_,
            .heightEmissionTexture = heightEmissionTexture_,
            .albedoTexture = albedoTexture_,
            .heightRadianceTexture = heightRadianceTexture_,
            .indirectIrradianceTexture = indirectIrradianceTexture_,
            .lightingDirectionTexture = lightingDirectionTexture_,
            .sampler = sampler_,
        };
        releaseSurfaceClipmapBakeResources(device_, resources);
    }
    device_ = nullptr;
    outgoingRadiancePipeline_ = nullptr;
    indirectLightingPipeline_ = nullptr;
    heightEmissionTexture_ = nullptr;
    albedoTexture_ = nullptr;
    heightRadianceTexture_ = nullptr;
    indirectIrradianceTexture_ = nullptr;
    lightingDirectionTexture_ = nullptr;
    sampler_ = nullptr;
    transferBuffer_ = nullptr;
    transferBufferCapacityBytes_ = 0U;
    for (auto& ring : rings_) {
        ring = {};
    }
    tracking_ = {};
    uniforms_ = {};
    lastBakedAtmosphericShellParameters_ = {0.0f, 8400.0f, 0.00465f, 0.0f};
    lastBakedAtmosphericOptics_ = {};
    hasBakedLighting_ = false;
    hasPendingGpuUpdate_ = false;
    lastUpdateMilliseconds_ = 0.0;
    lastUpdatedTexelCount_ = 0U;
}

bool SurfaceLightingClipmap::ensureTransferBufferCapacity(std::uint32_t requiredBytes) {
    if (transferBuffer_ != nullptr && transferBufferCapacityBytes_ >= requiredBytes) {
        return true;
    }
    const std::uint32_t capacity = std::bit_ceil(requiredBytes);
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, capacity, 0U};
    SDL_GPUTransferBuffer* created = SDL_CreateGPUTransferBuffer(device_, &transferInformation);
    if (created == nullptr) {
        return false;
    }
    if (transferBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device_, transferBuffer_);
    }
    transferBuffer_ = created;
    transferBufferCapacityBytes_ = capacity;
    return true;
}

bool SurfaceLightingClipmap::update(SDL_GPUCommandBuffer* commands,
                                    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                    const engine::surfaceExplorer::SurfaceRelief* relief,
                                    const glm::vec4& localSunDirectionAndIrradiance,
                                    const glm::vec4& localMoonDirectionAndIrradiance, core::WorkQueue* workQueue,
                                    const glm::vec4& atmosphericShellParameters,
                                    const AtmosphericOpticalUniforms& atmosphericOptics,
                                    bool allowStaggeredReanchorReset) {
    if (device_ == nullptr || heightEmissionTexture_ == nullptr || outgoingRadiancePipeline_ == nullptr ||
        indirectLightingPipeline_ == nullptr || commands == nullptr) {
        return false;
    }
    const auto updateStarted = std::chrono::steady_clock::now();
    const SurfaceClipmapUpdateResult updateResult = updateSurfaceClipmapRings(
        rings_, tracking_, explorer, radiusMeters, relief, workQueue, allowStaggeredReanchorReset);
    uniforms_ = updateResult.uniforms;
    lastUpdatedTexelCount_ = updateResult.updatedTexelCount;

    const auto invalidateAfterGpuFailure = [&]() noexcept {
        for (auto& ring : rings_) {
            ring.initialized = false;
        }
        tracking_.staggeredRingResetActive = false;
        hasBakedLighting_ = false;
        hasPendingGpuUpdate_ = false;
    };

    bool bakeRequired = false;
    std::uint32_t highestDirtyRing = 0U;
    if (!updateResult.dirtyRectangles.empty()) {
        std::vector<SurfaceClipmapRectangleStagingOffsets> rectangleOffsets;
        std::uint32_t totalStagingBytes = 0U;
        if (planSurfaceClipmapStagingOffsets(updateResult.dirtyRectangles, rectangleOffsets, totalStagingBytes,
                                             highestDirtyRing)) {
            if (!ensureTransferBufferCapacity(totalStagingBytes) ||
                !uploadSurfaceClipmapDirtyRectangles(device_, commands, heightEmissionTexture_, albedoTexture_,
                                                     transferBuffer_, rings_, updateResult.dirtyRectangles,
                                                     rectangleOffsets)) {
                invalidateAfterGpuFailure();
                return false;
            }
            bakeRequired = true;
        }
    }

    const glm::vec4 sanitizedAtmosphericShellParameters =
        sanitizeSurfaceClipmapAtmosphericShellParameters(atmosphericShellParameters);
    const bool lightingChanged = didSurfaceClipmapLightingStateChange(
        hasBakedLighting_, lastBakedSunDirectionAndIrradiance_, lastBakedMoonDirectionAndIrradiance_,
        lastBakedAtmosphericShellParameters_, lastBakedAtmosphericOptics_, localSunDirectionAndIrradiance,
        localMoonDirectionAndIrradiance, sanitizedAtmosphericShellParameters, atmosphericOptics);
    if (lightingChanged) {
        bakeRequired = true;
        highestDirtyRing = surfaceClipmapRingCount - 1U;
    }

    if (bakeRequired) {
        const SurfaceClipmapBakeResources bakeResources{
            .outgoingRadiancePipeline = outgoingRadiancePipeline_,
            .indirectLightingPipeline = indirectLightingPipeline_,
            .heightEmissionTexture = heightEmissionTexture_,
            .albedoTexture = albedoTexture_,
            .heightRadianceTexture = heightRadianceTexture_,
            .indirectIrradianceTexture = indirectIrradianceTexture_,
            .lightingDirectionTexture = lightingDirectionTexture_,
            .sampler = sampler_,
        };
        if (!dispatchSurfaceClipmapUnifiedBake(commands, bakeResources, rings_, uniforms_, highestDirtyRing,
                                               radiusMeters, localSunDirectionAndIrradiance,
                                               localMoonDirectionAndIrradiance, sanitizedAtmosphericShellParameters,
                                               atmosphericOptics)) {
            invalidateAfterGpuFailure();
            return false;
        }
        lastBakedSunDirectionAndIrradiance_ = localSunDirectionAndIrradiance;
        lastBakedMoonDirectionAndIrradiance_ = localMoonDirectionAndIrradiance;
        lastBakedAtmosphericShellParameters_ = sanitizedAtmosphericShellParameters;
        lastBakedAtmosphericOptics_ = atmosphericOptics;
        hasBakedLighting_ = true;
    }
    if (!updateResult.dirtyRectangles.empty() || bakeRequired) {
        hasPendingGpuUpdate_ = true;
    }

    lastUpdateMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - updateStarted).count();
    return true;
}

void SurfaceLightingClipmap::finishSubmission(bool wasSubmitted) noexcept {
    if (!wasSubmitted && hasPendingGpuUpdate_) {
        for (auto& ring : rings_) {
            ring.initialized = false;
        }
        tracking_.staggeredRingResetActive = false;
        hasBakedLighting_ = false;
    }
    hasPendingGpuUpdate_ = false;
}

void SurfaceLightingClipmap::bind(SDL_GPURenderPass* renderPass) const noexcept {
    if (renderPass == nullptr || heightEmissionTexture_ == nullptr || indirectIrradianceTexture_ == nullptr ||
        lightingDirectionTexture_ == nullptr || sampler_ == nullptr) {
        return;
    }
    const std::array<SDL_GPUTextureSamplerBinding, 3U> bindings{{
        {heightEmissionTexture_, sampler_},
        {indirectIrradianceTexture_, sampler_},
        {lightingDirectionTexture_, sampler_},
    }};
    SDL_BindGPUFragmentSamplers(renderPass, 0U, bindings.data(), static_cast<Uint32>(bindings.size()));
}

} // namespace derivean::render::world
