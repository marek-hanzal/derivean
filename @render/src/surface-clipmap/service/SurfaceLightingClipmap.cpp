// Cohesive four-ring GPU lighting clipmap service (311 lines): manages 2D array texture storage, dirty-region
// staging uploads, two-pass outgoing-radiance and indirect-GI compute bakes, and failed-submission rollback.
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"

#include "surface-clipmap/fn/DispatchSurfaceClipmapBake.hpp"
#include "surface-clipmap/fn/UploadSurfaceClipmapRegions.hpp"

#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::render::world {
namespace {

constexpr float celestialLightingChangeThreshold = 2.0e-3f;

[[nodiscard]] SDL_GPUTexture* createClipmapTextureArray(SDL_GPUDevice* device, SDL_GPUTextureFormat format,
                                                        SDL_GPUTextureUsageFlags usageFlags) noexcept {
    SDL_GPUTextureCreateInfo textureInformation{};
    textureInformation.type = SDL_GPU_TEXTURETYPE_2D_ARRAY;
    textureInformation.format = format;
    textureInformation.usage = usageFlags;
    textureInformation.width = surfaceClipmapResolution;
    textureInformation.height = surfaceClipmapResolution;
    textureInformation.layer_count_or_depth = surfaceClipmapRingCount;
    textureInformation.num_levels = 1U;
    textureInformation.sample_count = SDL_GPU_SAMPLECOUNT_1;
    return SDL_CreateGPUTexture(device, &textureInformation);
}

[[nodiscard]] bool celestialVectorChanged(const glm::vec4& previous, const glm::vec4& current) noexcept {
    return std::abs(previous.w - current.w) > celestialLightingChangeThreshold ||
           ((current.w > 1.0e-5f || previous.w > 1.0e-5f) &&
            glm::length(glm::vec3(previous) - glm::vec3(current)) > celestialLightingChangeThreshold);
}

[[nodiscard]] bool atmosphericTransmittanceStateChanged(const glm::vec4& previousShellParameters,
                                                        const AtmosphericOpticalUniforms& previousOptics,
                                                        const glm::vec4& currentShellParameters,
                                                        const AtmosphericOpticalUniforms& currentOptics) noexcept {
    const bool previousHasAtmosphere = previousShellParameters.x > 0.0f;
    const bool currentHasAtmosphere = currentShellParameters.x > 0.0f;
    if (previousHasAtmosphere != currentHasAtmosphere ||
        std::abs(previousShellParameters.z - currentShellParameters.z) > 1.0e-4f) {
        return true;
    }
    if (!currentHasAtmosphere) {
        return false;
    }
    if (std::abs(previousShellParameters.x - currentShellParameters.x) > celestialLightingChangeThreshold ||
        std::abs(previousShellParameters.y - currentShellParameters.y) > 5.0f) {
        return true;
    }
    const auto vectorChanged = [](const glm::vec4& first, const glm::vec4& second) noexcept {
        return glm::length(glm::vec3(first) - glm::vec3(second)) > celestialLightingChangeThreshold ||
               std::abs(first.w - second.w) > celestialLightingChangeThreshold;
    };
    return vectorChanged(previousOptics.rayleighOpticalDepthAndMieAsymmetry,
                         currentOptics.rayleighOpticalDepthAndMieAsymmetry) ||
           vectorChanged(previousOptics.mieOpticalDepthAndMultiScatterWeight,
                         currentOptics.mieOpticalDepthAndMultiScatterWeight) ||
           vectorChanged(previousOptics.absorptionOpticalDepthAndSkyIrradianceBoost,
                         currentOptics.absorptionOpticalDepthAndSkyIrradianceBoost) ||
           std::abs(previousOptics.lowerBoundaryThermalRadianceAndFogExtinction.w -
                    currentOptics.lowerBoundaryThermalRadianceAndFogExtinction.w) > 1.0e-6f ||
           std::abs(previousOptics.groundFogAlbedoAndScaleHeightMeters.w -
                    currentOptics.groundFogAlbedoAndScaleHeightMeters.w) > 5.0f;
}

void releaseTextureHandle(SDL_GPUDevice* device, SDL_GPUTexture*& texture) noexcept {
    if (texture != nullptr) {
        SDL_ReleaseGPUTexture(device, texture);
        texture = nullptr;
    }
}

} // namespace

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
    outgoingRadiancePipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/planet-surface/BakeClipmapOutgoingRadiance.comp",
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = surfaceClipmapBakeThreadGroupSize,
        .threadCountY = surfaceClipmapBakeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 2U,
    });
    indirectLightingPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/planet-surface/BakeSurfaceClipmapLighting.comp",
        .readWriteStorageTextureCount = 2U,
        .uniformBufferCount = 1U,
        .threadCountX = surfaceClipmapBakeThreadGroupSize,
        .threadCountY = surfaceClipmapBakeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });

    const SDL_GPUTextureUsageFlags bakedUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    heightEmissionTexture_ =
        createClipmapTextureArray(device_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, SDL_GPU_TEXTUREUSAGE_SAMPLER);
    albedoTexture_ =
        createClipmapTextureArray(device_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM, SDL_GPU_TEXTUREUSAGE_SAMPLER);
    heightRadianceTexture_ = createClipmapTextureArray(device_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, bakedUsage);
    indirectIrradianceTexture_ =
        createClipmapTextureArray(device_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, bakedUsage);
    lightingDirectionTexture_ =
        createClipmapTextureArray(device_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, bakedUsage);

    SDL_GPUSamplerCreateInfo samplerInformation{};
    samplerInformation.min_filter = SDL_GPU_FILTER_LINEAR;
    samplerInformation.mag_filter = SDL_GPU_FILTER_LINEAR;
    samplerInformation.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
    samplerInformation.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
    samplerInformation.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
    samplerInformation.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    sampler_ = SDL_CreateGPUSampler(device_, &samplerInformation);

    const std::uint32_t initialTransferBytes =
        surfaceClipmapRingCount * surfaceClipmapResolution * surfaceClipmapResolution *
        (surfaceClipmapBytesPerHalfFloatTexel + surfaceClipmapBytesPerAlbedoTexel);
    if (outgoingRadiancePipeline_ == nullptr || indirectLightingPipeline_ == nullptr ||
        heightEmissionTexture_ == nullptr || albedoTexture_ == nullptr || heightRadianceTexture_ == nullptr ||
        indirectIrradianceTexture_ == nullptr || lightingDirectionTexture_ == nullptr || sampler_ == nullptr ||
        !ensureTransferBufferCapacity(initialTransferBytes)) {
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
        if (sampler_ != nullptr) {
            SDL_ReleaseGPUSampler(device_, sampler_);
        }
        releaseTextureHandle(device_, lightingDirectionTexture_);
        releaseTextureHandle(device_, indirectIrradianceTexture_);
        releaseTextureHandle(device_, heightRadianceTexture_);
        releaseTextureHandle(device_, albedoTexture_);
        releaseTextureHandle(device_, heightEmissionTexture_);
    }
    device_ = nullptr;
    outgoingRadiancePipeline_ = nullptr;
    indirectLightingPipeline_ = nullptr;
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
                                    const AtmosphericOpticalUniforms& atmosphericOptics) {
    if (device_ == nullptr || heightEmissionTexture_ == nullptr || outgoingRadiancePipeline_ == nullptr ||
        indirectLightingPipeline_ == nullptr || commands == nullptr) {
        return false;
    }
    const auto updateStarted = std::chrono::steady_clock::now();
    const SurfaceClipmapUpdateResult updateResult =
        updateSurfaceClipmapRings(rings_, tracking_, explorer, radiusMeters, relief, workQueue);
    uniforms_ = updateResult.uniforms;
    lastUpdatedTexelCount_ = updateResult.updatedTexelCount;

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
                for (auto& ring : rings_) {
                    ring.initialized = false;
                }
                hasBakedLighting_ = false;
                hasPendingGpuUpdate_ = false;
                return false;
            }
            bakeRequired = true;
        }
    }

    const glm::vec4 sanitizedAtmosphericShellParameters{
        std::isfinite(atmosphericShellParameters.x) ? std::max(0.0f, atmosphericShellParameters.x) : 0.0f,
        std::isfinite(atmosphericShellParameters.y) ? std::max(1.0f, atmosphericShellParameters.y) : 8400.0f,
        std::isfinite(atmosphericShellParameters.z) ? std::max(0.0f, atmosphericShellParameters.z) : 0.00465f,
        0.0f,
    };
    const bool atmosphereChanged =
        localSunDirectionAndIrradiance.w > 1.0e-5f &&
        atmosphericTransmittanceStateChanged(lastBakedAtmosphericShellParameters_, lastBakedAtmosphericOptics_,
                                             sanitizedAtmosphericShellParameters, atmosphericOptics);
    const bool lightingChanged =
        !hasBakedLighting_ ||
        celestialVectorChanged(lastBakedSunDirectionAndIrradiance_, localSunDirectionAndIrradiance) ||
        celestialVectorChanged(lastBakedMoonDirectionAndIrradiance_, localMoonDirectionAndIrradiance) ||
        atmosphereChanged;
    if (lightingChanged) {
        bakeRequired = true;
        highestDirtyRing = surfaceClipmapRingCount - 1U;
    }

    if (bakeRequired) {
        const SurfaceClipmapBakeResources bakeResources{
            outgoingRadiancePipeline_, indirectLightingPipeline_,  heightEmissionTexture_,    albedoTexture_,
            heightRadianceTexture_,    indirectIrradianceTexture_, lightingDirectionTexture_, sampler_};
        if (!dispatchSurfaceClipmapUnifiedBake(commands, bakeResources, rings_, uniforms_, highestDirtyRing,
                                               radiusMeters, localSunDirectionAndIrradiance,
                                               localMoonDirectionAndIrradiance, sanitizedAtmosphericShellParameters,
                                               atmosphericOptics)) {
            for (auto& ring : rings_) {
                ring.initialized = false;
            }
            hasBakedLighting_ = false;
            hasPendingGpuUpdate_ = false;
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
