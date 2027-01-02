#include "surface-clipmap/fn/SurfaceClipmapGpuResources.hpp"

#include "surface-clipmap/constant/SurfaceClipmapSettings.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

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

void releaseTextureHandle(SDL_GPUDevice* device, SDL_GPUTexture*& texture) noexcept {
    if (texture != nullptr) {
        SDL_ReleaseGPUTexture(device, texture);
        texture = nullptr;
    }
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
        std::abs(previousShellParameters.y - currentShellParameters.y) > 5.0f ||
        std::abs(previousShellParameters.w - currentShellParameters.w) > celestialLightingChangeThreshold) {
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
           vectorChanged(previousOptics.stratosphericOzoneAndUpperAtmosphere,
                         currentOptics.stratosphericOzoneAndUpperAtmosphere) ||
           std::abs(previousOptics.lowerBoundaryThermalRadianceAndFogExtinction.w -
                    currentOptics.lowerBoundaryThermalRadianceAndFogExtinction.w) > 1.0e-6f ||
           std::abs(previousOptics.groundFogAlbedoAndScaleHeightMeters.w -
                    currentOptics.groundFogAlbedoAndScaleHeightMeters.w) > 5.0f;
}

} // namespace

bool createSurfaceClipmapBakeResources(const device::GraphicsDevice& graphicsDevice,
                                       SurfaceClipmapBakeResources& resourcesOut) noexcept {
    resourcesOut = {};
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    if (gpuDevice == nullptr) {
        return false;
    }

    resourcesOut.terrainBakePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/planet-surface/BakeSurfaceClipmapTerrain.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 2U,
        .uniformBufferCount = 2U,
        .threadCountX = surfaceClipmapBakeThreadGroupSize,
        .threadCountY = surfaceClipmapBakeThreadGroupSize,
        .threadCountZ = 1U,
    });
    resourcesOut.outgoingRadiancePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/planet-surface/BakeClipmapOutgoingRadiance.comp",
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = surfaceClipmapBakeThreadGroupSize,
        .threadCountY = surfaceClipmapBakeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 2U,
    });
    resourcesOut.indirectLightingPipeline = graphicsDevice.acquireCachedComputePipeline({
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
    resourcesOut.heightEmissionTexture =
        createClipmapTextureArray(gpuDevice, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, bakedUsage);
    resourcesOut.albedoTexture = createClipmapTextureArray(gpuDevice, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM, bakedUsage);
    resourcesOut.heightRadianceTexture =
        createClipmapTextureArray(gpuDevice, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, bakedUsage);
    resourcesOut.indirectIrradianceTexture =
        createClipmapTextureArray(gpuDevice, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, bakedUsage);
    resourcesOut.lightingDirectionTexture =
        createClipmapTextureArray(gpuDevice, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, bakedUsage);

    SDL_GPUSamplerCreateInfo samplerInformation{};
    samplerInformation.min_filter = SDL_GPU_FILTER_LINEAR;
    samplerInformation.mag_filter = SDL_GPU_FILTER_LINEAR;
    samplerInformation.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
    samplerInformation.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
    samplerInformation.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
    samplerInformation.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    resourcesOut.sampler = SDL_CreateGPUSampler(gpuDevice, &samplerInformation);

    if (resourcesOut.terrainBakePipeline == nullptr || resourcesOut.outgoingRadiancePipeline == nullptr ||
        resourcesOut.indirectLightingPipeline == nullptr || resourcesOut.heightEmissionTexture == nullptr ||
        resourcesOut.albedoTexture == nullptr || resourcesOut.heightRadianceTexture == nullptr ||
        resourcesOut.indirectIrradianceTexture == nullptr || resourcesOut.lightingDirectionTexture == nullptr ||
        resourcesOut.sampler == nullptr) {
        releaseSurfaceClipmapBakeResources(gpuDevice, resourcesOut);
        return false;
    }
    return true;
}

void releaseSurfaceClipmapBakeResources(SDL_GPUDevice* device, SurfaceClipmapBakeResources& resources) noexcept {
    if (device != nullptr) {
        if (resources.sampler != nullptr) {
            SDL_ReleaseGPUSampler(device, resources.sampler);
        }
        releaseTextureHandle(device, resources.lightingDirectionTexture);
        releaseTextureHandle(device, resources.indirectIrradianceTexture);
        releaseTextureHandle(device, resources.heightRadianceTexture);
        releaseTextureHandle(device, resources.albedoTexture);
        releaseTextureHandle(device, resources.heightEmissionTexture);
    }
    resources = {};
}

glm::vec4 sanitizeSurfaceClipmapAtmosphericShellParameters(const glm::vec4& atmosphericShellParameters) noexcept {
    return glm::vec4{
        std::isfinite(atmosphericShellParameters.x) ? std::max(0.0f, atmosphericShellParameters.x) : 0.0f,
        std::isfinite(atmosphericShellParameters.y) ? std::max(1.0f, atmosphericShellParameters.y) : 8400.0f,
        std::isfinite(atmosphericShellParameters.z) ? std::max(0.0f, atmosphericShellParameters.z) : 0.00465f,
        std::isfinite(atmosphericShellParameters.w) ? std::clamp(atmosphericShellParameters.w, 0.0f, 1.0f) : 0.0f,
    };
}

bool didSurfaceClipmapLightingStateChange(bool hasBakedLighting, const glm::vec4& previousSunDirectionAndIrradiance,
                                          const glm::vec4& previousMoonDirectionAndIrradiance,
                                          const glm::vec4& previousAtmosphericShellParameters,
                                          const AtmosphericOpticalUniforms& previousAtmosphericOptics,
                                          const glm::vec4& currentSunDirectionAndIrradiance,
                                          const glm::vec4& currentMoonDirectionAndIrradiance,
                                          const glm::vec4& currentAtmosphericShellParameters,
                                          const AtmosphericOpticalUniforms& currentAtmosphericOptics) noexcept {
    const bool celestialLightActive =
        currentSunDirectionAndIrradiance.w > 1.0e-5f || currentMoonDirectionAndIrradiance.w > 1.0e-5f;
    const bool atmosphereChanged =
        celestialLightActive &&
        atmosphericTransmittanceStateChanged(previousAtmosphericShellParameters, previousAtmosphericOptics,
                                             currentAtmosphericShellParameters, currentAtmosphericOptics);
    return !hasBakedLighting ||
           celestialVectorChanged(previousSunDirectionAndIrradiance, currentSunDirectionAndIrradiance) ||
           celestialVectorChanged(previousMoonDirectionAndIrradiance, currentMoonDirectionAndIrradiance) ||
           atmosphereChanged;
}

} // namespace derivean::render::world
