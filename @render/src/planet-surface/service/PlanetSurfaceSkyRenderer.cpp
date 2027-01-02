// Cohesive RAII atmospheric sky and multi-layer volumetric cloud renderer (702 lines): owns compute raymarch +
// 2x2 Bayer temporal reprojection pipelines, lazy RGBA16F ping-pong history and subgrid scratch targets,
// RenderGraph transient copy synchronization, rollback-safe frame submission, and space-sky + aurora compositing.
// References: Bayer (1973); Schneider (2017, 2023 Nubis); Salvi (2016) (docs/credits.md).
#include "planet-surface/service/PlanetSurfaceSkyRenderer.hpp"

#include "device/fn/GpuCommandCounters.hpp"
#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"
#include "planet-surface/fn/ComputeSkyHorizonScissor.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "terrain-bounce/schema/TerrainBounceUniforms.hpp"
#include "terrain-bounce/service/TerrainBounceRadianceMap.hpp"
#include "volumetric-clouds/constant/VolumetricCloudSystemConstants.hpp"
#include "volumetric-clouds/schema/VolumetricCloudAdvectionUniforms.hpp"
#include "volumetric-clouds/schema/VolumetricCloudTemporalUniforms.hpp"
#include "volumetric-clouds/service/VolumetricCloudAdvectionGrid.hpp"
#include "volumetric-shadows/constant/VolumetricShadowMapConstants.hpp"
#include "volumetric-shadows/service/VolumetricShadowMapRenderer.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {
namespace {

constexpr std::uint32_t fallbackSkyLayerHeightPixels = 360U;
constexpr std::uint32_t minimumFallbackSkyLayerWidthPixels = 256U;
constexpr std::uint32_t maximumFallbackSkyLayerWidthPixels = 1024U;

// Dispersed-dot 2x2 Bayer visiting order: visits all 4 sub-pixels in 4 frames (66 ms at 60 FPS) with zero scanline
// clustering, eliminating coarse 4x4 checkerboard breakup during camera motion and live cloud advection.
constexpr std::array<std::pair<std::uint32_t, std::uint32_t>, 4U> bayerTwoByTwoOffsets{{
    {0U, 0U},
    {1U, 1U},
    {0U, 1U},
    {1U, 0U},
}};

constexpr float volumetricCloudWindDriftSpeedMetersPerSecond = 14.0f;

[[nodiscard]] std::uint32_t resolveFallbackSkyLayerWidthPixels(const PlanetSurfaceSkyUniforms& skyUniforms,
                                                               std::uint32_t fallbackHeightPixels) noexcept {
    const float rightVectorLength = glm::length(glm::vec3(skyUniforms.worldRight));
    const float upVectorLength = glm::length(glm::vec3(skyUniforms.worldUp));
    const float aspectRatio =
        (std::isfinite(rightVectorLength) && std::isfinite(upVectorLength) && upVectorLength > 1.0e-6f)
            ? (rightVectorLength / upVectorLength)
            : (16.0f / 9.0f);
    const float clampedAspectRatio = std::isfinite(aspectRatio) ? std::clamp(aspectRatio, 0.25f, 4.0f) : (16.0f / 9.0f);
    const long roundedWidthPixels =
        std::lround(static_cast<double>(fallbackHeightPixels) * static_cast<double>(clampedAspectRatio));
    return static_cast<std::uint32_t>(std::clamp(roundedWidthPixels,
                                                 static_cast<long>(minimumFallbackSkyLayerWidthPixels),
                                                 static_cast<long>(maximumFallbackSkyLayerWidthPixels)));
}

[[nodiscard]] SDL_GPUTexture* createSkyComputeTexture2d(SDL_GPUDevice* device, std::uint32_t widthPixels,
                                                        std::uint32_t heightPixels) noexcept {
    const SDL_GPUTextureCreateInfo textureDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = filmicPostProcess::hdrSceneTextureFormat,
        .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(device, &textureDescription);
}

void releaseSkyTextureIfValid(SDL_GPUDevice* device, SDL_GPUTexture*& texture) noexcept {
    if (device != nullptr && texture != nullptr) {
        SDL_ReleaseGPUTexture(device, texture);
    }
    texture = nullptr;
}

[[nodiscard]] std::uint64_t hashSkyOpticsState(const PlanetSurfaceSkyUniforms& skyUniforms) noexcept {
    std::uint64_t hash = 14695981039346656037ULL;
    const auto mixFloat = [&](float value) noexcept {
        const float normalized = (value == 0.0f) ? 0.0f : value;
        hash ^= static_cast<std::uint64_t>(std::bit_cast<std::uint32_t>(normalized));
        hash *= 1099511628211ULL;
    };
    const auto mixVectorFour = [&](const glm::vec4& vectorValue) noexcept {
        mixFloat(vectorValue.x);
        mixFloat(vectorValue.y);
        mixFloat(vectorValue.z);
        mixFloat(vectorValue.w);
    };
    mixVectorFour(skyUniforms.atmosphericShellParameters);
    const AtmosphericOpticalUniforms& optics = skyUniforms.atmosphericOptics;
    mixVectorFour(optics.rayleighOpticalDepthAndMieAsymmetry);
    mixVectorFour(optics.mieOpticalDepthAndMultiScatterWeight);
    mixVectorFour(optics.absorptionOpticalDepthAndSkyIrradianceBoost);
    mixVectorFour(optics.multiScatterTintAndSurfaceSunTransmittance);
    mixVectorFour(optics.lowerBoundaryThermalRadianceAndFogExtinction);
    mixVectorFour(optics.groundFogAlbedoAndScaleHeightMeters);
    mixVectorFour(optics.cloudDeckAltitudeCoverageAndExtinction);
    mixVectorFour(optics.cloudAlbedoAndPhaseAsymmetry);
    mixVectorFour(optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry);
    mixVectorFour(optics.lowerBoundaryThermalSpectralShort);
    mixVectorFour(optics.lowerBoundaryThermalSpectralLong);
    mixVectorFour(optics.stratosphericOzoneAndUpperAtmosphere);
    return hash;
}

[[nodiscard]] bool shouldInvalidateTemporalHistory(const PlanetSurfaceSkyUniforms& skyUniforms,
                                                   std::uint64_t currentOpticsHash, bool hasCommittedHistory,
                                                   std::uint64_t committedOpticsHash, const glm::vec4& committedLook,
                                                   const glm::vec4& committedRight, const glm::vec4& committedUp,
                                                   const glm::vec4& committedObserver, const glm::vec4& committedSun,
                                                   const glm::vec4& committedMoon, bool committedEclipseEnabled,
                                                   float committedUmbraWeight) noexcept {
    if (!hasCommittedHistory || currentOpticsHash != committedOpticsHash) {
        return true;
    }
    const bool eclipseEnabled = skyUniforms.layout.solarDiscAndEclipseModes.w > 0.5f;
    if (eclipseEnabled != committedEclipseEnabled) {
        return true;
    }
    const float currentUmbraWeight = skyUniforms.worldUp.w;
    if (std::abs(currentUmbraWeight - committedUmbraWeight) > 0.025f) {
        return true;
    }
    const glm::vec3 currentSunDirection = glm::vec3(skyUniforms.layout.sunDirectionAndIrradianceScale);
    const glm::vec3 previousSunDirection = glm::vec3(committedSun);
    if (glm::dot(currentSunDirection, previousSunDirection) < 0.9994f ||
        std::abs(skyUniforms.layout.sunDirectionAndIrradianceScale.w - committedSun.w) > 0.05f) {
        return true;
    }
    const float currentLunarIrradiance = skyUniforms.worldRight.w;
    if (std::abs(currentLunarIrradiance - committedMoon.w) > 0.01f) {
        return true;
    }
    if (currentLunarIrradiance > 1.0e-4f) {
        const glm::vec3 currentMoonDirection = glm::vec3(skyUniforms.layout.moonDirectionAndAngularRadius);
        const glm::vec3 previousMoonDirection = glm::vec3(committedMoon);
        if (glm::dot(currentMoonDirection, previousMoonDirection) < 0.999f) {
            return true;
        }
    }
    const glm::vec3 observerDelta = glm::vec3(skyUniforms.observerPositionMeters) - glm::vec3(committedObserver);
    if (glm::dot(observerDelta, observerDelta) > 350.0f * 350.0f) {
        return true;
    }
    const float currentLookLength = glm::length(glm::vec3(skyUniforms.worldLookAndExposure));
    const float previousLookLength = glm::length(glm::vec3(committedLook));
    if (currentLookLength <= 1.0e-5f || previousLookLength <= 1.0e-5f) {
        return true;
    }
    const float lookDot = glm::dot(glm::vec3(skyUniforms.worldLookAndExposure) / currentLookLength,
                                   glm::vec3(committedLook) / previousLookLength);
    if (lookDot < 0.94f) {
        return true;
    }
    if (std::abs(glm::length(glm::vec3(skyUniforms.worldRight)) - glm::length(glm::vec3(committedRight))) > 0.02f ||
        std::abs(glm::length(glm::vec3(skyUniforms.worldUp)) - glm::length(glm::vec3(committedUp))) > 0.02f) {
        return true;
    }
    return false;
}

} // namespace

PlanetSurfaceSkyRenderer::~PlanetSurfaceSkyRenderer() {
    release();
}

bool PlanetSurfaceSkyRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    graphicsDevice_ = &graphicsDevice;
    device_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    if (device_ == nullptr || linearClampSampler_ == nullptr) {
        release();
        return false;
    }
    cachedFallbackColorFormat_ = graphicsDevice.swapchainFormat();
    hdrAtmosphericSkyPipeline_ = acquirePlanetSurfacePipeline(graphicsDevice, PlanetSurfacePipelineKind::AtmosphericSky,
                                                              filmicPostProcess::hdrSceneTextureFormat);
    sdrAtmosphericSkyPipeline_ = acquirePlanetSurfacePipeline(graphicsDevice, PlanetSurfacePipelineKind::AtmosphericSky,
                                                              cachedFallbackColorFormat_);
    hdrVacuumSkyPipeline_ = acquirePlanetSurfacePipeline(graphicsDevice, PlanetSurfacePipelineKind::VacuumSky,
                                                         filmicPostProcess::hdrSceneTextureFormat);
    sdrVacuumSkyPipeline_ =
        acquirePlanetSurfacePipeline(graphicsDevice, PlanetSurfacePipelineKind::VacuumSky, cachedFallbackColorFormat_);
    raymarchSkyAndCloudsPipeline_ = graphicsDevice.acquireCachedComputePipeline(
        volumetricClouds::raymarchSkyAndVolumetricCloudsPipelineSpecification);
    resolveSkyTemporalPipeline_ = graphicsDevice.acquireCachedComputePipeline(
        volumetricClouds::resolveSkyAndVolumetricCloudsTemporalPipelineSpecification);
    if (hdrAtmosphericSkyPipeline_ == nullptr || sdrAtmosphericSkyPipeline_ == nullptr ||
        hdrVacuumSkyPipeline_ == nullptr || sdrVacuumSkyPipeline_ == nullptr ||
        raymarchSkyAndCloudsPipeline_ == nullptr || resolveSkyTemporalPipeline_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void PlanetSurfaceSkyRenderer::resetTemporalHistory() noexcept {
    hasCommittedTemporalHistory_ = false;
    committedFrameIndex_ = 0U;
    committedHistoryReadIndex_ = 0U;
    committedCloudWindDriftSeconds_ = 0.0f;
    committedAdvectionElapsedSeconds_ = 0.0f;
    committedWasClipmapPending_ = false;
    committedTerrainBounceFallback_ = {0.0f, 0.0f, 0.0f, 0.0f};
    hasPendingFrame_ = false;
    lastFrameUsedTemporalReprojection_ = false;
}

void PlanetSurfaceSkyRenderer::releaseAtmosphereTextures() noexcept {
    for (SDL_GPUTexture*& texture : inscatterHistoryTextures_) {
        releaseSkyTextureIfValid(device_, texture);
    }
    for (SDL_GPUTexture*& texture : opticalDepthHistoryTextures_) {
        releaseSkyTextureIfValid(device_, texture);
    }
    releaseSkyTextureIfValid(device_, quarterInscatterTexture_);
    releaseSkyTextureIfValid(device_, quarterOpticalDepthTexture_);
    releaseSkyTextureIfValid(device_, fallbackTerrainBounceTexture_);
    releaseSkyTextureIfValid(device_, fallbackAdvectionDensityTexture_);
    if (device_ != nullptr && fallbackBeerShadowBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(device_, fallbackBeerShadowBuffer_);
    }
    fallbackBeerShadowBuffer_ = nullptr;
    fallbackResourcesUploaded_ = false;
    pendingFallbackResourcesUpload_ = false;
    activeCompositeInscatterTexture_ = nullptr;
    activeCompositeOpticalDepthTexture_ = nullptr;
    committedCompositeInscatterTexture_ = nullptr;
    committedCompositeOpticalDepthTexture_ = nullptr;
    committedLastFrameUsedTemporalReprojection_ = false;
    layerWidthPixels_ = layerHeightPixels_ = quarterWidthPixels_ = quarterHeightPixels_ = 0U;
    resetTemporalHistory();
}

void PlanetSurfaceSkyRenderer::release() noexcept {
    releaseAtmosphereTextures();
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    cachedFallbackColorFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    linearClampSampler_ = nullptr;
    hdrAtmosphericSkyPipeline_ = sdrAtmosphericSkyPipeline_ = hdrVacuumSkyPipeline_ = sdrVacuumSkyPipeline_ = nullptr;
    raymarchSkyAndCloudsPipeline_ = resolveSkyTemporalPipeline_ = nullptr;
}

void PlanetSurfaceSkyRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (pendingFallbackResourcesUpload_) {
        if (wasSubmitted) {
            fallbackResourcesUploaded_ = true;
        }
        pendingFallbackResourcesUpload_ = false;
    }
    if (!hasPendingFrame_) {
        return;
    }
    if (wasSubmitted) {
        committedHistoryReadIndex_ = pendingHistoryReadIndex_;
        committedFrameIndex_ = pendingFrameIndex_;
        hasCommittedTemporalHistory_ = pendingTemporalHistoryValid_;
        committedOpticsStateHash_ = pendingOpticsStateHash_;
        committedWorldLook_ = pendingWorldLook_;
        committedWorldRight_ = pendingWorldRight_;
        committedWorldUp_ = pendingWorldUp_;
        committedObserverPositionMeters_ = pendingObserverPositionMeters_;
        committedSunDirectionAndIrradiance_ = pendingSunDirectionAndIrradiance_;
        committedMoonDirectionAndIrradiance_ = pendingMoonDirectionAndIrradiance_;
        committedEclipseEnabled_ = pendingEclipseEnabled_;
        committedLunarUmbraWeight_ = pendingLunarUmbraWeight_;
        committedCloudWindDriftSeconds_ = pendingCloudWindDriftSeconds_;
        committedAdvectionElapsedSeconds_ = pendingAdvectionElapsedSeconds_;
        committedWasClipmapPending_ = pendingWasClipmapPending_;
        committedTerrainBounceFallback_ = pendingTerrainBounceFallback_;
        committedCompositeInscatterTexture_ = activeCompositeInscatterTexture_;
        committedCompositeOpticalDepthTexture_ = activeCompositeOpticalDepthTexture_;
        committedLastFrameUsedTemporalReprojection_ = lastFrameUsedTemporalReprojection_;
    } else {
        activeCompositeInscatterTexture_ = committedCompositeInscatterTexture_;
        activeCompositeOpticalDepthTexture_ = committedCompositeOpticalDepthTexture_;
        lastFrameUsedTemporalReprojection_ = committedLastFrameUsedTemporalReprojection_;
    }
    hasPendingFrame_ = false;
}

bool PlanetSurfaceSkyRenderer::ensureAtmosphereTextures(std::uint32_t widthPixels,
                                                        std::uint32_t heightPixels) noexcept {
    if (device_ == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return false;
    }
    if (inscatterHistoryTextures_[0U] != nullptr && layerWidthPixels_ == widthPixels &&
        layerHeightPixels_ == heightPixels) {
        return true;
    }
    releaseAtmosphereTextures();
    const std::uint32_t quarterWidth =
        std::max(1U, (widthPixels + volumetricClouds::volumetricCloudTemporalBlockSizePixels - 1U) /
                         volumetricClouds::volumetricCloudTemporalBlockSizePixels);
    const std::uint32_t quarterHeight =
        std::max(1U, (heightPixels + volumetricClouds::volumetricCloudTemporalBlockSizePixels - 1U) /
                         volumetricClouds::volumetricCloudTemporalBlockSizePixels);
    for (std::uint32_t slotIndex = 0U; slotIndex < 2U; ++slotIndex) {
        inscatterHistoryTextures_[slotIndex] = createSkyComputeTexture2d(device_, widthPixels, heightPixels);
        opticalDepthHistoryTextures_[slotIndex] = createSkyComputeTexture2d(device_, widthPixels, heightPixels);
        if (inscatterHistoryTextures_[slotIndex] == nullptr || opticalDepthHistoryTextures_[slotIndex] == nullptr) {
            releaseAtmosphereTextures();
            return false;
        }
    }
    quarterInscatterTexture_ = createSkyComputeTexture2d(device_, quarterWidth, quarterHeight);
    quarterOpticalDepthTexture_ = createSkyComputeTexture2d(device_, quarterWidth, quarterHeight);
    if (quarterInscatterTexture_ == nullptr || quarterOpticalDepthTexture_ == nullptr) {
        releaseAtmosphereTextures();
        return false;
    }
    layerWidthPixels_ = widthPixels;
    layerHeightPixels_ = heightPixels;
    quarterWidthPixels_ = quarterWidth;
    quarterHeightPixels_ = quarterHeight;
    return true;
}

bool PlanetSurfaceSkyRenderer::ensureFallbackResources(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if ((fallbackResourcesUploaded_ || pendingFallbackResourcesUpload_) && fallbackTerrainBounceTexture_ != nullptr &&
        fallbackAdvectionDensityTexture_ != nullptr && fallbackBeerShadowBuffer_ != nullptr) {
        return true;
    }
    if (device_ == nullptr || commandBuffer == nullptr) {
        return false;
    }
    if (fallbackTerrainBounceTexture_ == nullptr) {
        const SDL_GPUTextureCreateInfo bounceDescription{
            .type = SDL_GPU_TEXTURETYPE_2D,
            .format = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
            .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER,
            .width = 1U,
            .height = 1U,
            .layer_count_or_depth = 1U,
            .num_levels = 1U,
            .sample_count = SDL_GPU_SAMPLECOUNT_1,
            .props = 0U,
        };
        fallbackTerrainBounceTexture_ = SDL_CreateGPUTexture(device_, &bounceDescription);
    }
    if (fallbackAdvectionDensityTexture_ == nullptr) {
        const SDL_GPUTextureCreateInfo advectionDescription{
            .type = SDL_GPU_TEXTURETYPE_3D,
            .format = volumetricClouds::volumetricCloudDensityGridFormat,
            .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER,
            .width = 1U,
            .height = 1U,
            .layer_count_or_depth = 1U,
            .num_levels = 1U,
            .sample_count = SDL_GPU_SAMPLECOUNT_1,
            .props = 0U,
        };
        fallbackAdvectionDensityTexture_ = SDL_CreateGPUTexture(device_, &advectionDescription);
    }
    if (fallbackBeerShadowBuffer_ == nullptr) {
        const SDL_GPUBufferCreateInfo shadowBufferDescription{
            .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
            .size = volumetricShadows::volumetricBeerShadowFallbackBufferByteSize,
            .props = 0U,
        };
        fallbackBeerShadowBuffer_ = SDL_CreateGPUBuffer(device_, &shadowBufferDescription);
    }
    if (fallbackTerrainBounceTexture_ == nullptr || fallbackAdvectionDensityTexture_ == nullptr ||
        fallbackBeerShadowBuffer_ == nullptr) {
        return false;
    }
    if (!device::uploadZeroedFallbackStorageBuffer(device_, commandBuffer, fallbackBeerShadowBuffer_,
                                                   volumetricShadows::volumetricBeerShadowFallbackBufferByteSize)) {
        return false;
    }
    const SDL_GPUTransferBufferCreateInfo textureTransferInformation{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = 16U,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(device_, &textureTransferInformation);
    if (transferBuffer == nullptr) {
        return false;
    }
    void* mapped = SDL_MapGPUTransferBuffer(device_, transferBuffer, false);
    if (mapped == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device_, transferBuffer);
        return false;
    }
    std::memset(mapped, 0, 16U);
    SDL_UnmapGPUTransferBuffer(device_, transferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device_, transferBuffer);
        return false;
    }
    const SDL_GPUTextureTransferInfo textureSource{
        .transfer_buffer = transferBuffer, .offset = 0U, .pixels_per_row = 1U, .rows_per_layer = 1U};
    const SDL_GPUTextureRegion bounceDestination{.texture = fallbackTerrainBounceTexture_,
                                                 .mip_level = 0U,
                                                 .layer = 0U,
                                                 .x = 0U,
                                                 .y = 0U,
                                                 .z = 0U,
                                                 .w = 1U,
                                                 .h = 1U,
                                                 .d = 1U};
    SDL_UploadToGPUTexture(copyPass, &textureSource, &bounceDestination, false);
    const SDL_GPUTextureRegion advectionDestination{.texture = fallbackAdvectionDensityTexture_,
                                                    .mip_level = 0U,
                                                    .layer = 0U,
                                                    .x = 0U,
                                                    .y = 0U,
                                                    .z = 0U,
                                                    .w = 1U,
                                                    .h = 1U,
                                                    .d = 1U};
    SDL_UploadToGPUTexture(copyPass, &textureSource, &advectionDestination, false);
    SDL_EndGPUCopyPass(copyPass);
    SDL_ReleaseGPUTransferBuffer(device_, transferBuffer);
    pendingFallbackResourcesUpload_ = true;
    return true;
}

bool PlanetSurfaceSkyRenderer::prepareAtmosphereLayer(const PlanetSurfaceSkyAtmosphereInputs& inputs) {
    if (inputs.skyUniforms == nullptr || inputs.skyUniforms->atmosphericShellParameters.x <= 0.0f) {
        return true;
    }
    const PlanetSurfaceSkyUniforms& skyUniforms = *inputs.skyUniforms;
    if (device_ == nullptr || inputs.commandBuffer == nullptr || inputs.volumetricCloudNoise == nullptr ||
        raymarchSkyAndCloudsPipeline_ == nullptr || resolveSkyTemporalPipeline_ == nullptr) {
        return false;
    }

    std::uint32_t targetWidth = inputs.viewportWidthPixels;
    std::uint32_t targetHeight = inputs.viewportHeightPixels;
    if (targetWidth == 0U || targetHeight == 0U) {
        targetHeight = fallbackSkyLayerHeightPixels;
        targetWidth = resolveFallbackSkyLayerWidthPixels(skyUniforms, targetHeight);
    } else {
        const auto [resolvedWidth, resolvedHeight] = resolveSkyAtmosphereLayerDimensions(targetWidth, targetHeight);
        targetWidth = resolvedWidth;
        targetHeight = resolvedHeight;
    }
    if (!ensureAtmosphereTextures(targetWidth, targetHeight) || !ensureFallbackResources(inputs.commandBuffer)) {
        return false;
    }

    const terrainBounce::TerrainBounceSamplingUniforms bounceUniforms =
        (inputs.terrainBounceRadianceMap != nullptr && inputs.terrainBounceRadianceMap->isActiveForCurrentFrame())
            ? inputs.terrainBounceRadianceMap->samplingUniforms()
            : terrainBounce::TerrainBounceSamplingUniforms{};
    SDL_GPUTexture* const bounceTexture =
        (inputs.terrainBounceRadianceMap != nullptr && inputs.terrainBounceRadianceMap->radianceTexture() != nullptr)
            ? inputs.terrainBounceRadianceMap->radianceTexture()
            : fallbackTerrainBounceTexture_;

    const volumetricClouds::VolumetricCloudAdvectionSamplingUniforms advectionUniforms =
        (inputs.volumetricCloudAdvectionGrid != nullptr &&
         inputs.volumetricCloudAdvectionGrid->isActiveForCurrentFrame())
            ? inputs.volumetricCloudAdvectionGrid->samplingUniforms()
            : volumetricClouds::VolumetricCloudAdvectionSamplingUniforms{};
    SDL_GPUTexture* const advectionTexture = (inputs.volumetricCloudAdvectionGrid != nullptr &&
                                              inputs.volumetricCloudAdvectionGrid->currentDensityVolume() != nullptr)
                                                 ? inputs.volumetricCloudAdvectionGrid->currentDensityVolume()
                                                 : fallbackAdvectionDensityTexture_;

    const float currentCloudWindDriftSeconds =
        (std::isfinite(inputs.cloudWindDriftSeconds) && inputs.cloudWindDriftSeconds > 0.0f)
            ? inputs.cloudWindDriftSeconds
            : 0.0f;
    const float currentAdvectionElapsedSeconds = advectionUniforms.chartSouthWorldAndElapsedSeconds.w;
    const glm::vec4 currentTerrainBounceFallback = bounceUniforms.fallbackBounceRadianceAndCloudBaseMeters;
    const bool clipmapJustSettled = committedWasClipmapPending_ && !inputs.hasPendingTerrainOrClipmapUpdate;
    const float terrainBounceDelta =
        glm::length(glm::vec3(currentTerrainBounceFallback) - glm::vec3(committedTerrainBounceFallback_));
    const float windDriftDeltaSeconds =
        hasCommittedTemporalHistory_ ? std::abs(currentCloudWindDriftSeconds - committedCloudWindDriftSeconds_) : 0.0f;
    const bool windDriftChanged = windDriftDeltaSeconds > 1.0e-4f;
    const bool windDriftJumped = windDriftDeltaSeconds > 60.0f;
    const bool advectionChanged = hasCommittedTemporalHistory_ && std::abs(currentAdvectionElapsedSeconds -
                                                                           committedAdvectionElapsedSeconds_) > 1.0e-4f;
    const bool significantBounceShift = hasCommittedTemporalHistory_ && terrainBounceDelta > 0.08f;

    const std::uint64_t currentOpticsHash = hashSkyOpticsState(skyUniforms);
    const bool invalidateHistory =
        !inputs.enableTemporalCloudReprojection || clipmapJustSettled || significantBounceShift || windDriftJumped ||
        shouldInvalidateTemporalHistory(skyUniforms, currentOpticsHash, hasCommittedTemporalHistory_,
                                        committedOpticsStateHash_, committedWorldLook_, committedWorldRight_,
                                        committedWorldUp_, committedObserverPositionMeters_,
                                        committedSunDirectionAndIrradiance_, committedMoonDirectionAndIrradiance_,
                                        committedEclipseEnabled_, committedLunarUmbraWeight_);
    const bool fullResolutionBootstrap = invalidateHistory;
    const std::uint32_t activeFrameIndex = fullResolutionBootstrap ? 0U : committedFrameIndex_;
    const std::uint32_t readIndex = committedHistoryReadIndex_;
    const std::uint32_t writeIndex = fullResolutionBootstrap ? 0U : (1U - readIndex);
    const auto [bayerOffsetX, bayerOffsetY] = bayerTwoByTwoOffsets[activeFrameIndex & 3U];

    const std::uint32_t horizonScissorHeight =
        computeSkyAtmosphereHorizonScissorHeightPixels(skyUniforms, targetHeight, inputs.hasOpaquePlanetSurface);
    const float planetRadiusMeters = std::max(skyUniforms.atmosphericShellParameters.z, 1.0f);
    const float deltaWindDriftSeconds =
        fullResolutionBootstrap ? 0.0f : (currentCloudWindDriftSeconds - committedCloudWindDriftSeconds_);
    const float deltaWindDriftAngleRadians =
        (std::abs(deltaWindDriftSeconds) < 3600.0f)
            ? (deltaWindDriftSeconds * (volumetricCloudWindDriftSpeedMetersPerSecond / planetRadiusMeters))
            : 0.0f;
    const bool hasDynamicEvolution = inputs.hasDynamicCloudOrBouncePerturbation ||
                                     inputs.hasPendingTerrainOrClipmapUpdate || windDriftChanged || advectionChanged ||
                                     terrainBounceDelta > 1.0e-3f;
    const float staticPreserveGate = hasDynamicEvolution ? 0.0f : 1.0f;
    const float reprojectionBlendWeight = hasDynamicEvolution ? 0.84f : 0.92f;
    const float enableTemporalStepJitter = hasDynamicEvolution ? 1.0f : 0.0f;

    const volumetricClouds::VolumetricCloudTemporalUniforms temporalUniforms{
        .layerAndQuarterDimensions = {layerWidthPixels_, layerHeightPixels_, quarterWidthPixels_, quarterHeightPixels_},
        .bayerOffsetBootstrapAndFrameIndex = {bayerOffsetX, bayerOffsetY, fullResolutionBootstrap ? 1U : 0U,
                                              activeFrameIndex},
        .scissorHistoryAndBlendParameters = {horizonScissorHeight < layerHeightPixels_
                                                 ? static_cast<float>(horizonScissorHeight)
                                                 : 0.0f,
                                             (!fullResolutionBootstrap && hasCommittedTemporalHistory_) ? 1.0f : 0.0f,
                                             reprojectionBlendWeight, staticPreserveGate},
        .previousWorldLookAndReserved = {committedWorldLook_.x, committedWorldLook_.y, committedWorldLook_.z,
                                         currentCloudWindDriftSeconds},
        .previousWorldRightAndReserved = {committedWorldRight_.x, committedWorldRight_.y, committedWorldRight_.z,
                                          deltaWindDriftAngleRadians},
        .previousWorldUpAndReserved = {committedWorldUp_.x, committedWorldUp_.y, committedWorldUp_.z,
                                       enableTemporalStepJitter},
        .previousObserverPositionMetersAndReserved = committedObserverPositionMeters_,
    };

    SDL_GPUBuffer* const beerShadowBuffer = (inputs.volumetricShadowMapRenderer != nullptr &&
                                             inputs.volumetricShadowMapRenderer->shadowMapStorageBuffer() != nullptr)
                                                ? inputs.volumetricShadowMapRenderer->shadowMapStorageBuffer()
                                                : fallbackBeerShadowBuffer_;

    // Pass 1: Compute Raymarch (full half-res on bootstrap, 1/4 2x2 Bayer subgrid on steady-state frames).
    SDL_GPUTexture* const raymarchInscatterTarget =
        fullResolutionBootstrap ? inscatterHistoryTextures_[writeIndex] : quarterInscatterTexture_;
    SDL_GPUTexture* const raymarchOpticalDepthTarget =
        fullResolutionBootstrap ? opticalDepthHistoryTextures_[writeIndex] : quarterOpticalDepthTexture_;
    const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> raymarchOutputs{{
        {raymarchInscatterTarget, 0U, 0U, true, 0U, 0U, 0U},
        {raymarchOpticalDepthTarget, 0U, 0U, true, 0U, 0U, 0U},
    }};
    SDL_GPUComputePass* raymarchPass = SDL_BeginGPUComputePass(
        inputs.commandBuffer, raymarchOutputs.data(), static_cast<std::uint32_t>(raymarchOutputs.size()), nullptr, 0U);
    if (raymarchPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(raymarchPass, raymarchSkyAndCloudsPipeline_);
    inputs.volumetricCloudNoise->bindCompute(raymarchPass, 0U);
    const std::array<SDL_GPUTextureSamplerBinding, 2U> extraRaymarchSamplers{{
        {bounceTexture, linearClampSampler_},
        {advectionTexture, linearClampSampler_},
    }};
    SDL_BindGPUComputeSamplers(raymarchPass, 2U, extraRaymarchSamplers.data(),
                               static_cast<std::uint32_t>(extraRaymarchSamplers.size()));
    SDL_BindGPUComputeStorageBuffers(raymarchPass, 0U, &beerShadowBuffer, 1U);
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, &skyUniforms, sizeof(skyUniforms));
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 1U, &temporalUniforms, sizeof(temporalUniforms));
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 2U, &bounceUniforms, sizeof(bounceUniforms));
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 3U, &advectionUniforms, sizeof(advectionUniforms));
    const std::uint32_t dispatchWidth = fullResolutionBootstrap ? layerWidthPixels_ : quarterWidthPixels_;
    const std::uint32_t dispatchHeight = fullResolutionBootstrap ? layerHeightPixels_ : quarterHeightPixels_;
    const std::uint32_t groupSize = volumetricClouds::volumetricCloudRaymarchThreadGroupSize;
    SDL_DispatchGPUCompute(raymarchPass, (dispatchWidth + groupSize - 1U) / groupSize,
                           (dispatchHeight + groupSize - 1U) / groupSize, 1U);
    SDL_EndGPUComputePass(raymarchPass);

    // Pass 2: Full-layer temporal parallax reprojection & 3x3 AABB history resolve (skipped on bootstrap frames).
    if (!fullResolutionBootstrap) {
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> resolveOutputs{{
            {inscatterHistoryTextures_[writeIndex], 0U, 0U, true, 0U, 0U, 0U},
            {opticalDepthHistoryTextures_[writeIndex], 0U, 0U, true, 0U, 0U, 0U},
        }};
        SDL_GPUComputePass* resolvePass =
            SDL_BeginGPUComputePass(inputs.commandBuffer, resolveOutputs.data(),
                                    static_cast<std::uint32_t>(resolveOutputs.size()), nullptr, 0U);
        if (resolvePass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(resolvePass, resolveSkyTemporalPipeline_);
        const std::array<SDL_GPUTextureSamplerBinding, 4U> resolveSamplers{{
            {quarterInscatterTexture_, linearClampSampler_},
            {quarterOpticalDepthTexture_, linearClampSampler_},
            {inscatterHistoryTextures_[readIndex], linearClampSampler_},
            {opticalDepthHistoryTextures_[readIndex], linearClampSampler_},
        }};
        SDL_BindGPUComputeSamplers(resolvePass, 0U, resolveSamplers.data(),
                                   static_cast<std::uint32_t>(resolveSamplers.size()));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, &skyUniforms, sizeof(skyUniforms));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 1U, &temporalUniforms, sizeof(temporalUniforms));
        SDL_DispatchGPUCompute(resolvePass, (layerWidthPixels_ + groupSize - 1U) / groupSize,
                               (layerHeightPixels_ + groupSize - 1U) / groupSize, 1U);
        SDL_EndGPUComputePass(resolvePass);
    }

    // Preserve RenderGraph transient SkyAtmosphereInscatter aliasing contract when supplied by caller.
    if (inputs.externalInscatterTexture != nullptr) {
        SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(inputs.commandBuffer);
        if (copyPass == nullptr) {
            return false;
        }
        const SDL_GPUTextureLocation sourceLocation{
            .texture = inscatterHistoryTextures_[writeIndex], .mip_level = 0U, .layer = 0U, .x = 0U, .y = 0U, .z = 0U};
        const SDL_GPUTextureLocation destinationLocation{
            .texture = inputs.externalInscatterTexture, .mip_level = 0U, .layer = 0U, .x = 0U, .y = 0U, .z = 0U};
        SDL_CopyGPUTextureToTexture(copyPass, &sourceLocation, &destinationLocation, layerWidthPixels_,
                                    layerHeightPixels_, 1U, false);
        SDL_EndGPUCopyPass(copyPass);
        activeCompositeInscatterTexture_ = inputs.externalInscatterTexture;
    } else {
        activeCompositeInscatterTexture_ = inscatterHistoryTextures_[writeIndex];
    }
    activeCompositeOpticalDepthTexture_ = opticalDepthHistoryTextures_[writeIndex];

    lastFrameUsedTemporalReprojection_ = !fullResolutionBootstrap;
    pendingHistoryReadIndex_ = writeIndex;
    pendingFrameIndex_ = activeFrameIndex + 1U;
    pendingTemporalHistoryValid_ = inputs.enableTemporalCloudReprojection;
    pendingOpticsStateHash_ = currentOpticsHash;
    pendingWorldLook_ = skyUniforms.worldLookAndExposure;
    pendingWorldRight_ = skyUniforms.worldRight;
    pendingWorldUp_ = skyUniforms.worldUp;
    pendingObserverPositionMeters_ = skyUniforms.observerPositionMeters;
    pendingSunDirectionAndIrradiance_ = skyUniforms.layout.sunDirectionAndIrradianceScale;
    pendingMoonDirectionAndIrradiance_ = {glm::vec3(skyUniforms.layout.moonDirectionAndAngularRadius),
                                          skyUniforms.worldRight.w};
    pendingEclipseEnabled_ = skyUniforms.layout.solarDiscAndEclipseModes.w > 0.5f;
    pendingLunarUmbraWeight_ = skyUniforms.worldUp.w;
    pendingCloudWindDriftSeconds_ = currentCloudWindDriftSeconds;
    pendingAdvectionElapsedSeconds_ = currentAdvectionElapsedSeconds;
    pendingWasClipmapPending_ = inputs.hasPendingTerrainOrClipmapUpdate;
    pendingTerrainBounceFallback_ = currentTerrainBounceFallback;
    hasPendingFrame_ = true;
    return true;
}

void PlanetSurfaceSkyRenderer::drawComposite(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                             const PlanetSurfaceSkyUniforms& skyUniforms,
                                             const SpaceSkyTextures& skyTextures, bool useLinearHdrPipeline,
                                             SDL_GPUTextureFormat destinationColorFormat,
                                             SDL_GPUTexture* auroraAirglowTexture) const noexcept {
    const bool hasAtmosphere = skyUniforms.atmosphericShellParameters.x > 0.0f &&
                               activeCompositeInscatterTexture_ != nullptr &&
                               activeCompositeOpticalDepthTexture_ != nullptr &&
                               (auroraAirglowTexture != nullptr || fallbackTerrainBounceTexture_ != nullptr);
    SDL_GPUGraphicsPipeline* selectedPipeline = nullptr;
    if (useLinearHdrPipeline) {
        selectedPipeline = hasAtmosphere ? hdrAtmosphericSkyPipeline_ : hdrVacuumSkyPipeline_;
    } else {
        const SDL_GPUTextureFormat resolvedColorFormat =
            destinationColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID
                ? destinationColorFormat
                : (graphicsDevice_ != nullptr ? graphicsDevice_->swapchainFormat() : cachedFallbackColorFormat_);
        if (resolvedColorFormat == cachedFallbackColorFormat_) {
            selectedPipeline = hasAtmosphere ? sdrAtmosphericSkyPipeline_ : sdrVacuumSkyPipeline_;
        } else if (graphicsDevice_ != nullptr && resolvedColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID) {
            selectedPipeline = acquirePlanetSurfacePipeline(*graphicsDevice_,
                                                            hasAtmosphere ? PlanetSurfacePipelineKind::AtmosphericSky
                                                                          : PlanetSurfacePipelineKind::VacuumSky,
                                                            resolvedColorFormat);
        }
    }
    if (selectedPipeline == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, selectedPipeline);
    skyTextures.bind(renderPass);
    if (hasAtmosphere) {
        SDL_GPUTexture* resolvedAuroraTexture =
            auroraAirglowTexture != nullptr ? auroraAirglowTexture : fallbackTerrainBounceTexture_;
        const std::array<SDL_GPUTextureSamplerBinding, 3U> atmosphereBindings{{
            {activeCompositeInscatterTexture_, linearClampSampler_},
            {activeCompositeOpticalDepthTexture_, linearClampSampler_},
            {resolvedAuroraTexture, linearClampSampler_},
        }};
        SDL_BindGPUFragmentSamplers(renderPass, 2U, atmosphereBindings.data(),
                                    static_cast<std::uint32_t>(atmosphereBindings.size()));
    }
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &skyUniforms, sizeof(skyUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &skyUniforms, sizeof(skyUniforms));
    device::drawGpuPrimitives(renderPass, 3U, 1U, 0U, 0U);
}

} // namespace derivean::render::world
