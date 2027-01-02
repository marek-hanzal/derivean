#pragma once

#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "planet-surface/schema/PlanetSurfaceSkyUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>
#include <utility>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace terrainBounce {
class TerrainBounceRadianceMap;
}

namespace volumetricClouds {
class VolumetricCloudAdvectionGrid;
}

namespace volumetricShadows {
class VolumetricShadowMapRenderer;
}

namespace world {

class SpaceSkyTextures;
class VolumetricCloudNoiseTextures;

// Resolves the exact half-resolution (capped at 540p) sky atmosphere offscreen target dimensions for a viewport.
[[nodiscard]] constexpr std::pair<std::uint32_t, std::uint32_t> resolveSkyAtmosphereLayerDimensions(
    std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels) noexcept {
    constexpr std::uint32_t minimumHalfResolutionDimensionPixels = 256U;
    constexpr std::uint32_t maximumSkyAtmosphereLayerHeightPixels = 540U;
    std::uint32_t targetWidth = viewportWidthPixels;
    std::uint32_t targetHeight = viewportHeightPixels;
    if (targetWidth >= minimumHalfResolutionDimensionPixels && targetHeight >= minimumHalfResolutionDimensionPixels) {
        targetWidth = std::max(1U, (targetWidth + 1U) / 2U);
        targetHeight = std::max(1U, (targetHeight + 1U) / 2U);
        if (targetHeight > maximumSkyAtmosphereLayerHeightPixels) {
            targetWidth = std::max(
                1U, static_cast<std::uint32_t>((static_cast<std::uint64_t>(targetWidth) *
                                                    static_cast<std::uint64_t>(maximumSkyAtmosphereLayerHeightPixels) +
                                                targetHeight / 2U) /
                                               targetHeight));
            targetHeight = maximumSkyAtmosphereLayerHeightPixels;
        }
    }
    return {targetWidth, targetHeight};
}

struct PlanetSurfaceSkyAtmosphereInputs {
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    const PlanetSurfaceSkyUniforms* skyUniforms = nullptr;
    const VolumetricCloudNoiseTextures* volumetricCloudNoise = nullptr;
    const terrainBounce::TerrainBounceRadianceMap* terrainBounceRadianceMap = nullptr;
    const volumetricClouds::VolumetricCloudAdvectionGrid* volumetricCloudAdvectionGrid = nullptr;
    const volumetricShadows::VolumetricShadowMapRenderer* volumetricShadowMapRenderer = nullptr;
    std::uint32_t viewportWidthPixels = 0U;
    std::uint32_t viewportHeightPixels = 0U;
    bool hasOpaquePlanetSurface = false;
    bool enableTemporalCloudReprojection = true;
    bool hasDynamicCloudOrBouncePerturbation = false;
    bool hasPendingTerrainOrClipmapUpdate = false;
    float cloudWindDriftSeconds = 0.0f;
    SDL_GPUTexture* externalInscatterTexture = nullptr;
};

// Owns planet-surface sky graphics/compute pipelines and lazily allocated half-resolution RGBA16F ping-pong history +
// 2x2 Bayer dispersed-dot subgrid scratch targets for the multi-layer 3D volumetric cloud & atmospheric shell pass
// (strictly 0 bytes allocated on vacuum worlds).
// References: Bayer (1973); Schneider (2017, 2023 Nubis) (docs/credits.md).
class PlanetSurfaceSkyRenderer final {
  public:
    PlanetSurfaceSkyRenderer() = default;
    ~PlanetSurfaceSkyRenderer();
    PlanetSurfaceSkyRenderer(const PlanetSurfaceSkyRenderer&) = delete;
    PlanetSurfaceSkyRenderer& operator=(const PlanetSurfaceSkyRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;
    void resetTemporalHistory() noexcept;

    [[nodiscard]] bool prepareAtmosphereLayer(const PlanetSurfaceSkyAtmosphereInputs& inputs);

    void drawComposite(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                       const PlanetSurfaceSkyUniforms& skyUniforms, const SpaceSkyTextures& skyTextures,
                       bool useLinearHdrPipeline,
                       SDL_GPUTextureFormat destinationColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID,
                       SDL_GPUTexture* auroraAirglowTexture = nullptr) const noexcept;

    [[nodiscard]] std::uint32_t temporalFrameIndex() const noexcept {
        return committedFrameIndex_;
    }

    [[nodiscard]] bool lastFrameUsedTemporalReprojection() const noexcept {
        return lastFrameUsedTemporalReprojection_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        const std::size_t fullLayerBytes = static_cast<std::size_t>(layerWidthPixels_) *
                                           static_cast<std::size_t>(layerHeightPixels_) *
                                           filmicPostProcess::hdrSceneTextureBytesPerTexel;
        const std::size_t quarterLayerBytes = static_cast<std::size_t>(quarterWidthPixels_) *
                                              static_cast<std::size_t>(quarterHeightPixels_) *
                                              filmicPostProcess::hdrSceneTextureBytesPerTexel;
        return (inscatterHistoryTextures_[0U] != nullptr ? fullLayerBytes * 2U : 0U) +
               (opticalDepthHistoryTextures_[0U] != nullptr ? fullLayerBytes * 2U : 0U) +
               (quarterInscatterTexture_ != nullptr ? quarterLayerBytes : 0U) +
               (quarterOpticalDepthTexture_ != nullptr ? quarterLayerBytes : 0U);
    }

  private:
    void releaseAtmosphereTextures() noexcept;
    [[nodiscard]] bool ensureAtmosphereTextures(std::uint32_t widthPixels, std::uint32_t heightPixels) noexcept;
    [[nodiscard]] bool ensureFallbackResources(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUTextureFormat cachedFallbackColorFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUGraphicsPipeline* hdrAtmosphericSkyPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrAtmosphericSkyPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* hdrVacuumSkyPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrVacuumSkyPipeline_ = nullptr;
    SDL_GPUComputePipeline* raymarchSkyAndCloudsPipeline_ = nullptr;
    SDL_GPUComputePipeline* resolveSkyTemporalPipeline_ = nullptr;

    std::array<SDL_GPUTexture*, 2U> inscatterHistoryTextures_{nullptr, nullptr};
    std::array<SDL_GPUTexture*, 2U> opticalDepthHistoryTextures_{nullptr, nullptr};
    SDL_GPUTexture* quarterInscatterTexture_ = nullptr;
    SDL_GPUTexture* quarterOpticalDepthTexture_ = nullptr;
    SDL_GPUTexture* activeCompositeInscatterTexture_ = nullptr;
    SDL_GPUTexture* activeCompositeOpticalDepthTexture_ = nullptr;
    SDL_GPUTexture* committedCompositeInscatterTexture_ = nullptr;
    SDL_GPUTexture* committedCompositeOpticalDepthTexture_ = nullptr;

    SDL_GPUTexture* fallbackTerrainBounceTexture_ = nullptr;
    SDL_GPUTexture* fallbackAdvectionDensityTexture_ = nullptr;
    SDL_GPUBuffer* fallbackBeerShadowBuffer_ = nullptr;
    bool fallbackResourcesUploaded_ = false;
    bool pendingFallbackResourcesUpload_ = false;
    std::uint32_t layerWidthPixels_ = 0U;
    std::uint32_t layerHeightPixels_ = 0U;
    std::uint32_t quarterWidthPixels_ = 0U;
    std::uint32_t quarterHeightPixels_ = 0U;

    std::uint32_t committedHistoryReadIndex_ = 0U;
    std::uint32_t committedFrameIndex_ = 0U;
    bool hasCommittedTemporalHistory_ = false;
    std::uint64_t committedOpticsStateHash_ = 0U;
    glm::vec4 committedWorldLook_{0.0f, 0.0f, -1.0f, 0.0f};
    glm::vec4 committedWorldRight_{1.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 committedWorldUp_{0.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 committedObserverPositionMeters_{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 committedSunDirectionAndIrradiance_{0.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 committedMoonDirectionAndIrradiance_{0.0f, 0.0f, 0.0f, 0.0f};
    bool committedEclipseEnabled_ = false;
    float committedLunarUmbraWeight_ = 0.0f;
    float committedCloudWindDriftSeconds_ = 0.0f;
    float committedAdvectionElapsedSeconds_ = 0.0f;
    bool committedWasClipmapPending_ = false;
    glm::vec4 committedTerrainBounceFallback_{0.0f, 0.0f, 0.0f, 0.0f};

    bool hasPendingFrame_ = false;
    bool lastFrameUsedTemporalReprojection_ = false;
    bool committedLastFrameUsedTemporalReprojection_ = false;
    std::uint32_t pendingHistoryReadIndex_ = 0U;
    std::uint32_t pendingFrameIndex_ = 0U;
    bool pendingTemporalHistoryValid_ = false;
    std::uint64_t pendingOpticsStateHash_ = 0U;
    glm::vec4 pendingWorldLook_{0.0f, 0.0f, -1.0f, 0.0f};
    glm::vec4 pendingWorldRight_{1.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 pendingWorldUp_{0.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 pendingObserverPositionMeters_{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 pendingSunDirectionAndIrradiance_{0.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 pendingMoonDirectionAndIrradiance_{0.0f, 0.0f, 0.0f, 0.0f};
    bool pendingEclipseEnabled_ = false;
    float pendingLunarUmbraWeight_ = 0.0f;
    float pendingCloudWindDriftSeconds_ = 0.0f;
    float pendingAdvectionElapsedSeconds_ = 0.0f;
    bool pendingWasClipmapPending_ = false;
    glm::vec4 pendingTerrainBounceFallback_{0.0f, 0.0f, 0.0f, 0.0f};
};

} // namespace world
} // namespace derivean::render
