// Cohesive RAII atmospheric sky and starfield renderer (286 lines): owns half-resolution atmosphere layer pipeline,
// transient/owned inscatter target lifecycle, scissor optimization, and space-sky + aurora backdrop compositing.
#include "planet-surface/service/PlanetSurfaceSkyRenderer.hpp"

#include "device/fn/GpuCommandCounters.hpp"
#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"
#include "planet-surface/fn/ComputeSkyHorizonScissor.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::render::world {
namespace {

constexpr std::uint32_t fallbackSkyLayerHeightPixels = 360U;
constexpr std::uint32_t minimumFallbackSkyLayerWidthPixels = 256U;
constexpr std::uint32_t maximumFallbackSkyLayerWidthPixels = 1024U;

[[nodiscard]] std::uint32_t resolveFallbackSkyLayerWidthPixels(const PlanetSurfaceSkyUniforms& skyUniforms,
                                                               std::uint32_t fallbackHeightPixels) noexcept {
    const float rightVectorLength = std::sqrt(skyUniforms.worldRight.x * skyUniforms.worldRight.x +
                                              skyUniforms.worldRight.y * skyUniforms.worldRight.y +
                                              skyUniforms.worldRight.z * skyUniforms.worldRight.z);
    const float upVectorLength =
        std::sqrt(skyUniforms.worldUp.x * skyUniforms.worldUp.x + skyUniforms.worldUp.y * skyUniforms.worldUp.y +
                  skyUniforms.worldUp.z * skyUniforms.worldUp.z);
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

[[nodiscard]] SDL_GPUTexture* createSkyAtmosphereTargetTexture(SDL_GPUDevice* device, std::uint32_t widthPixels,
                                                               std::uint32_t heightPixels) noexcept {
    const SDL_GPUTextureCreateInfo textureDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = filmicPostProcess::hdrSceneTextureFormat,
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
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
    atmosphereLayerPipeline_ = acquirePlanetSurfaceSkyAtmospherePipeline(graphicsDevice);
    if (hdrAtmosphericSkyPipeline_ == nullptr || sdrAtmosphericSkyPipeline_ == nullptr ||
        hdrVacuumSkyPipeline_ == nullptr || sdrVacuumSkyPipeline_ == nullptr || atmosphereLayerPipeline_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void PlanetSurfaceSkyRenderer::releaseAtmosphereTextures() noexcept {
    if (ownsInscatterTexture_) {
        releaseSkyTextureIfValid(device_, inscatterTexture_);
    } else {
        inscatterTexture_ = nullptr;
    }
    ownsInscatterTexture_ = false;
    releaseSkyTextureIfValid(device_, transmittanceTexture_);
    layerWidthPixels_ = layerHeightPixels_ = 0U;
}

void PlanetSurfaceSkyRenderer::release() noexcept {
    releaseAtmosphereTextures();
    releaseSkyTextureIfValid(device_, fallbackBlackAuroraTexture_);
    fallbackBlackAuroraCleared_ = false;
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    cachedFallbackColorFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    linearClampSampler_ = nullptr;
    hdrAtmosphericSkyPipeline_ = sdrAtmosphericSkyPipeline_ = hdrVacuumSkyPipeline_ = sdrVacuumSkyPipeline_ =
        atmosphereLayerPipeline_ = nullptr;
}

bool PlanetSurfaceSkyRenderer::ensureAtmosphereTextures(std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                        SDL_GPUTexture* externalInscatterTexture) noexcept {
    if (device_ == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return false;
    }
    const bool inscatterMatches = externalInscatterTexture != nullptr
                                      ? (!ownsInscatterTexture_ && inscatterTexture_ == externalInscatterTexture)
                                      : (ownsInscatterTexture_ && inscatterTexture_ != nullptr);
    if (inscatterMatches && transmittanceTexture_ != nullptr && layerWidthPixels_ == widthPixels &&
        layerHeightPixels_ == heightPixels) {
        return true;
    }

    const bool transmittanceMatches =
        transmittanceTexture_ != nullptr && layerWidthPixels_ == widthPixels && layerHeightPixels_ == heightPixels;
    if (!transmittanceMatches) {
        releaseAtmosphereTextures();
        transmittanceTexture_ = createSkyAtmosphereTargetTexture(device_, widthPixels, heightPixels);
        if (transmittanceTexture_ == nullptr) {
            releaseAtmosphereTextures();
            return false;
        }
        layerWidthPixels_ = widthPixels;
        layerHeightPixels_ = heightPixels;
    }

    if (externalInscatterTexture != nullptr) {
        if (ownsInscatterTexture_) {
            releaseSkyTextureIfValid(device_, inscatterTexture_);
        }
        inscatterTexture_ = externalInscatterTexture;
        ownsInscatterTexture_ = false;
    } else if (!ownsInscatterTexture_ || inscatterTexture_ == nullptr) {
        inscatterTexture_ = createSkyAtmosphereTargetTexture(device_, widthPixels, heightPixels);
        ownsInscatterTexture_ = inscatterTexture_ != nullptr;
        if (inscatterTexture_ == nullptr) {
            releaseAtmosphereTextures();
            return false;
        }
    }
    return true;
}

bool PlanetSurfaceSkyRenderer::prepareAtmosphereLayer(SDL_GPUCommandBuffer* commandBuffer,
                                                      const PlanetSurfaceSkyUniforms& skyUniforms,
                                                      const VolumetricCloudNoiseTextures& volumetricCloudNoise,
                                                      std::uint32_t viewportWidthPixels,
                                                      std::uint32_t viewportHeightPixels, bool hasOpaquePlanetSurface,
                                                      SDL_GPUTexture* externalInscatterTexture) {
    if (skyUniforms.atmosphericShellParameters.x <= 0.0f) {
        return true;
    }
    if (device_ == nullptr || commandBuffer == nullptr || atmosphereLayerPipeline_ == nullptr) {
        return false;
    }
    std::uint32_t targetWidth = viewportWidthPixels;
    std::uint32_t targetHeight = viewportHeightPixels;
    if (targetWidth == 0U || targetHeight == 0U) {
        // Offscreen SDR callers without explicit depth extents or a viewport still need a non-degenerate
        // atmospheric sky layer derived from the camera aspect ratio instead of collapsing to 1x1.
        targetHeight = fallbackSkyLayerHeightPixels;
        targetWidth = resolveFallbackSkyLayerWidthPixels(skyUniforms, targetHeight);
    } else {
        const auto [resolvedWidth, resolvedHeight] = resolveSkyAtmosphereLayerDimensions(targetWidth, targetHeight);
        targetWidth = resolvedWidth;
        targetHeight = resolvedHeight;
    }
    if (!ensureAtmosphereTextures(targetWidth, targetHeight, externalInscatterTexture)) {
        return false;
    }
    if (fallbackBlackAuroraTexture_ == nullptr) {
        fallbackBlackAuroraTexture_ = createSkyAtmosphereTargetTexture(device_, 1U, 1U);
        fallbackBlackAuroraCleared_ = false;
    }
    if (fallbackBlackAuroraTexture_ != nullptr && !fallbackBlackAuroraCleared_) {
        fallbackBlackAuroraCleared_ =
            device::clearSinglePixelFallbackTexture(commandBuffer, fallbackBlackAuroraTexture_, 0.0f);
    }
    const std::uint32_t horizonScissorHeight =
        computeSkyAtmosphereHorizonScissorHeightPixels(skyUniforms, targetHeight, hasOpaquePlanetSurface);

    // Always clear both half-resolution atmosphere targets with LOADOP_CLEAR: on Apple Silicon TBDR,
    // LOADOP_DONT_CARE combined with a partial horizon scissor leaves rows below horizonScissorHeight in undefined
    // tile memory, causing spontaneous flickering strips along the horizon.
    const std::array<SDL_GPUColorTargetInfo, 2U> colorTargets{{
        {.texture = inscatterTexture_,
         .clear_color = SDL_FColor{0.0f, 0.0f, 0.0f, 1.0f},
         .load_op = SDL_GPU_LOADOP_CLEAR,
         .store_op = SDL_GPU_STOREOP_STORE},
        {.texture = transmittanceTexture_,
         .clear_color = SDL_FColor{32.0f, 32.0f, 32.0f, 1.0f},
         .load_op = SDL_GPU_LOADOP_CLEAR,
         .store_op = SDL_GPU_STOREOP_STORE},
    }};
    SDL_GPURenderPass* atmospherePass = SDL_BeginGPURenderPass(
        commandBuffer, colorTargets.data(), static_cast<std::uint32_t>(colorTargets.size()), nullptr);
    if (atmospherePass == nullptr) {
        return false;
    }
    if (horizonScissorHeight > 0U && horizonScissorHeight < targetHeight) {
        const SDL_Rect scissorRectangle{0, 0, static_cast<int>(targetWidth), static_cast<int>(horizonScissorHeight)};
        SDL_SetGPUScissor(atmospherePass, &scissorRectangle);
    }
    if (horizonScissorHeight > 0U) {
        SDL_BindGPUGraphicsPipeline(atmospherePass, atmosphereLayerPipeline_);
        volumetricCloudNoise.bind(atmospherePass, 0U);
        SDL_PushGPUVertexUniformData(commandBuffer, 0U, &skyUniforms, sizeof(skyUniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &skyUniforms, sizeof(skyUniforms));
        device::drawGpuPrimitives(atmospherePass, 3U, 1U, 0U, 0U);
    }
    SDL_EndGPURenderPass(atmospherePass);
    return true;
}

void PlanetSurfaceSkyRenderer::drawComposite(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                             const PlanetSurfaceSkyUniforms& skyUniforms,
                                             const SpaceSkyTextures& skyTextures, bool useLinearHdrPipeline,
                                             SDL_GPUTextureFormat destinationColorFormat,
                                             SDL_GPUTexture* auroraAirglowTexture) const noexcept {
    const bool hasAtmosphere = skyUniforms.atmosphericShellParameters.x > 0.0f && inscatterTexture_ != nullptr &&
                               transmittanceTexture_ != nullptr &&
                               (auroraAirglowTexture != nullptr || fallbackBlackAuroraTexture_ != nullptr);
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
            auroraAirglowTexture != nullptr ? auroraAirglowTexture : fallbackBlackAuroraTexture_;
        const std::array<SDL_GPUTextureSamplerBinding, 3U> atmosphereBindings{{
            {inscatterTexture_, linearClampSampler_},
            {transmittanceTexture_, linearClampSampler_},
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
