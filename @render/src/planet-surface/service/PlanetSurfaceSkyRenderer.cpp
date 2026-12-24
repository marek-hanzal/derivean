#include "planet-surface/service/PlanetSurfaceSkyRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"

#include <algorithm>
#include <array>

namespace derivean::render::world {
namespace {

constexpr std::uint32_t minimumHalfResolutionDimensionPixels = 256U;

[[nodiscard]] SDL_GPUTexture* createSkyAtmosphereTargetTexture(SDL_GPUDevice* device, std::uint32_t widthPixels,
                                                               std::uint32_t heightPixels) noexcept {
    const SDL_GPUTextureCreateInfo textureDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = hdrSceneTextureFormat,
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
    device_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    if (device_ == nullptr || linearClampSampler_ == nullptr) {
        release();
        return false;
    }
    const SDL_GPUTextureFormat swapchainFormat = graphicsDevice.swapchainFormat();
    hdrAtmosphericSkyPipeline_ =
        acquirePlanetSurfacePipeline(graphicsDevice, PlanetSurfacePipelineKind::AtmosphericSky, hdrSceneTextureFormat);
    sdrAtmosphericSkyPipeline_ =
        acquirePlanetSurfacePipeline(graphicsDevice, PlanetSurfacePipelineKind::AtmosphericSky, swapchainFormat);
    hdrVacuumSkyPipeline_ =
        acquirePlanetSurfacePipeline(graphicsDevice, PlanetSurfacePipelineKind::VacuumSky, hdrSceneTextureFormat);
    sdrVacuumSkyPipeline_ =
        acquirePlanetSurfacePipeline(graphicsDevice, PlanetSurfacePipelineKind::VacuumSky, swapchainFormat);
    atmosphereLayerPipeline_ = acquirePlanetSurfaceSkyAtmospherePipeline(graphicsDevice);
    if (hdrAtmosphericSkyPipeline_ == nullptr || sdrAtmosphericSkyPipeline_ == nullptr ||
        hdrVacuumSkyPipeline_ == nullptr || sdrVacuumSkyPipeline_ == nullptr || atmosphereLayerPipeline_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void PlanetSurfaceSkyRenderer::releaseAtmosphereTextures() noexcept {
    releaseSkyTextureIfValid(device_, inscatterTexture_);
    releaseSkyTextureIfValid(device_, transmittanceTexture_);
    layerWidthPixels_ = layerHeightPixels_ = 0U;
}

void PlanetSurfaceSkyRenderer::release() noexcept {
    releaseAtmosphereTextures();
    device_ = nullptr;
    linearClampSampler_ = nullptr;
    hdrAtmosphericSkyPipeline_ = sdrAtmosphericSkyPipeline_ = hdrVacuumSkyPipeline_ = sdrVacuumSkyPipeline_ =
        atmosphereLayerPipeline_ = nullptr;
}

bool PlanetSurfaceSkyRenderer::ensureAtmosphereTextures(std::uint32_t widthPixels,
                                                        std::uint32_t heightPixels) noexcept {
    if (device_ == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return false;
    }
    if (inscatterTexture_ != nullptr && transmittanceTexture_ != nullptr && layerWidthPixels_ == widthPixels &&
        layerHeightPixels_ == heightPixels) {
        return true;
    }
    releaseAtmosphereTextures();
    inscatterTexture_ = createSkyAtmosphereTargetTexture(device_, widthPixels, heightPixels);
    transmittanceTexture_ = createSkyAtmosphereTargetTexture(device_, widthPixels, heightPixels);
    if (inscatterTexture_ == nullptr || transmittanceTexture_ == nullptr) {
        releaseAtmosphereTextures();
        return false;
    }
    layerWidthPixels_ = widthPixels;
    layerHeightPixels_ = heightPixels;
    return true;
}

bool PlanetSurfaceSkyRenderer::prepareAtmosphereLayer(SDL_GPUCommandBuffer* commandBuffer,
                                                      const PlanetSurfaceSkyUniforms& skyUniforms,
                                                      const VolumetricCloudNoiseTextures& volumetricCloudNoise,
                                                      std::uint32_t viewportWidthPixels,
                                                      std::uint32_t viewportHeightPixels) {
    if (skyUniforms.atmosphericShellParameters.x <= 0.0f) {
        return true;
    }
    if (device_ == nullptr || commandBuffer == nullptr || atmosphereLayerPipeline_ == nullptr) {
        return false;
    }
    const std::uint32_t safeViewportWidth = std::max(viewportWidthPixels, 1U);
    const std::uint32_t safeViewportHeight = std::max(viewportHeightPixels, 1U);
    const bool useHalfResolution = safeViewportWidth >= minimumHalfResolutionDimensionPixels &&
                                   safeViewportHeight >= minimumHalfResolutionDimensionPixels;
    const std::uint32_t targetWidth =
        useHalfResolution ? std::max(1U, (safeViewportWidth + 1U) / 2U) : safeViewportWidth;
    const std::uint32_t targetHeight =
        useHalfResolution ? std::max(1U, (safeViewportHeight + 1U) / 2U) : safeViewportHeight;
    if (!ensureAtmosphereTextures(targetWidth, targetHeight)) {
        return false;
    }

    const std::array<SDL_GPUColorTargetInfo, 2U> colorTargets{{
        {.texture = inscatterTexture_, .load_op = SDL_GPU_LOADOP_DONT_CARE, .store_op = SDL_GPU_STOREOP_STORE},
        {.texture = transmittanceTexture_, .load_op = SDL_GPU_LOADOP_DONT_CARE, .store_op = SDL_GPU_STOREOP_STORE},
    }};
    SDL_GPURenderPass* atmospherePass = SDL_BeginGPURenderPass(
        commandBuffer, colorTargets.data(), static_cast<std::uint32_t>(colorTargets.size()), nullptr);
    if (atmospherePass == nullptr) {
        return false;
    }
    SDL_BindGPUGraphicsPipeline(atmospherePass, atmosphereLayerPipeline_);
    volumetricCloudNoise.bind(atmospherePass, 0U);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &skyUniforms, sizeof(skyUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &skyUniforms, sizeof(skyUniforms));
    SDL_DrawGPUPrimitives(atmospherePass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(atmospherePass);
    return true;
}

void PlanetSurfaceSkyRenderer::drawComposite(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                             const PlanetSurfaceSkyUniforms& skyUniforms,
                                             const SpaceSkyTextures& skyTextures,
                                             bool useLinearHdrPipeline) const noexcept {
    const bool hasAtmosphere = skyUniforms.atmosphericShellParameters.x > 0.0f && inscatterTexture_ != nullptr &&
                               transmittanceTexture_ != nullptr;
    SDL_GPUGraphicsPipeline* selectedPipeline =
        hasAtmosphere ? (useLinearHdrPipeline ? hdrAtmosphericSkyPipeline_ : sdrAtmosphericSkyPipeline_)
                      : (useLinearHdrPipeline ? hdrVacuumSkyPipeline_ : sdrVacuumSkyPipeline_);
    if (selectedPipeline == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, selectedPipeline);
    skyTextures.bind(renderPass);
    if (hasAtmosphere) {
        const std::array<SDL_GPUTextureSamplerBinding, 2U> atmosphereBindings{{
            {inscatterTexture_, linearClampSampler_},
            {transmittanceTexture_, linearClampSampler_},
        }};
        SDL_BindGPUFragmentSamplers(renderPass, 3U, atmosphereBindings.data(),
                                    static_cast<std::uint32_t>(atmosphereBindings.size()));
    }
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &skyUniforms, sizeof(skyUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &skyUniforms, sizeof(skyUniforms));
    SDL_DrawGPUPrimitives(renderPass, 3U, 1U, 0U, 0U);
}

} // namespace derivean::render::world
