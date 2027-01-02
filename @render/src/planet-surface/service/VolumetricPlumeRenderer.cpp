#include "planet-surface/service/VolumetricPlumeRenderer.hpp"

#include "device/fn/GpuCommandCounters.hpp"
#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "planet-surface/fn/AcquireVolumetricPlumePipeline.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "volumetric-shadows/constant/VolumetricShadowMapConstants.hpp"

#include <algorithm>
#include <bit>
#include <cstring>
#include <glm/geometric.hpp>

namespace derivean::render::world {
namespace {

constexpr std::uint32_t verticesPerVolumetricBoundingBox = 36U;

} // namespace

VolumetricPlumeRenderer::~VolumetricPlumeRenderer() {
    release();
}

bool VolumetricPlumeRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    graphicsDevice_ = &graphicsDevice;
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr) {
        graphicsDevice_ = nullptr;
        return false;
    }
    cachedFallbackColorFormat_ = graphicsDevice.swapchainFormat();
    hdrPipeline_ = acquireVolumetricPlumePipeline(graphicsDevice, filmicPostProcess::hdrSceneTextureFormat);
    sdrPipeline_ = acquireVolumetricPlumePipeline(graphicsDevice, cachedFallbackColorFormat_);
    SDL_GPUSamplerCreateInfo samplerCreateDescription{};
    samplerCreateDescription.min_filter = SDL_GPU_FILTER_NEAREST;
    samplerCreateDescription.mag_filter = SDL_GPU_FILTER_NEAREST;
    samplerCreateDescription.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
    samplerCreateDescription.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerCreateDescription.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerCreateDescription.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    nearestClampSampler_ = SDL_CreateGPUSampler(device_, &samplerCreateDescription);
    const SDL_GPUBufferCreateInfo fallbackShadowBufferDescription{
        .usage = SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        .size = volumetricShadows::volumetricBeerShadowFallbackBufferByteSize,
        .props = 0U,
    };
    fallbackVolumetricBeerShadowBuffer_ = SDL_CreateGPUBuffer(device_, &fallbackShadowBufferDescription);
    fallbackBeerShadowInitialized_ = false;
    pendingFallbackBeerShadowInitialization_ = false;
    if (hdrPipeline_ == nullptr || sdrPipeline_ == nullptr || nearestClampSampler_ == nullptr ||
        fallbackVolumetricBeerShadowBuffer_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void VolumetricPlumeRenderer::release() noexcept {
    if (device_ != nullptr) {
        if (nearestClampSampler_ != nullptr) {
            SDL_ReleaseGPUSampler(device_, nearestClampSampler_);
        }
        if (fallbackVolumetricBeerShadowBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, fallbackVolumetricBeerShadowBuffer_);
        }
    }
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    cachedFallbackColorFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    hdrPipeline_ = nullptr;
    sdrPipeline_ = nullptr;
    nearestClampSampler_ = nullptr;
    fallbackVolumetricBeerShadowBuffer_ = nullptr;
    fallbackBeerShadowInitialized_ = false;
    pendingFallbackBeerShadowInitialization_ = false;
    uploadedInstanceCount_ = 0U;
}

void VolumetricPlumeRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (pendingFallbackBeerShadowInitialization_) {
        if (wasSubmitted) {
            fallbackBeerShadowInitialized_ = true;
        }
        pendingFallbackBeerShadowInitialization_ = false;
    }
}

bool VolumetricPlumeRenderer::uploadInstances(
    SDL_GPUCommandBuffer* commands, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceExplorerView& view, double radiusMeters,
    std::span<const engine::seismicMechanics::VolumetricPlumeInstance> plumes) {
    uploadedInstanceCount_ = 0U;
    if (device_ == nullptr || commands == nullptr || plumes.empty()) {
        return true;
    }
    if (!fallbackBeerShadowInitialized_ && !pendingFallbackBeerShadowInitialization_ &&
        fallbackVolumetricBeerShadowBuffer_ != nullptr) {
        if (!device::uploadZeroedFallbackStorageBuffer(device_, commands, fallbackVolumetricBeerShadowBuffer_,
                                                       volumetricShadows::volumetricBeerShadowFallbackBufferByteSize)) {
            return false;
        }
        pendingFallbackBeerShadowInitialization_ = true;
    }

    const glm::dvec3 observerWorld =
        engine::surfaceExplorer::surfaceDirectionToWorld(explorer, view.eyeMeters + glm::dvec3{0.0, radiusMeters, 0.0});
    const auto toChartVector = [&](const glm::dvec3& worldVector) noexcept -> glm::vec3 {
        return {
            static_cast<float>(glm::dot(worldVector, explorer.east)),
            static_cast<float>(glm::dot(worldVector, explorer.up)),
            static_cast<float>(glm::dot(worldVector, explorer.south)),
        };
    };

    std::size_t activeCount = 0U;
    for (const auto& plume : plumes) {
        if (!(plume.elapsedAgeSeconds >= 0.0f && plume.elapsedAgeSeconds < plume.totalLifetimeSeconds &&
              plume.totalLifetimeSeconds > 0.0f)) {
            continue;
        }
        const std::size_t baseIndex = activeCount * wordsPerPlumeInstance;
        const glm::vec3 centerChart = toChartVector(plume.worldCenterMeters - observerWorld);
        const glm::vec3 eastChart = glm::normalize(toChartVector(plume.localEastUnit));
        const glm::vec3 upChart = glm::normalize(toChartVector(plume.localUpUnit));
        const glm::vec3 southChart = glm::normalize(toChartVector(plume.localSouthUnit));

        packedInstanceWords_[baseIndex + 0U] = glm::vec4(centerChart, std::max(plume.characteristicRadiusMeters, 1.0f));
        packedInstanceWords_[baseIndex + 1U] = glm::vec4(eastChart, std::max(plume.characteristicHeightMeters, 1.0f));
        packedInstanceWords_[baseIndex + 2U] = glm::vec4(upChart, std::max(plume.elapsedAgeSeconds, 0.0f));
        packedInstanceWords_[baseIndex + 3U] = glm::vec4(southChart, std::max(plume.totalLifetimeSeconds, 0.1f));
        packedInstanceWords_[baseIndex + 4U] = glm::vec4(
            plume.peakTemperatureKelvin, plume.emergentMeltGlowTemperatureKelvin,
            std::max(plume.surfaceGravityMetersPerSecondSquared, 0.5f), std::max(plume.atmosphericPressureScale, 0.0f));
        packedInstanceWords_[baseIndex + 5U] =
            glm::vec4(plume.dustMatteAlbedoRgb, std::max(plume.dustDensityScale, 0.05f));
        packedInstanceWords_[baseIndex + 6U] =
            glm::vec4(std::bit_cast<float>(static_cast<std::uint32_t>(plume.plumeKind)),
                      std::bit_cast<float>(plume.randomSeed), 0.0f, 0.0f);
        ++activeCount;
        if (activeCount >= engine::seismicMechanics::maximumActiveVolumetricPlumes) {
            break;
        }
    }

    uploadedInstanceCount_ = static_cast<std::uint32_t>(activeCount);
    return true;
}

bool VolumetricPlumeRenderer::drawPass(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget,
                                       SDL_GPUTexture* depthTexture, std::uint32_t depthWidthPixels,
                                       std::uint32_t depthHeightPixels, const PlanetSurfaceUniforms& surfaceUniforms,
                                       const engine::surfaceExplorer::SurfaceExplorerView& view, float nearPlaneMeters,
                                       float farPlaneMeters, bool useLinearHdrPipeline,
                                       const std::optional<SDL_Rect>& viewport,
                                       SDL_GPUTextureFormat destinationColorFormat,
                                       SDL_GPUBuffer* volumetricBeerShadowBuffer) const noexcept {
    if (uploadedInstanceCount_ == 0U || colorTarget == nullptr || depthTexture == nullptr ||
        nearestClampSampler_ == nullptr || depthWidthPixels == 0U || depthHeightPixels == 0U) {
        return true;
    }
    SDL_GPUGraphicsPipeline* pipeline = nullptr;
    if (useLinearHdrPipeline) {
        pipeline = hdrPipeline_;
    } else {
        const SDL_GPUTextureFormat resolvedColorFormat =
            destinationColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID
                ? destinationColorFormat
                : (graphicsDevice_ != nullptr ? graphicsDevice_->swapchainFormat() : cachedFallbackColorFormat_);
        pipeline = (resolvedColorFormat == cachedFallbackColorFormat_)
                       ? sdrPipeline_
                       : ((graphicsDevice_ != nullptr && resolvedColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID)
                              ? acquireVolumetricPlumePipeline(*graphicsDevice_, resolvedColorFormat)
                              : nullptr);
    }
    if (pipeline == nullptr) {
        return false;
    }

    SDL_GPUColorTargetInfo colorTargetDescription{};
    colorTargetDescription.texture = colorTarget;
    colorTargetDescription.load_op = SDL_GPU_LOADOP_LOAD;
    colorTargetDescription.store_op = SDL_GPU_STOREOP_STORE;
    auto* pass = SDL_BeginGPURenderPass(commands, &colorTargetDescription, 1U, nullptr);
    if (pass == nullptr) {
        return false;
    }
    if (viewport && viewport->w > 0 && viewport->h > 0) {
        const SDL_GPUViewport gpuViewport{static_cast<float>(viewport->x),
                                          static_cast<float>(viewport->y),
                                          static_cast<float>(viewport->w),
                                          static_cast<float>(viewport->h),
                                          0.0f,
                                          1.0f};
        SDL_SetGPUViewport(pass, &gpuViewport);
        SDL_SetGPUScissor(pass, &*viewport);
    }

    const VolumetricPlumeFrameUniforms uniforms{
        .viewProjection = surfaceUniforms.viewProjection,
        .cameraLookAndReserved = glm::vec4(glm::normalize(glm::vec3(view.look)), 0.0f),
        .localSunDirectionAndIrradiance = glm::vec4(glm::vec3(surfaceUniforms.localSunAndCellsPerSide),
                                                    surfaceUniforms.solarIrradianceAndLightingOptions.x),
        .projectionNearFarExposureReserved =
            glm::vec4(nearPlaneMeters, farPlaneMeters, surfaceUniforms.cameraExposureScale, 0.0f),
        .depthViewportOriginAndInverseSize = glm::vec4(
            viewport ? static_cast<float>(viewport->x) : 0.0f, viewport ? static_cast<float>(viewport->y) : 0.0f,
            1.0f / static_cast<float>(depthWidthPixels), 1.0f / static_cast<float>(depthHeightPixels)),
        .atmosphereLunarAndHdrOutput =
            glm::vec4(surfaceUniforms.solarIrradianceAndLightingOptions.z,
                      surfaceUniforms.localMoonDirectionAndIrradianceScale.w, useLinearHdrPipeline ? 1.0f : 0.0f, 0.0f),
        .localObserverAndSolarRadiusRadians = surfaceUniforms.localObserverAndSolarRadiusRadians,
        .planetRadiusScaleHeightAndEclipseFlag =
            glm::vec4(surfaceUniforms.eyeMetersAndRadius.w, surfaceUniforms.solarIrradianceAndLightingOptions.w,
                      surfaceUniforms.regionalGeometry.y != 0U ? 1.0f : 0.0f, 0.0f),
        .localEclipseGeometry = surfaceUniforms.localEclipseGeometry,
        .atmosphericOptics = surfaceUniforms.atmosphericOptics,
    };

    SDL_BindGPUGraphicsPipeline(pass, pipeline);
    const SDL_GPUTextureSamplerBinding depthBinding{depthTexture, nearestClampSampler_};
    SDL_BindGPUFragmentSamplers(pass, 0U, &depthBinding, 1U);
    SDL_GPUBuffer* const resolvedBeerShadowBuffer =
        volumetricBeerShadowBuffer != nullptr ? volumetricBeerShadowBuffer : fallbackVolumetricBeerShadowBuffer_;
    SDL_BindGPUFragmentStorageBuffers(pass, 0U, &resolvedBeerShadowBuffer, 1U);
    SDL_PushGPUVertexUniformData(commands, 0U, &uniforms, sizeof(uniforms));
    SDL_PushGPUVertexUniformData(commands, 1U, packedInstanceWords_.data(),
                                 static_cast<std::uint32_t>(sizeof(packedInstanceWords_)));
    SDL_PushGPUFragmentUniformData(commands, 0U, &uniforms, sizeof(uniforms));
    device::drawGpuPrimitives(pass, verticesPerVolumetricBoundingBox, uploadedInstanceCount_, 0U, 0U);
    SDL_EndGPURenderPass(pass);
    return true;
}

} // namespace derivean::render::world
