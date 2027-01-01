#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"

#include "surface-clipmap/fn/DispatchSurfaceClipmapBake.hpp"
#include "surface-clipmap/fn/SurfaceClipmapGpuResources.hpp"

#include <array>
#include <chrono>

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
    terrainBakePipeline_ = createdResources.terrainBakePipeline;
    outgoingRadiancePipeline_ = createdResources.outgoingRadiancePipeline;
    indirectLightingPipeline_ = createdResources.indirectLightingPipeline;
    heightEmissionTexture_ = createdResources.heightEmissionTexture;
    albedoTexture_ = createdResources.albedoTexture;
    heightRadianceTexture_ = createdResources.heightRadianceTexture;
    indirectIrradianceTexture_ = createdResources.indirectIrradianceTexture;
    lightingDirectionTexture_ = createdResources.lightingDirectionTexture;
    sampler_ = createdResources.sampler;
    return true;
}

void SurfaceLightingClipmap::release() noexcept {
    if (device_ != nullptr) {
        SurfaceClipmapBakeResources resources{
            .terrainBakePipeline = terrainBakePipeline_,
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
    terrainBakePipeline_ = nullptr;
    outgoingRadiancePipeline_ = nullptr;
    indirectLightingPipeline_ = nullptr;
    heightEmissionTexture_ = nullptr;
    albedoTexture_ = nullptr;
    heightRadianceTexture_ = nullptr;
    indirectIrradianceTexture_ = nullptr;
    lightingDirectionTexture_ = nullptr;
    sampler_ = nullptr;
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

bool SurfaceLightingClipmap::update(
    SDL_GPUCommandBuffer* commands, const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief, const glm::vec4& localSunDirectionAndIrradiance,
    const glm::vec4& localMoonDirectionAndIrradiance, SDL_GPUBuffer* columnContextClipmapBuffer,
    const terrain::sparseSdf::SparseSdfGridUniforms* gridUniforms, std::uint32_t dirtyColumnContextRingMask,
    bool hasAnyHighEmissionCells, const glm::vec4& atmosphericShellParameters,
    const AtmosphericOpticalUniforms& atmosphericOptics, bool allowStaggeredReanchorReset) {
    if (device_ == nullptr || heightEmissionTexture_ == nullptr || terrainBakePipeline_ == nullptr ||
        outgoingRadiancePipeline_ == nullptr || indirectLightingPipeline_ == nullptr || commands == nullptr) {
        return false;
    }
    if (columnContextClipmapBuffer == nullptr || gridUniforms == nullptr) {
        lastUpdatedTexelCount_ = 0U;
        lastUpdateMilliseconds_ = 0.0;
        return true;
    }
    const auto updateStarted = std::chrono::steady_clock::now();
    const SurfaceClipmapUpdateResult updateResult =
        updateSurfaceClipmapRings(rings_, tracking_, explorer, radiusMeters, relief, dirtyColumnContextRingMask,
                                  hasAnyHighEmissionCells, allowStaggeredReanchorReset);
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

    const SurfaceClipmapBakeResources bakeResources{
        .terrainBakePipeline = terrainBakePipeline_,
        .outgoingRadiancePipeline = outgoingRadiancePipeline_,
        .indirectLightingPipeline = indirectLightingPipeline_,
        .heightEmissionTexture = heightEmissionTexture_,
        .albedoTexture = albedoTexture_,
        .heightRadianceTexture = heightRadianceTexture_,
        .indirectIrradianceTexture = indirectIrradianceTexture_,
        .lightingDirectionTexture = lightingDirectionTexture_,
        .sampler = sampler_,
    };

    bool bakeRequired = false;
    std::uint32_t highestDirtyRing = updateResult.highestDirtyRing;
    if (updateResult.dirtyRingMask != 0U && columnContextClipmapBuffer != nullptr && gridUniforms != nullptr) {
        if (!dispatchSurfaceClipmapTerrainBake(commands, bakeResources, rings_, uniforms_, updateResult.dirtyRingMask,
                                               radiusMeters, columnContextClipmapBuffer, *gridUniforms)) {
            invalidateAfterGpuFailure();
            return false;
        }
        bakeRequired = true;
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
    if (updateResult.dirtyRingMask != 0U || bakeRequired) {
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
