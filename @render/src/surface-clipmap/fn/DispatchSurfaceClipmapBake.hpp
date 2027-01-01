#pragma once

#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "surface-clipmap/constant/SurfaceClipmapSettings.hpp"
#include "surface-clipmap/schema/SurfaceClipmapBakeUniforms.hpp"
#include "surface-clipmap/schema/SurfaceClipmapRingState.hpp"
#include "surface-clipmap/schema/SurfaceClipmapUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::world {

constexpr std::uint32_t surfaceClipmapBakeThreadGroupSize = 8U;

struct SurfaceClipmapBakeResources {
    SDL_GPUComputePipeline* terrainBakePipeline = nullptr;
    SDL_GPUComputePipeline* outgoingRadiancePipeline = nullptr;
    SDL_GPUComputePipeline* indirectLightingPipeline = nullptr;
    SDL_GPUTexture* heightEmissionTexture = nullptr;
    SDL_GPUTexture* albedoTexture = nullptr;
    SDL_GPUTexture* heightRadianceTexture = nullptr;
    SDL_GPUTexture* indirectIrradianceTexture = nullptr;
    SDL_GPUTexture* lightingDirectionTexture = nullptr;
    SDL_GPUSampler* sampler = nullptr;
};

[[nodiscard]] inline bool dispatchSurfaceClipmapTerrainBake(
    SDL_GPUCommandBuffer* commands, const SurfaceClipmapBakeResources& resources,
    const std::array<SurfaceClipmapRingState, surfaceClipmapRingCount>& rings, const SurfaceClipmapUniforms& uniforms,
    std::uint32_t dirtyRingMask, double radiusMeters, SDL_GPUBuffer* columnContextClipmapBuffer,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms) noexcept {
    if (commands == nullptr || resources.terrainBakePipeline == nullptr || resources.heightEmissionTexture == nullptr ||
        resources.albedoTexture == nullptr || columnContextClipmapBuffer == nullptr || dirtyRingMask == 0U) {
        return true;
    }
    const std::uint32_t groupCount = surfaceClipmapResolution / surfaceClipmapBakeThreadGroupSize;
    for (std::uint32_t ringIndex = 0U; ringIndex < surfaceClipmapRingCount; ++ringIndex) {
        if (!rings[ringIndex].initialized || ((dirtyRingMask >> ringIndex) & 1U) == 0U) {
            continue;
        }
        const auto& ring = rings[ringIndex];
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> outputBindings{{
            {.texture = resources.heightEmissionTexture, .mip_level = 0U, .layer = ringIndex, .cycle = false},
            {.texture = resources.albedoTexture, .mip_level = 0U, .layer = ringIndex, .cycle = false},
        }};
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commands, outputBindings.data(), 2U, nullptr, 0U);
        if (pass == nullptr) {
            return false;
        }
        SurfaceClipmapBakeUniforms bakeUniforms{};
        bakeUniforms.surfaceClipmap = uniforms;
        bakeUniforms.ringOriginAndIndex =
            glm::ivec4{static_cast<std::int32_t>(ring.originGridX), static_cast<std::int32_t>(ring.originGridY),
                       static_cast<std::int32_t>(ringIndex), 0};
        bakeUniforms.planetAndSpacingMeters = glm::vec4{
            static_cast<float>(radiusMeters), static_cast<float>(surfaceClipmapTexelSpacingsMeters[ringIndex]),
            static_cast<float>(ring.baseElevationMeters), 1.0f / static_cast<float>(surfaceClipmapResolution)};
        SDL_BindGPUComputePipeline(pass, resources.terrainBakePipeline);
        SDL_BindGPUComputeStorageBuffers(pass, 0U, &columnContextClipmapBuffer, 1U);
        SDL_PushGPUComputeUniformData(commands, 0U, &bakeUniforms, sizeof(bakeUniforms));
        SDL_PushGPUComputeUniformData(commands, 1U, &gridUniforms, sizeof(gridUniforms));
        SDL_DispatchGPUCompute(pass, groupCount, groupCount, 1U);
        SDL_EndGPUComputePass(pass);
    }
    return true;
}

[[nodiscard]] inline bool dispatchSurfaceClipmapUnifiedBake(
    SDL_GPUCommandBuffer* commands, const SurfaceClipmapBakeResources& resources,
    const std::array<SurfaceClipmapRingState, surfaceClipmapRingCount>& rings, const SurfaceClipmapUniforms& uniforms,
    std::uint32_t highestDirtyRing, double radiusMeters, const glm::vec4& localSunDirectionAndIrradiance,
    const glm::vec4& localMoonDirectionAndIrradiance,
    const glm::vec4& atmosphericShellParameters = {0.0f, 8400.0f, 0.00465f, 0.0f},
    const AtmosphericOpticalUniforms& atmosphericOptics = {}) noexcept {
    const bool anyRingEmitsLava = std::any_of(rings.begin(), rings.end(), [](const SurfaceClipmapRingState& ring) {
        return ring.initialized && ring.hasEmission;
    });
    const bool anyRingHasOutgoingRadiance =
        anyRingEmitsLava || localSunDirectionAndIrradiance.w > 1.0e-5f || localMoonDirectionAndIrradiance.w > 1.0e-5f;
    const std::uint32_t groupCount = surfaceClipmapResolution / surfaceClipmapBakeThreadGroupSize;
    const std::array<SDL_GPUTextureSamplerBinding, 2U> passOneSamplers{{
        {resources.heightEmissionTexture, resources.sampler},
        {resources.albedoTexture, resources.sampler},
    }};
    const SDL_GPUTextureSamplerBinding passTwoSampler{resources.heightRadianceTexture, resources.sampler};

    const auto makeRingUniforms = [&](std::uint32_t ringIndex) noexcept {
        const auto& ring = rings[ringIndex];
        SurfaceClipmapBakeUniforms bakeUniforms{};
        bakeUniforms.surfaceClipmap = uniforms;
        bakeUniforms.ringOriginAndIndex =
            glm::ivec4{static_cast<std::int32_t>(ring.originGridX), static_cast<std::int32_t>(ring.originGridY),
                       static_cast<std::int32_t>(ringIndex), anyRingHasOutgoingRadiance ? 1 : 0};
        bakeUniforms.planetAndSpacingMeters = glm::vec4{
            static_cast<float>(radiusMeters), static_cast<float>(surfaceClipmapTexelSpacingsMeters[ringIndex]),
            static_cast<float>(ring.baseElevationMeters), 1.0f / static_cast<float>(surfaceClipmapResolution)};
        bakeUniforms.localSunDirectionAndIrradiance = localSunDirectionAndIrradiance;
        bakeUniforms.localMoonDirectionAndIrradiance = localMoonDirectionAndIrradiance;
        bakeUniforms.atmosphericShellParameters = atmosphericShellParameters;
        bakeUniforms.atmosphericOptics = atmosphericOptics;
        return bakeUniforms;
    };

    for (std::uint32_t ringIndex = 0U; ringIndex <= highestDirtyRing && ringIndex < surfaceClipmapRingCount;
         ++ringIndex) {
        if (!rings[ringIndex].initialized) {
            continue;
        }
        const SDL_GPUStorageTextureReadWriteBinding radianceOutput{
            resources.heightRadianceTexture, 0U, ringIndex, false, 0U, 0U, 0U};
        SDL_GPUComputePass* passOne = SDL_BeginGPUComputePass(commands, &radianceOutput, 1U, nullptr, 0U);
        if (passOne == nullptr) {
            return false;
        }
        const SurfaceClipmapBakeUniforms bakeUniforms = makeRingUniforms(ringIndex);
        SDL_BindGPUComputePipeline(passOne, resources.outgoingRadiancePipeline);
        SDL_BindGPUComputeSamplers(passOne, 0U, passOneSamplers.data(), static_cast<Uint32>(passOneSamplers.size()));
        SDL_PushGPUComputeUniformData(commands, 0U, &bakeUniforms, sizeof(bakeUniforms));
        SDL_DispatchGPUCompute(passOne, groupCount, groupCount, 1U);
        SDL_EndGPUComputePass(passOne);
    }

    for (std::uint32_t ringIndex = 0U; ringIndex <= highestDirtyRing && ringIndex < surfaceClipmapRingCount;
         ++ringIndex) {
        if (!rings[ringIndex].initialized) {
            continue;
        }
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> outputBindings{{
            {resources.indirectIrradianceTexture, 0U, ringIndex, false, 0U, 0U, 0U},
            {resources.lightingDirectionTexture, 0U, ringIndex, false, 0U, 0U, 0U},
        }};
        SDL_GPUComputePass* passTwo = SDL_BeginGPUComputePass(commands, outputBindings.data(),
                                                              static_cast<Uint32>(outputBindings.size()), nullptr, 0U);
        if (passTwo == nullptr) {
            return false;
        }
        const SurfaceClipmapBakeUniforms bakeUniforms = makeRingUniforms(ringIndex);
        SDL_BindGPUComputePipeline(passTwo, resources.indirectLightingPipeline);
        SDL_BindGPUComputeSamplers(passTwo, 0U, &passTwoSampler, 1U);
        SDL_PushGPUComputeUniformData(commands, 0U, &bakeUniforms, sizeof(bakeUniforms));
        SDL_DispatchGPUCompute(passTwo, groupCount, groupCount, 1U);
        SDL_EndGPUComputePass(passTwo);
    }
    return true;
}

} // namespace derivean::render::world
