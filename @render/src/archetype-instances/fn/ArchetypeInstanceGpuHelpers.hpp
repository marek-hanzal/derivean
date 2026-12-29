#pragma once

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/schema/ArchetypeInstanceDrawBucket.hpp"
#include "archetype-instances/schema/ArchetypeInstanceGpuRecord.hpp"
#include "archetype-instances/schema/CompiledTileArchetypeInstances.hpp"
#include "archetype-instances/service/ArchetypeInstanceRenderer.hpp"
#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <span>

namespace derivean::render::archetypeInstances::detail {

[[nodiscard]] inline std::uint32_t planCategoryInstanceBuckets(
    std::span<const CompiledTileArchetypeInstances* const> cameraVisibleTiles,
    std::span<const CompiledTileArchetypeInstances* const> shadowOnlyTiles,
    std::array<ArchetypeInstanceDrawBucket, archetypeInstanceCategoryCount>& bucketsOut) noexcept {
    std::array<std::uint32_t, archetypeInstanceCategoryCount> cameraCounts{};
    std::array<std::uint32_t, archetypeInstanceCategoryCount> shadowOnlyCounts{};
    for (const CompiledTileArchetypeInstances* tileInstances : cameraVisibleTiles) {
        if (tileInstances == nullptr || tileInstances->empty()) {
            continue;
        }
        for (std::size_t categoryIndex = 0U; categoryIndex < archetypeInstanceCategoryCount; ++categoryIndex) {
            cameraCounts[categoryIndex] += tileInstances->categoryCounts[categoryIndex];
        }
    }
    for (const CompiledTileArchetypeInstances* tileInstances : shadowOnlyTiles) {
        if (tileInstances == nullptr || tileInstances->empty()) {
            continue;
        }
        for (std::size_t categoryIndex = 0U; categoryIndex < archetypeInstanceCategoryCount; ++categoryIndex) {
            const std::uint16_t categoryCode =
                resolveArchetypeInstanceCategoryCode(static_cast<std::uint32_t>(categoryIndex));
            if (isArchetypeInstanceShadowCasterCategory(categoryCode)) {
                shadowOnlyCounts[categoryIndex] += tileInstances->categoryCounts[categoryIndex];
            }
        }
    }

    std::uint32_t totalRecordCount = 0U;
    for (std::size_t categoryIndex = 0U; categoryIndex < archetypeInstanceCategoryCount; ++categoryIndex) {
        const std::uint32_t remainingCapacity = archetypeInstanceMaximumRecordCapacity > totalRecordCount
                                                    ? (archetypeInstanceMaximumRecordCapacity - totalRecordCount)
                                                    : 0U;
        const std::uint32_t cappedCamera = std::min(cameraCounts[categoryIndex], remainingCapacity);
        const std::uint32_t cappedShadowOnly =
            std::min(shadowOnlyCounts[categoryIndex], remainingCapacity - cappedCamera);
        bucketsOut[categoryIndex] = ArchetypeInstanceDrawBucket{
            .firstInstance = totalRecordCount,
            .cameraInstanceCount = cappedCamera,
            .shadowOnlyInstanceCount = cappedShadowOnly,
            .categoryCode = resolveArchetypeInstanceCategoryCode(static_cast<std::uint32_t>(categoryIndex)),
        };
        totalRecordCount += cappedCamera + cappedShadowOnly;
    }
    return totalRecordCount;
}

inline void copyBucketedTileInstancesToStaging(
    std::span<const CompiledTileArchetypeInstances* const> cameraVisibleTiles,
    std::span<const CompiledTileArchetypeInstances* const> shadowOnlyTiles,
    const std::array<ArchetypeInstanceDrawBucket, archetypeInstanceCategoryCount>& buckets,
    ArchetypeInstanceGpuRecord* destinationRecords) noexcept {
    for (std::size_t categoryIndex = 0U; categoryIndex < archetypeInstanceCategoryCount; ++categoryIndex) {
        const ArchetypeInstanceDrawBucket& bucket = buckets[categoryIndex];
        std::uint32_t cameraWritten = 0U;
        for (const CompiledTileArchetypeInstances* tileInstances : cameraVisibleTiles) {
            if (tileInstances == nullptr || cameraWritten >= bucket.cameraInstanceCount) {
                continue;
            }
            const std::uint32_t tileCount = tileInstances->categoryCounts[categoryIndex];
            if (tileCount == 0U) {
                continue;
            }
            const std::uint32_t copyCount = std::min(tileCount, bucket.cameraInstanceCount - cameraWritten);
            std::memcpy(destinationRecords + bucket.firstInstance + cameraWritten,
                        tileInstances->records.data() + tileInstances->categoryOffsets[categoryIndex],
                        static_cast<std::size_t>(copyCount) * sizeof(ArchetypeInstanceGpuRecord));
            cameraWritten += copyCount;
        }
        std::uint32_t shadowWritten = 0U;
        for (const CompiledTileArchetypeInstances* tileInstances : shadowOnlyTiles) {
            if (tileInstances == nullptr || shadowWritten >= bucket.shadowOnlyInstanceCount) {
                continue;
            }
            const std::uint32_t tileCount = tileInstances->categoryCounts[categoryIndex];
            if (tileCount == 0U) {
                continue;
            }
            const std::uint32_t copyCount = std::min(tileCount, bucket.shadowOnlyInstanceCount - shadowWritten);
            std::memcpy(destinationRecords + bucket.firstInstance + bucket.cameraInstanceCount + shadowWritten,
                        tileInstances->records.data() + tileInstances->categoryOffsets[categoryIndex],
                        static_cast<std::size_t>(copyCount) * sizeof(ArchetypeInstanceGpuRecord));
            shadowWritten += copyCount;
        }
    }
}

inline void bindArchetypeInstanceFragmentResources(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const world::AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
    const world::CascadeShadowShaderUniforms& cascadeShadowUniforms,
    const world::SurfaceLightingClipmap* surfaceClipmap,
    const world::VolumetricCloudNoiseTextures* volumetricCloudNoise,
    const world::AtmosphereLookupTextures* atmosphereLookupTextures,
    const world::CascadeShadowRenderer* cascadeShadowRenderer,
    const world::ScreenSpaceAmbientOcclusion* screenSpaceOcclusion,
    const ArchetypeInstanceFragmentFallbacks& fallbacks) noexcept {
    if (surfaceClipmap != nullptr) {
        surfaceClipmap->bind(renderPass);
    } else if (fallbacks.fallbackTexture2dArray != nullptr && fallbacks.linearClampSampler != nullptr) {
        const std::array<SDL_GPUTextureSamplerBinding, 3U> clipmapFallbacks{{
            {fallbacks.fallbackTexture2dArray, fallbacks.linearClampSampler},
            {fallbacks.fallbackTexture2dArray, fallbacks.linearClampSampler},
            {fallbacks.fallbackTexture2dArray, fallbacks.linearClampSampler},
        }};
        SDL_BindGPUFragmentSamplers(renderPass, 0U, clipmapFallbacks.data(), 3U);
    }
    if (volumetricCloudNoise != nullptr) {
        volumetricCloudNoise->bind(renderPass, 3U);
    } else if (fallbacks.fallbackTexture3d != nullptr && fallbacks.linearClampSampler != nullptr) {
        const std::array<SDL_GPUTextureSamplerBinding, 2U> cloudFallbacks{{
            {fallbacks.fallbackTexture3d, fallbacks.linearClampSampler},
            {fallbacks.fallbackTexture3d, fallbacks.linearClampSampler},
        }};
        SDL_BindGPUFragmentSamplers(renderPass, 3U, cloudFallbacks.data(), 2U);
    }
    if (atmosphereLookupTextures != nullptr) {
        atmosphereLookupTextures->bind(renderPass, 5U);
    } else if (fallbacks.fallbackTexture3d != nullptr && fallbacks.fallbackTexture2d != nullptr &&
               fallbacks.linearClampSampler != nullptr) {
        const std::array<SDL_GPUTextureSamplerBinding, 3U> atmosphereFallbacks{{
            {fallbacks.fallbackTexture3d, fallbacks.linearClampSampler},
            {fallbacks.fallbackTexture3d, fallbacks.linearClampSampler},
            {fallbacks.fallbackTexture2d, fallbacks.linearClampSampler},
        }};
        SDL_BindGPUFragmentSamplers(renderPass, 5U, atmosphereFallbacks.data(), 3U);
    }
    if (cascadeShadowRenderer != nullptr) {
        cascadeShadowRenderer->bindShadowMap(renderPass, 8U);
    } else if (fallbacks.fallbackTexture2dArray != nullptr && fallbacks.nearestClampSampler != nullptr) {
        const SDL_GPUTextureSamplerBinding shadowFallback{fallbacks.fallbackTexture2dArray,
                                                          fallbacks.nearestClampSampler};
        SDL_BindGPUFragmentSamplers(renderPass, 8U, &shadowFallback, 1U);
    }
    if (screenSpaceOcclusion != nullptr) {
        screenSpaceOcclusion->bind(renderPass, 9U);
    } else if (fallbacks.fallbackTexture2d != nullptr && fallbacks.linearClampSampler != nullptr) {
        const SDL_GPUTextureSamplerBinding occlusionFallback{fallbacks.fallbackTexture2d, fallbacks.linearClampSampler};
        SDL_BindGPUFragmentSamplers(renderPass, 9U, &occlusionFallback, 1U);
    }

    const world::AtmosphereLookupSamplingUniforms resolvedLookup =
        atmosphereLookupUniforms != nullptr ? *atmosphereLookupUniforms : world::AtmosphereLookupSamplingUniforms{};
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &resolvedLookup, sizeof(resolvedLookup));
    SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &cascadeShadowUniforms, sizeof(cascadeShadowUniforms));
}

[[nodiscard]] inline bool isShadowCascadeBeyondInstanceRange(const glm::mat4& lightViewProjection) noexcept {
    const glm::vec3 rowZero{lightViewProjection[0][0], lightViewProjection[1][0], lightViewProjection[2][0]};
    const float rowZeroLength = glm::length(rowZero);
    return rowZeroLength > 1.0e-7f &&
           (1.0f / rowZeroLength) > archetypeInstanceMaximumShadowCascadeBoundingRadiusMeters;
}

inline void summarizeActiveInstanceDrawCounts(
    const std::array<ArchetypeInstanceDrawBucket, archetypeInstanceCategoryCount>& buckets,
    const std::array<ArchetypeInstanceMeshRange, archetypeInstanceCategoryCount>& meshRanges,
    std::size_t& cameraTotalOut, std::size_t& cameraSolidOut, std::size_t& shadowCastingOut,
    std::size_t& activeDrawCallsOut, std::size_t& activeTrianglesOut) noexcept {
    cameraTotalOut = cameraSolidOut = shadowCastingOut = activeDrawCallsOut = activeTrianglesOut = 0U;
    for (std::size_t categoryIndex = 0U; categoryIndex < archetypeInstanceCategoryCount; ++categoryIndex) {
        const ArchetypeInstanceDrawBucket& bucket = buckets[categoryIndex];
        const ArchetypeInstanceMeshRange& meshRange = meshRanges[categoryIndex];
        cameraTotalOut += bucket.cameraInstanceCount;
        if (isArchetypeInstanceShadowCasterCategory(bucket.categoryCode)) {
            cameraSolidOut += bucket.cameraInstanceCount;
            shadowCastingOut += bucket.totalShadowInstanceCount();
        }
        if (bucket.cameraInstanceCount > 0U && meshRange.indexCount >= 3U) {
            ++activeDrawCallsOut;
            activeTrianglesOut += static_cast<std::size_t>(bucket.cameraInstanceCount) *
                                  (static_cast<std::size_t>(meshRange.indexCount) / 3U);
        }
    }
}

} // namespace derivean::render::archetypeInstances::detail
