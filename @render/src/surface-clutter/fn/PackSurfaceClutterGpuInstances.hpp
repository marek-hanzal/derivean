#pragma once

#include "surface-clutter/constant/SurfaceClutterConstants.hpp"
#include "surface-clutter/schema/SurfaceClutterArchetypeAtlas.hpp"
#include "surface-clutter/schema/SurfaceClutterDrawBatch.hpp"
#include "surface-clutter/schema/SurfaceClutterGpuInstance.hpp"
#include "surface-clutter/schema/SurfaceClutterGpuVertex.hpp"
#include "surface-clutter/schema/SurfaceClutterInstance.hpp"
#include "surface-clutter/schema/SurfaceClutterTileData.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/gtc/quaternion.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <memory>
#include <span>
#include <vector>

namespace derivean::render::world {

inline constexpr std::uint32_t surfaceClutterMaximumDrawBatchCount =
    engine::surfaceClutter::surfaceClutterArchetypeCount * engine::surfaceClutter::surfaceClutterLevelOfDetailCount;

// Safe-float tag bits (bit 30 SET, bit 29 CLEAR): IEEE-754 exponent lies strictly in [128, 159] (positive normal
// float).
inline constexpr std::uint32_t surfaceClutterMaterialSafeFloatTagBits = 0x40000000U;
inline constexpr std::uint32_t surfaceClutterAlbedoFiveBitMask = 31U;
inline constexpr std::uint32_t surfaceClutterSnowFourBitMask = 15U;
inline constexpr std::uint32_t surfaceClutterThreeBitMask = 7U;
inline constexpr std::uint32_t surfaceClutterDetailLayerTwoBitMask = 3U;

[[nodiscard]] inline std::uint32_t quantizeClutterGammaSqrtFiveBitChannel(float linearChannel) noexcept {
    const float clamped = std::isfinite(linearChannel) ? std::clamp(linearChannel, 0.0f, 1.0f) : 0.0f;
    return static_cast<std::uint32_t>(std::lround(std::sqrt(clamped) * 31.0f)) & surfaceClutterAlbedoFiveBitMask;
}

[[nodiscard]] inline std::uint32_t quantizeClutterNormalizedFraction(float fraction, float scale,
                                                                     std::uint32_t bitMask) noexcept {
    const float clamped = std::isfinite(fraction) ? std::clamp(fraction, 0.0f, 1.0f) : 0.0f;
    return static_cast<std::uint32_t>(std::lround(clamped * scale)) & bitMask;
}

// Packs 28 payload bits into a strictly finite positive normal IEEE-754 float (bit 30 = 1, bit 29 = 0, bit 28 = 0):
//   bits  0..4 : gamma-sqrt 5-bit red albedo
//   bits  5..9 : gamma-sqrt 5-bit green albedo
//   bits 10..14: gamma-sqrt 5-bit blue albedo
//   bits 15..18: 4-bit snow cover fraction
//   bits 19..21: 3-bit wetness fraction
//   bits 22..23: 2-bit rock detail Texture2DArray layer index [0..3]
//   bits 24..26: 3-bit dust/moss collar fraction
//   bit  27    : collar mode (0 = mineral dust/regolith, 1 = lush moss/turf)
[[nodiscard]] inline float packSurfaceClutterMaterialToSafeFloat(glm::vec3 mineralAlbedoRgb, float snowCoverFraction,
                                                                 float wetnessFraction, std::uint8_t detailLayerIndex,
                                                                 float dustOrMossCollarFraction,
                                                                 std::uint8_t collarMaterialMode) noexcept {
    const std::uint32_t redBits = quantizeClutterGammaSqrtFiveBitChannel(mineralAlbedoRgb.r);
    const std::uint32_t greenBits = quantizeClutterGammaSqrtFiveBitChannel(mineralAlbedoRgb.g);
    const std::uint32_t blueBits = quantizeClutterGammaSqrtFiveBitChannel(mineralAlbedoRgb.b);
    const std::uint32_t snowBits =
        quantizeClutterNormalizedFraction(snowCoverFraction, 15.0f, surfaceClutterSnowFourBitMask);
    const std::uint32_t wetnessBits =
        quantizeClutterNormalizedFraction(wetnessFraction, 7.0f, surfaceClutterThreeBitMask);
    const std::uint32_t layerBits =
        static_cast<std::uint32_t>(std::min<std::uint8_t>(detailLayerIndex, 3U)) & surfaceClutterDetailLayerTwoBitMask;
    const std::uint32_t collarBits =
        quantizeClutterNormalizedFraction(dustOrMossCollarFraction, 7.0f, surfaceClutterThreeBitMask);
    const std::uint32_t collarModeBit = collarMaterialMode != 0U ? 1U : 0U;

    const std::uint32_t packedBits = surfaceClutterMaterialSafeFloatTagBits | redBits | (greenBits << 5U) |
                                     (blueBits << 10U) | (snowBits << 15U) | (wetnessBits << 19U) | (layerBits << 22U) |
                                     (collarBits << 24U) | (collarModeBit << 27U);
    return std::bit_cast<float>(packedBits);
}

[[nodiscard]] inline SurfaceClutterGpuInstance packSurfaceClutterGpuInstance(
    const engine::surfaceClutter::SurfaceClutterInstance& instance) noexcept {
    glm::quat normalizedOrientation = instance.orientationChart;
    const float orientationLength = glm::length(normalizedOrientation);
    if (!(orientationLength > 1.0e-6f) || !std::isfinite(orientationLength)) {
        normalizedOrientation = glm::quat{1.0f, 0.0f, 0.0f, 0.0f};
    } else {
        normalizedOrientation /= orientationLength;
    }
    if (normalizedOrientation.w < 0.0f) {
        normalizedOrientation = -normalizedOrientation;
    }

    const float uniformScaleMeters = (std::isfinite(instance.uniformScaleMeters) && instance.uniformScaleMeters > 0.01f)
                                         ? instance.uniformScaleMeters
                                         : 0.01f;
    const float packedMaterialSafeFloat = packSurfaceClutterMaterialToSafeFloat(
        instance.mineralAlbedoRgb, instance.snowCoverFraction, instance.wetnessFraction, instance.detailLayerIndex,
        instance.dustOrMossCollarFraction, instance.collarMaterialMode);

    return SurfaceClutterGpuInstance{
        .positionAndScale =
            glm::vec4{
                static_cast<float>(instance.chartPositionMeters.x),
                static_cast<float>(instance.chartPositionMeters.y),
                static_cast<float>(instance.chartPositionMeters.z),
                uniformScaleMeters,
            },
        .orientationAndMaterial =
            glm::vec4{
                normalizedOrientation.x,
                normalizedOrientation.y,
                normalizedOrientation.z,
                packedMaterialSafeFloat,
            },
    };
}

[[nodiscard]] inline std::vector<SurfaceClutterGpuVertex> packSurfaceClutterArchetypeVertices(
    std::span<const engine::surfaceClutter::SurfaceClutterArchetypeVertex> vertices) {
    std::vector<SurfaceClutterGpuVertex> packedVertices;
    packedVertices.reserve(vertices.size());
    for (const auto& vertex : vertices) {
        const float normalLength = glm::length(vertex.localNormal);
        const glm::vec3 unitNormal = (std::isfinite(normalLength) && normalLength > 1.0e-6f)
                                         ? (vertex.localNormal / normalLength)
                                         : glm::vec3{0.0f, 1.0f, 0.0f};
        const float basalContact =
            std::isfinite(vertex.basalContactFactor) ? std::clamp(vertex.basalContactFactor, 0.0f, 1.0f) : 1.0f;
        packedVertices.push_back(SurfaceClutterGpuVertex{
            .localPositionAndBasalContact =
                glm::vec4{vertex.localPosition.x, vertex.localPosition.y, vertex.localPosition.z, basalContact},
            .localNormalAndReserved = glm::vec4{unitNormal.x, unitNormal.y, unitNormal.z, 0.0f},
        });
    }
    return packedVertices;
}

[[nodiscard]] inline std::uint32_t resolveSurfaceClutterTileLevelOfDetailIndex(
    const engine::surfaceClutter::SurfaceClutterTileData& tileData, glm::dvec2 bucketCenterChartMeters) noexcept {
    using namespace engine::surfaceClutter;
    const glm::dvec2 tileCenterChartMeters =
        tileData.tileOriginChartMeters + glm::dvec2{0.5 * tileData.tileSizeMeters, 0.5 * tileData.tileSizeMeters};
    const glm::dvec2 horizontalDeltaMeters = tileCenterChartMeters - bucketCenterChartMeters;
    const double distanceSquaredMeters = glm::dot(horizontalDeltaMeters, horizontalDeltaMeters);
    constexpr double levelZeroSquared =
        surfaceClutterLevelOfDetailZeroMaximumDistanceMeters * surfaceClutterLevelOfDetailZeroMaximumDistanceMeters;
    constexpr double levelOneSquared =
        surfaceClutterLevelOfDetailOneMaximumDistanceMeters * surfaceClutterLevelOfDetailOneMaximumDistanceMeters;
    if (distanceSquaredMeters <= levelZeroSquared) {
        return 0U;
    }
    if (distanceSquaredMeters <= levelOneSquared) {
        return 1U;
    }
    return 2U;
}

// Orders buckets by levelOfDetailIndex first (LOD0 -> LOD1 -> LOD2) for natural front-to-back Early-Z occlusion.
[[nodiscard]] inline std::uint32_t computeSurfaceClutterBucketSlot(std::uint32_t archetypeIndex,
                                                                   std::uint32_t levelOfDetailIndex) noexcept {
    return levelOfDetailIndex * engine::surfaceClutter::surfaceClutterArchetypeCount + archetypeIndex;
}

[[nodiscard]] inline std::uint32_t countSurfaceClutterInstancesByBucket(
    std::span<const std::shared_ptr<const engine::surfaceClutter::SurfaceClutterTileData>> residentTiles,
    const engine::surfaceClutter::SurfaceClutterArchetypeAtlas& atlas, glm::dvec2 bucketCenterChartMeters,
    std::array<std::uint32_t, surfaceClutterMaximumDrawBatchCount>& bucketCountsOut) noexcept {
    using namespace engine::surfaceClutter;
    bucketCountsOut.fill(0U);
    std::uint32_t totalInstanceCount = 0U;
    for (const auto& tile : residentTiles) {
        if (!tile || tile->empty()) {
            continue;
        }
        const std::uint32_t levelOfDetailIndex =
            resolveSurfaceClutterTileLevelOfDetailIndex(*tile, bucketCenterChartMeters);
        for (const SurfaceClutterInstance& instance : tile->instances) {
            const std::uint32_t archetypeIndex =
                static_cast<std::uint32_t>(instance.archetypeIndex) % surfaceClutterArchetypeCount;
            if (atlas.slices[archetypeIndex][levelOfDetailIndex].indexCount == 0U) {
                continue;
            }
            ++bucketCountsOut[computeSurfaceClutterBucketSlot(archetypeIndex, levelOfDetailIndex)];
            ++totalInstanceCount;
        }
    }
    return totalInstanceCount;
}

// Stages all resident clutter instances into mapped 32-byte GPU staging memory in <= 48 contiguous (LOD, archetype)
// slices so every draw call binds first_instance = 0 and passes firstInstanceOffset via uniform slot 1.
inline void stageSurfaceClutterInstancesToMappedBuffer(
    std::span<const std::shared_ptr<const engine::surfaceClutter::SurfaceClutterTileData>> residentTiles,
    const engine::surfaceClutter::SurfaceClutterArchetypeAtlas& atlas, glm::dvec2 bucketCenterChartMeters,
    const std::array<std::uint32_t, surfaceClutterMaximumDrawBatchCount>& bucketCounts,
    SurfaceClutterGpuInstance* mappedInstances, std::vector<SurfaceClutterDrawBatch>& drawBatchesOut) {
    using namespace engine::surfaceClutter;
    std::array<std::uint32_t, surfaceClutterMaximumDrawBatchCount> writeOffsets{};
    drawBatchesOut.clear();
    drawBatchesOut.reserve(surfaceClutterMaximumDrawBatchCount);

    std::uint32_t runningInstanceOffset = 0U;
    for (std::uint32_t levelOfDetailIndex = 0U; levelOfDetailIndex < surfaceClutterLevelOfDetailCount;
         ++levelOfDetailIndex) {
        for (std::uint32_t archetypeIndex = 0U; archetypeIndex < surfaceClutterArchetypeCount; ++archetypeIndex) {
            const std::uint32_t bucketSlot = computeSurfaceClutterBucketSlot(archetypeIndex, levelOfDetailIndex);
            const std::uint32_t bucketCount = bucketCounts[bucketSlot];
            writeOffsets[bucketSlot] = runningInstanceOffset;
            if (bucketCount == 0U) {
                continue;
            }
            const SurfaceClutterArchetypeLevelSlice& slice = atlas.slices[archetypeIndex][levelOfDetailIndex];
            drawBatchesOut.push_back(SurfaceClutterDrawBatch{
                .archetypeIndex = archetypeIndex,
                .levelOfDetailIndex = levelOfDetailIndex,
                .baseVertex = slice.baseVertex,
                .firstIndex = slice.firstIndex,
                .indexCount = slice.indexCount,
                .firstInstance = runningInstanceOffset,
                .instanceCount = bucketCount,
            });
            runningInstanceOffset += bucketCount;
        }
    }

    for (const auto& tile : residentTiles) {
        if (!tile || tile->empty()) {
            continue;
        }
        const std::uint32_t levelOfDetailIndex =
            resolveSurfaceClutterTileLevelOfDetailIndex(*tile, bucketCenterChartMeters);
        for (const SurfaceClutterInstance& instance : tile->instances) {
            const std::uint32_t archetypeIndex =
                static_cast<std::uint32_t>(instance.archetypeIndex) % surfaceClutterArchetypeCount;
            if (atlas.slices[archetypeIndex][levelOfDetailIndex].indexCount == 0U) {
                continue;
            }
            const std::uint32_t bucketSlot = computeSurfaceClutterBucketSlot(archetypeIndex, levelOfDetailIndex);
            mappedInstances[writeOffsets[bucketSlot]++] = packSurfaceClutterGpuInstance(instance);
        }
    }
}

} // namespace derivean::render::world
