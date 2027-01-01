#pragma once

#include "procedural-pbr-cache/constant/ProceduralPbrCacheConstants.hpp"

#include <array>
#include <cstddef>
#include <glm/vec4.hpp>

namespace derivean::render::proceduralPbrCache {

// Matches Slang ProceduralPbrCacheUniforms (2080 bytes, std140) pushed to fragment uniform slot 3 in Deferred Shading.
struct alignas(16) ProceduralPbrCacheUniforms {
    // x = activeFlag (1 when baked slots are ready), y = slotCapacity, z = tileResolution, w = mipLevelCount.
    glm::uvec4 cacheStatusAndCounts{0U, proceduralPbrSlotCapacity, proceduralPbrTileResolution,
                                    proceduralPbrMipLevelCount};
    // Per matter class (0..27): x = cacheLayerIndex (<0 invalid), y = inverseTileSpanPerMeter,
    // z = porosity [0..1], w = reliefAmplitude.
    std::array<glm::vec4, proceduralPbrUniformRowCapacity> matterClassSlotAndScale{};
    // Per matter class (0..27): x = albedoContrastAmplitude, y = heightBlendContrast,
    // z = velvetScatterWeight, w = crystalSparkleStrength.
    std::array<glm::vec4, proceduralPbrUniformRowCapacity> matterClassOpticalModulation{};
    // Per matter class (0..27): xyz = mineralogyReferenceTint (linear RGB), w = surfaceRoughnessBase.
    std::array<glm::vec4, proceduralPbrUniformRowCapacity> matterClassMineralogyReferenceTint{};
    // Per matter class (0..27): x = beddingOrientationStrength, y = fineDetailFrequencyScale,
    // z = horizontalReliefRetention, w = stochasticBlendContrast.
    std::array<glm::vec4, proceduralPbrUniformRowCapacity> matterClassSamplingControls{};
    // x = regionalBakedMoistureFraction, yzw = reserved.
    glm::vec4 regionalMoistureAndReserved{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(ProceduralPbrCacheUniforms) == 2080U && alignof(ProceduralPbrCacheUniforms) == 16U);
static_assert(offsetof(ProceduralPbrCacheUniforms, matterClassSlotAndScale) == 16U);
static_assert(offsetof(ProceduralPbrCacheUniforms, matterClassOpticalModulation) == 528U);
static_assert(offsetof(ProceduralPbrCacheUniforms, matterClassMineralogyReferenceTint) == 1040U);
static_assert(offsetof(ProceduralPbrCacheUniforms, matterClassSamplingControls) == 1552U);
static_assert(offsetof(ProceduralPbrCacheUniforms, regionalMoistureAndReserved) == 2064U);

} // namespace derivean::render::proceduralPbrCache
