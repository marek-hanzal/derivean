#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::terrain::meso_evolution {

// Matches Slang MesoTilePoolUniforms (64 bytes, 4 x 16B std140).
struct alignas(16) MesoTilePoolUniforms {
    // xy = split junction chart meters, z = tileInnerSpanMeters (10000.0), w = tileTotalSpanMeters (12048.0).
    glm::vec4 splitOriginAndSpans{0.0F, 0.0F, 10000.0F, 12048.0F};
    // x = crossBlendHalfWidthMeters (256.0), y = outerFadeWidthMeters (1024.0),
    // z = elevationTexelSpacingMeters, w = activeFlag (1.0 when >= 1 quadrant is valid).
    glm::vec4 blendWidthsSpacingAndActive{256.0F, 1024.0F, 5.885686F, 0.0F};
    // Layer indices [0..3] for [NW, NE, SW, SE]; 0xFFFFFFFFU when unbaked.
    glm::uvec4 quadrantLayerIndices{0xFFFFFFFFU, 0xFFFFFFFFU, 0xFFFFFFFFU, 0xFFFFFFFFU};
    // x = validQuadrantMask (bits 0..3), y = reservedFlags, z = elevationDimension, w = maskDimension.
    glm::uvec4 poolFlagsAndDimensions{0U, 0U, 2048U, 1024U};
};

struct alignas(16) MesoSeedUpsampleUniforms {
    glm::uvec4 dimensionsAndFlags{2048U, 128U, 0U, 0U};
    glm::vec4 domainAndSeedSpans{12048.0F, 12700.0F, 100.0F, 0.0F};
};

struct alignas(16) MesoTileSlotFinalizeUniforms {
    glm::uvec4 modeAndDimensions{0U, 2048U, 2048U, 0U};
    glm::vec4 elevationBiasAndFlags{12000.0F, 0.0F, 0.0F, 0.0F};
};

static_assert(sizeof(MesoTilePoolUniforms) == 64U && alignof(MesoTilePoolUniforms) == 16U);
static_assert(sizeof(MesoSeedUpsampleUniforms) == 32U && alignof(MesoSeedUpsampleUniforms) == 16U);
static_assert(sizeof(MesoTileSlotFinalizeUniforms) == 32U && alignof(MesoTileSlotFinalizeUniforms) == 16U);

} // namespace derivean::terrain::meso_evolution
