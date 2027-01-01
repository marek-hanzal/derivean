#pragma once

#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::proceduralPbrCache {

// Matches Slang ProceduralPbrBakeUniforms (96 bytes, 6 x 16B std140) consumed by BakeProceduralPbrSurfaceTile.comp.
struct alignas(16) ProceduralPbrBakeUniforms {
    // x = grainSizeMeters, y = beddingFrequencyPerMeter, z = fractureDensity, w = surfaceRoughnessBase.
    glm::vec4 grainBeddingFractureRoughness{0.08f, 0.0f, 0.25f, 0.84f};
    // x = porosity, y = weatheringAge, z = organicLitterFraction, w = directionalDriftStrength.
    glm::vec4 porosityWeatheringOrganicDrift{0.25f, 0.35f, 0.0f, 0.0f};
    // xyz = mineralogyTint (linear RGB), w = reliefAmplitude.
    glm::vec4 mineralogyTintAndRelief{0.28f, 0.28f, 0.28f, 0.38f};
    // x = albedoContrastAmplitude, y = tileWorldSpanMeters, z = moistureFraction, w = crystalSparkleStrength.
    glm::vec4 contrastSpanMoistureSparkle{0.16f, 2.4f, 0.0f, 0.0f};
    // x = crystallineMosaicStrength, y = clastPackingStrength, z = polygonalShrinkageStrength, w =
    // vesicularPoreStrength.
    glm::vec4 microstructureGeneratorWeights{0.0f, 0.0f, 0.0f, 0.0f};
    // x = patternSeed, y = tileResolution, z = mipTwoExtent, w = reserved.
    glm::uvec4 seedAndDimensions{1U, 512U, 128U, 0U};
};

static_assert(sizeof(ProceduralPbrBakeUniforms) == 96U && alignof(ProceduralPbrBakeUniforms) == 16U);
static_assert(offsetof(ProceduralPbrBakeUniforms, porosityWeatheringOrganicDrift) == 16U);
static_assert(offsetof(ProceduralPbrBakeUniforms, mineralogyTintAndRelief) == 32U);
static_assert(offsetof(ProceduralPbrBakeUniforms, contrastSpanMoistureSparkle) == 48U);
static_assert(offsetof(ProceduralPbrBakeUniforms, microstructureGeneratorWeights) == 64U);
static_assert(offsetof(ProceduralPbrBakeUniforms, seedAndDimensions) == 80U);

} // namespace derivean::render::proceduralPbrCache
