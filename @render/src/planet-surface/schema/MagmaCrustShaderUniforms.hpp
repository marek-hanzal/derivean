#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Double-precision pre-split lattice anchor for one cascade scale of EvaluateMagmaCrustVoronoi so fragment shaders
// achieve sub-millimeter alignment with CPU Voronoi plates anywhere on a 6,371 km sphere without float64 GPU ops.
struct alignas(16) MagmaCrustScaleOriginUniforms {
    glm::ivec4 baseCellAndReserved{};
    glm::vec4 baseFractionAndCellSizeMeters{};
    glm::ivec4 coarseNoiseCellAndReserved{};
    glm::vec4 coarseNoiseFractionAndInversePeriod{};
    glm::ivec4 fineNoiseCellAndReserved{};
    glm::vec4 fineNoiseFractionAndInversePeriod{};
    glm::ivec4 microNoiseCellAndReserved{};
    glm::vec4 microNoiseFractionAndInversePeriod{};
    // x: baseRiftHalfWidthMeters, y: cyclePeriodSeconds, z: reliefAmplitudeMeters, w: minimumVisibleFilterMeters.
    glm::vec4 scaleDescriptorParameters{};
    // x: riftCombineWeight, y: founderingAndAgeWeight, z: reliefCombineWeight, w: reserved.
    glm::vec4 combineWeightsAndReserved{};
    // x: low 32 bits of (baseSeed ^ seedSalt), y: high 32 bits, zw: reserved.
    glm::uvec4 scaleSeedLowHighAndReserved{};
};

static_assert(sizeof(MagmaCrustScaleOriginUniforms) == 176U);

// Fragment-stage uniform block (slot 2) driving per-pixel authoritative melt-crust evaluation across all 4 cascade
// scales. Strictly inactive (stateParameters.x == 0.0) on cooled worlds with zero shader overhead.
struct alignas(16) MagmaCrustShaderUniforms {
    // x: active (> 0.5), y: elapsedSeconds, z: solidusTemperatureKelvin, w: liquidusTemperatureKelvin.
    glm::vec4 stateParameters{};
    // xyz: double-precision projectSurfaceChart(anchorChart, radius), w: resolved planetRadiusMeters.
    glm::vec4 anchorSurfaceChartAndRadius{};
    // x: superheatedMeltoutStartKelvin, y: superheatedMeltoutCompleteKelvin, zw: reserved.
    glm::vec4 meltoutBoundsKelvinAndReserved{};
    MagmaCrustScaleOriginUniforms scales[4]{};
};

static_assert(sizeof(MagmaCrustShaderUniforms) == 752U);

} // namespace derivean::render::world
