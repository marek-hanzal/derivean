#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::regionalCrustCascade {

[[nodiscard]] inline float evaluateBicubicKernel(float value0, float value1, float value2, float value3,
                                                 float fraction) noexcept {
    const float fractionSquared = fraction * fraction;
    const float fractionCubed = fractionSquared * fraction;
    return 0.5f * ((2.0f * value1) + (-value0 + value2) * fraction +
                   (2.0f * value0 - 5.0f * value1 + 4.0f * value2 - value3) * fractionSquared +
                   (-value0 + 3.0f * value1 - 3.0f * value2 + value3) * fractionCubed);
}

// Fast O(1) continuous readout from a solved 304 x 304 Stage A or Stage B tile at exact face coordinates (u, v).
// Uses C^1 Catmull-Rom bicubic interpolation for elevation (eliminating 16 m / 256 m bilinear grid facets!) and
// positivity-preserving bilinear interpolation for damage, talus, exhumation, competence, and ejecta fields.
[[nodiscard]] inline RegionalCrustTileSample sampleRegionalCrustTile(const RegionalCrustTile& tile, double coordinateU,
                                                                     double coordinateV) noexcept {
    RegionalCrustTileSample sample{};
    if (tile.faceGridResolution == 0U || tile.elevationMeters.size() != regionalTileTotalCellCount) {
        return sample;
    }
    sample.valid = true;
    sample.isTriviallyFlat = tile.isTriviallyFlat;
    if (tile.isTriviallyFlat) {
        sample.elevationMeters = static_cast<double>(tile.minimumElevationMeters);
        return sample;
    }

    const double coreDouble = static_cast<double>(tile.coreSideCells);
    const double haloDouble = static_cast<double>(tile.haloCells);
    const double scaledU = 0.5 * (coordinateU + 1.0) * static_cast<double>(tile.faceGridResolution);
    const double scaledV = 0.5 * (coordinateV + 1.0) * static_cast<double>(tile.faceGridResolution);
    const double localGridX = (scaledU - static_cast<double>(tile.key.tileX)) * coreDouble + haloDouble - 0.5;
    const double localGridY = (scaledV - static_cast<double>(tile.key.tileY)) * coreDouble + haloDouble - 0.5;

    constexpr int side = static_cast<int>(regionalTileTotalSideCells);
    constexpr int maxIndex = side - 1;
    const int baseX = static_cast<int>(std::floor(localGridX));
    const int baseY = static_cast<int>(std::floor(localGridY));
    const float fractionX = static_cast<float>(localGridX - static_cast<double>(baseX));
    const float fractionY = static_cast<float>(localGridY - static_cast<double>(baseY));

    // Catmull-Rom bicubic interpolation for elevation (strictly within uncontaminated [22..281] zone).
    std::array<float, 4U> bicubicRows{};
    for (int offsetY = -1; offsetY <= 2; ++offsetY) {
        const std::size_t rowOffset = static_cast<std::size_t>(std::clamp(baseY + offsetY, 0, maxIndex)) * side;
        const float value0 =
            tile.elevationMeters[rowOffset + static_cast<std::size_t>(std::clamp(baseX - 1, 0, maxIndex))];
        const float value1 = tile.elevationMeters[rowOffset + static_cast<std::size_t>(std::clamp(baseX, 0, maxIndex))];
        const float value2 =
            tile.elevationMeters[rowOffset + static_cast<std::size_t>(std::clamp(baseX + 1, 0, maxIndex))];
        const float value3 =
            tile.elevationMeters[rowOffset + static_cast<std::size_t>(std::clamp(baseX + 2, 0, maxIndex))];
        bicubicRows[static_cast<std::size_t>(offsetY + 1)] =
            evaluateBicubicKernel(value0, value1, value2, value3, fractionX);
    }
    sample.elevationMeters = static_cast<double>(
        evaluateBicubicKernel(bicubicRows[0U], bicubicRows[1U], bicubicRows[2U], bicubicRows[3U], fractionY));

    const int clampedX0 = std::clamp(baseX, 0, maxIndex);
    const int clampedY0 = std::clamp(baseY, 0, maxIndex);
    const int clampedX1 = std::min(clampedX0 + 1, maxIndex);
    const int clampedY1 = std::min(clampedY0 + 1, maxIndex);
    const float clampedFractionX = std::clamp(fractionX, 0.0f, 1.0f);
    const float clampedFractionY = std::clamp(fractionY, 0.0f, 1.0f);
    const std::size_t row0 = static_cast<std::size_t>(clampedY0) * side;
    const std::size_t row1 = static_cast<std::size_t>(clampedY1) * side;
    const std::size_t index00 = row0 + static_cast<std::size_t>(clampedX0);
    const std::size_t index10 = row0 + static_cast<std::size_t>(clampedX1);
    const std::size_t index01 = row1 + static_cast<std::size_t>(clampedX0);
    const std::size_t index11 = row1 + static_cast<std::size_t>(clampedX1);
    const float weight00 = (1.0f - clampedFractionX) * (1.0f - clampedFractionY);
    const float weight10 = clampedFractionX * (1.0f - clampedFractionY);
    const float weight01 = (1.0f - clampedFractionX) * clampedFractionY;
    const float weight11 = clampedFractionX * clampedFractionY;

    const auto bilinearRead = [&](const std::vector<float>& grid) noexcept {
        return weight00 * grid[index00] + weight10 * grid[index10] + weight01 * grid[index01] +
               weight11 * grid[index11];
    };
    sample.rockDamage = std::clamp(bilinearRead(tile.rockDamage), 0.0f, 1.0f);
    sample.talusThicknessMeters = std::max(0.0f, bilinearRead(tile.talusThicknessMeters));
    sample.exhumationDepthMeters = std::max(0.0f, bilinearRead(tile.exhumationDepthMeters));
    sample.caprockCompetence = std::clamp(bilinearRead(tile.caprockCompetence), 0.10f, 1.0f);
    if (tile.hasAnyEjecta) {
        sample.ejectaOpacity = std::clamp(bilinearRead(tile.ejectaOpacity), 0.0f, 1.0f);
        sample.ejectaExhumationDepthMeters = std::max(0.0f, bilinearRead(tile.ejectaExhumationDepthMeters));
    }
    if (tile.hasActiveFluidConduit && tile.radiantTemperatureOverrideKelvin.size() == regionalTileTotalCellCount) {
        sample.radiantTemperatureOverrideKelvin = std::max(0.0f, bilinearRead(tile.radiantTemperatureOverrideKelvin));
    }
    return sample;
}

[[nodiscard]] inline RegionalCrustTileSample blendRegionalCrustTileSamples(const RegionalCrustTileSample& first,
                                                                           const RegionalCrustTileSample& second,
                                                                           double secondWeight) noexcept {
    const double weightB = std::clamp(secondWeight, 0.0, 1.0);
    const double weightA = 1.0 - weightB;
    const float floatA = static_cast<float>(weightA);
    const float floatB = static_cast<float>(weightB);
    return RegionalCrustTileSample{
        .elevationMeters = weightA * first.elevationMeters + weightB * second.elevationMeters,
        .rockDamage = floatA * first.rockDamage + floatB * second.rockDamage,
        .talusThicknessMeters = floatA * first.talusThicknessMeters + floatB * second.talusThicknessMeters,
        .exhumationDepthMeters = floatA * first.exhumationDepthMeters + floatB * second.exhumationDepthMeters,
        .caprockCompetence = floatA * first.caprockCompetence + floatB * second.caprockCompetence,
        .ejectaOpacity = floatA * first.ejectaOpacity + floatB * second.ejectaOpacity,
        .ejectaExhumationDepthMeters =
            floatA * first.ejectaExhumationDepthMeters + floatB * second.ejectaExhumationDepthMeters,
        .radiantTemperatureOverrideKelvin =
            floatA * first.radiantTemperatureOverrideKelvin + floatB * second.radiantTemperatureOverrideKelvin,
        .valid = first.valid || second.valid,
        .isTriviallyFlat = first.isTriviallyFlat && second.isTriviallyFlat,
    };
}

} // namespace derivean::engine::regionalCrustCascade
