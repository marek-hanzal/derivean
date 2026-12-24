#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/schema/GeologicalSurfaceOpticsQuery.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

// Three-dimensional permuted congruential hash (Jarzynski & Olano 2020, JCGT 9(3):21-38; docs/credits.md).
[[nodiscard]] inline std::uint32_t hashMineralNoiseLatticeCell(std::int64_t cellX, std::int64_t cellY,
                                                               std::int64_t cellZ, std::uint64_t seedSalt) noexcept {
    std::uint32_t valueX = static_cast<std::uint32_t>(cellX) ^ static_cast<std::uint32_t>(seedSalt & 0xFFFFFFFFULL);
    std::uint32_t valueY =
        static_cast<std::uint32_t>(cellY) ^ static_cast<std::uint32_t>((seedSalt >> 32U) & 0xFFFFFFFFULL);
    std::uint32_t valueZ =
        static_cast<std::uint32_t>(cellZ) ^ static_cast<std::uint32_t>((seedSalt >> 16U) ^ (seedSalt * 0x9E3779B9ULL));
    valueX = valueX * 1664525U + 1013904223U;
    valueY = valueY * 1664525U + 1013904223U;
    valueZ = valueZ * 1664525U + 1013904223U;
    valueX += valueY * valueZ;
    valueY += valueZ * valueX;
    valueZ += valueX * valueY;
    valueX ^= (valueX >> 16U);
    valueY ^= (valueY >> 16U);
    valueZ ^= (valueZ >> 16U);
    valueX += valueY * valueZ;
    valueY += valueZ * valueX;
    valueZ += valueX * valueY;
    return valueZ;
}

[[nodiscard]] inline double evaluateMineralGradientDot(std::int64_t cellX, std::int64_t cellY, std::int64_t cellZ,
                                                       double offsetX, double offsetY, double offsetZ,
                                                       std::uint64_t seedSalt) noexcept {
    constexpr std::array<std::array<double, 3U>, 16U> perlinUnitGradients{{
        {0.7071067811865475, 0.7071067811865475, 0.0},
        {-0.7071067811865475, 0.7071067811865475, 0.0},
        {0.7071067811865475, -0.7071067811865475, 0.0},
        {-0.7071067811865475, -0.7071067811865475, 0.0},
        {0.7071067811865475, 0.0, 0.7071067811865475},
        {-0.7071067811865475, 0.0, 0.7071067811865475},
        {0.7071067811865475, 0.0, -0.7071067811865475},
        {-0.7071067811865475, 0.0, -0.7071067811865475},
        {0.0, 0.7071067811865475, 0.7071067811865475},
        {0.0, -0.7071067811865475, 0.7071067811865475},
        {0.0, 0.7071067811865475, -0.7071067811865475},
        {0.0, -0.7071067811865475, -0.7071067811865475},
        {0.5773502691896257, 0.5773502691896257, 0.5773502691896257},
        {-0.5773502691896257, 0.5773502691896257, -0.5773502691896257},
        {-0.5773502691896257, -0.5773502691896257, 0.5773502691896257},
        {0.5773502691896257, -0.5773502691896257, -0.5773502691896257},
    }};
    const std::uint32_t gradientIndex = hashMineralNoiseLatticeCell(cellX, cellY, cellZ, seedSalt) & 15U;
    const auto& gradient = perlinUnitGradients[gradientIndex];
    return gradient[0U] * offsetX + gradient[1U] * offsetY + gradient[2U] * offsetZ;
}

// Rebase-invariant C2-continuous 3D quintic gradient noise (Perlin 2002; Jarzynski & Olano 2020; docs/credits.md).
[[nodiscard]] inline double evaluateWorldQuinticGradientNoise(glm::dvec3 worldMeters, double wavelengthMeters,
                                                              std::uint64_t seedSalt) noexcept {
    const double inverseWavelength = 1.0 / std::max(wavelengthMeters, 1.0);
    const double scaledX = worldMeters.x * inverseWavelength;
    const double scaledY = worldMeters.y * inverseWavelength;
    const double scaledZ = worldMeters.z * inverseWavelength;
    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);
    const auto cellX = static_cast<std::int64_t>(floorX);
    const auto cellY = static_cast<std::int64_t>(floorY);
    const auto cellZ = static_cast<std::int64_t>(floorZ);
    const double fractionX = scaledX - floorX;
    const double fractionY = scaledY - floorY;
    const double fractionZ = scaledZ - floorZ;

    const auto quinticFade = [](double value) noexcept -> double {
        return value * value * value * (value * (value * 6.0 - 15.0) + 10.0);
    };
    const double fadeX = quinticFade(fractionX);
    const double fadeY = quinticFade(fractionY);
    const double fadeZ = quinticFade(fractionZ);

    const double dot000 = evaluateMineralGradientDot(cellX, cellY, cellZ, fractionX, fractionY, fractionZ, seedSalt);
    const double dot100 =
        evaluateMineralGradientDot(cellX + 1, cellY, cellZ, fractionX - 1.0, fractionY, fractionZ, seedSalt);
    const double dot010 =
        evaluateMineralGradientDot(cellX, cellY + 1, cellZ, fractionX, fractionY - 1.0, fractionZ, seedSalt);
    const double dot110 =
        evaluateMineralGradientDot(cellX + 1, cellY + 1, cellZ, fractionX - 1.0, fractionY - 1.0, fractionZ, seedSalt);
    const double dot001 =
        evaluateMineralGradientDot(cellX, cellY, cellZ + 1, fractionX, fractionY, fractionZ - 1.0, seedSalt);
    const double dot101 =
        evaluateMineralGradientDot(cellX + 1, cellY, cellZ + 1, fractionX - 1.0, fractionY, fractionZ - 1.0, seedSalt);
    const double dot011 =
        evaluateMineralGradientDot(cellX, cellY + 1, cellZ + 1, fractionX, fractionY - 1.0, fractionZ - 1.0, seedSalt);
    const double dot111 = evaluateMineralGradientDot(cellX + 1, cellY + 1, cellZ + 1, fractionX - 1.0, fractionY - 1.0,
                                                     fractionZ - 1.0, seedSalt);

    const auto linearMix = [](double first, double second, double weight) noexcept -> double {
        return first + weight * (second - first);
    };
    const double bottomX = linearMix(dot000, dot100, fadeX);
    const double topX = linearMix(dot010, dot110, fadeX);
    const double bottomBackX = linearMix(dot001, dot101, fadeX);
    const double topBackX = linearMix(dot011, dot111, fadeX);
    return std::clamp(linearMix(linearMix(bottomX, topX, fadeY), linearMix(bottomBackX, topBackX, fadeY), fadeZ), -1.0,
                      1.0);
}

struct BandLimitedMineralNoiseSample {
    double mineralNoise = 0.0;
    double chromaNoise = 0.0;
    double snowPatchNoise = 0.0;
    double snowPatchVisibility = 0.0;
};

[[nodiscard]] inline BandLimitedMineralNoiseSample evaluateBandLimitedMineralNoise(
    const GeologicalSurfaceOpticsQuery& query) noexcept {
    BandLimitedMineralNoiseSample sample{};
    if (query.isSubmerged && -query.heightAboveWaterlineMeters > deepSubmergedNoiseSkipDepthMeters) {
        return sample;
    }
    const double filterWidth = std::max(0.0, query.filterWidthMeters);
    const double coarseWeight = 1.0 - simulation::math::evaluateSmoothStep(800.0, 2400.0, filterWidth);
    const double fineWeight = 1.0 - simulation::math::evaluateSmoothStep(80.0, 240.0, filterWidth);
    const double patchWeight = 1.0 - simulation::math::evaluateSmoothStep(17.0, 51.0, filterWidth);
    if (!(coarseWeight > 1.0e-4) && !(fineWeight > 1.0e-4) && !(patchWeight > 1.0e-4)) {
        return sample;
    }
    const glm::dvec3 worldMeters = query.surfaceDirectionUnit * std::max(query.planetRadiusMeters, 10'000.0);
    const std::uint64_t seed = query.planetSeed != 0U ? query.planetSeed : 0x47454F4C4F475931ULL;
    const double coarseNoise =
        coarseWeight > 1.0e-4 ? evaluateWorldQuinticGradientNoise(worldMeters, 4000.0, seed ^ 0xA3C59AC3ULL) : 0.0;
    const double fineNoise =
        fineWeight > 1.0e-4 ? evaluateWorldQuinticGradientNoise(worldMeters, 400.0, seed ^ 0x5D1E7F29ULL) : 0.0;
    const double outcropPatchNoise =
        patchWeight > 1.0e-4 ? evaluateWorldQuinticGradientNoise(worldMeters, 85.0, seed ^ 0xC94B2E17ULL) : 0.0;
    sample.mineralNoise = std::clamp(0.42 * coarseWeight * coarseNoise + 0.33 * fineWeight * fineNoise +
                                         0.25 * patchWeight * outcropPatchNoise,
                                     -1.0, 1.0);
    sample.chromaNoise = std::clamp(0.55 * coarseWeight * coarseNoise - 0.45 * patchWeight * outcropPatchNoise +
                                        0.25 * fineWeight * fineNoise,
                                    -1.0, 1.0);
    sample.snowPatchNoise =
        std::clamp(1.35 * (0.55 * patchWeight * outcropPatchNoise + 0.45 * fineWeight * fineNoise), -1.0, 1.0);
    sample.snowPatchVisibility = std::clamp(std::max(patchWeight, 0.65 * fineWeight), 0.0, 1.0);
    return sample;
}

} // namespace derivean::engine::surfaceExplorer::detail
