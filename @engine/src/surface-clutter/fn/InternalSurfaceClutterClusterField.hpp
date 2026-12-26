#pragma once

#include "dual-contouring/fn/InternalRockCleavagePlanes.hpp"
#include "math/fn/Smoothstep.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceClutter::detail {

[[nodiscard]] inline double evaluateQuinticInterpolationWeight(double fraction) noexcept {
    return fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
}

[[nodiscard]] inline double sampleClutterLatticeUnitValue(std::int64_t latticeIndexX, std::int64_t latticeIndexZ,
                                                          std::uint64_t latticeSeed) noexcept {
    std::uint64_t state = latticeSeed ^ (static_cast<std::uint64_t>(latticeIndexX) * 0x9E3779B97F4A7C15ULL);
    static_cast<void>(dualContouring::detail::advanceSplitMix64(state));
    state ^= static_cast<std::uint64_t>(latticeIndexZ) * 0xBF58476D1CE4E5B9ULL;
    return dualContouring::detail::sampleUnitInterval(state);
}

[[nodiscard]] inline double evaluateQuinticValueNoiseTwoDimensional(glm::dvec2 latticeCoordinates,
                                                                    std::uint64_t latticeSeed) noexcept {
    const double floorCoordinateX = std::floor(latticeCoordinates.x);
    const double floorCoordinateZ = std::floor(latticeCoordinates.y);
    const auto cellIndexX = static_cast<std::int64_t>(floorCoordinateX);
    const auto cellIndexZ = static_cast<std::int64_t>(floorCoordinateZ);
    const double weightX = evaluateQuinticInterpolationWeight(latticeCoordinates.x - floorCoordinateX);
    const double weightZ = evaluateQuinticInterpolationWeight(latticeCoordinates.y - floorCoordinateZ);

    const double southWestValue = sampleClutterLatticeUnitValue(cellIndexX, cellIndexZ, latticeSeed);
    const double southEastValue = sampleClutterLatticeUnitValue(cellIndexX + 1, cellIndexZ, latticeSeed);
    const double northWestValue = sampleClutterLatticeUnitValue(cellIndexX, cellIndexZ + 1, latticeSeed);
    const double northEastValue = sampleClutterLatticeUnitValue(cellIndexX + 1, cellIndexZ + 1, latticeSeed);

    const double southBlend = southWestValue + (southEastValue - southWestValue) * weightX;
    const double northBlend = northWestValue + (northEastValue - northWestValue) * weightX;
    return southBlend + (northBlend - southBlend) * weightZ;
}

// Smooth two-octave 2D geological cluster field (72 m boulder fields/talus streaks + rotated 26 m local patches)
// separating dense rock aggregations from natural clearings with zero tile-boundary seams.
[[nodiscard]] inline double evaluateSurfaceClutterClusterField(glm::dvec2 chartPointMeters,
                                                               std::uint64_t planetSeed) noexcept {
    constexpr double primaryWavelengthMeters = 72.0;
    constexpr double secondaryWavelengthMeters = 26.0;
    const std::uint64_t primarySeed = planetSeed ^ 0x243F6A8885A308D3ULL;
    const std::uint64_t secondarySeed = planetSeed ^ 0x13198A2E03707344ULL;

    const double primaryOctave =
        evaluateQuinticValueNoiseTwoDimensional(chartPointMeters / primaryWavelengthMeters, primarySeed);
    const glm::dvec2 rotatedChartPointMeters{
        0.80 * chartPointMeters.x - 0.60 * chartPointMeters.y,
        0.60 * chartPointMeters.x + 0.80 * chartPointMeters.y,
    };
    const double secondaryOctave =
        evaluateQuinticValueNoiseTwoDimensional(rotatedChartPointMeters / secondaryWavelengthMeters, secondarySeed);
    return 0.58 * primaryOctave + 0.42 * secondaryOctave;
}

[[nodiscard]] inline double evaluateClusteredClutterSpawnProbability(double baseProbability, double clusterField,
                                                                     double vegetationCover, double slopeGradient,
                                                                     double exposedBedrock, double talusCover,
                                                                     double talusSignal, double slopeFactor,
                                                                     double snowAttenuation, bool isLushVegetatedMeadow,
                                                                     bool isDeadFlatPlain, bool isMacroTier) noexcept {
    if (isLushVegetatedMeadow) {
        const double meadowClusterPeak = simulation::math::evaluateSmoothStep(0.42, 0.70, clusterField);
        const double meadowReferenceProbability = std::max(baseProbability, isMacroTier ? 0.18 : 0.20);
        const double suppressionScale = isMacroTier ? 0.05 : 0.15;
        const double clusteredProbability =
            meadowReferenceProbability * suppressionScale * (0.12 + 1.30 * meadowClusterPeak * meadowClusterPeak);
        return std::min(clusteredProbability, isMacroTier ? 0.025 : 0.075) * snowAttenuation;
    }

    if (isDeadFlatPlain) {
        const double plainClusterPeak = simulation::math::evaluateSmoothStep(0.46, 0.72, clusterField);
        const double plainSuppressionScale = isMacroTier ? 0.22 : 0.36;
        const double plainClusterMultiplier = 0.04 + 1.70 * plainClusterPeak * plainClusterPeak;
        return std::clamp(baseProbability * plainSuppressionScale * plainClusterMultiplier, 0.0,
                          isMacroTier ? 0.26 : 0.44) *
               snowAttenuation;
    }

    // Smooth vegetation transition above the 0.28 meadow slope ceiling prevents contour-line boulder rings on green
    // hills.
    const double grassySlopeMask = simulation::math::evaluateSmoothStep(0.35, 0.72, vegetationCover) *
                                   (1.0 - simulation::math::evaluateSmoothStep(0.28, 0.52, slopeGradient)) *
                                   (1.0 - simulation::math::evaluateSmoothStep(0.28, 0.55, exposedBedrock)) *
                                   (1.0 - simulation::math::evaluateSmoothStep(0.18, 0.45, talusCover));
    const double vegetationAttenuation = 1.0 - (isMacroTier ? 0.90 : 0.75) * grassySlopeMask;
    const double rockyClusterGate = simulation::math::evaluateSmoothStep(0.34, 0.68, clusterField);
    const double clearingFloor = 0.06 + 0.18 * talusSignal * slopeFactor;
    const double rockyClusterMultiplier = clearingFloor + 1.65 * rockyClusterGate * rockyClusterGate;
    return std::clamp(baseProbability * rockyClusterMultiplier * vegetationAttenuation, 0.0,
                      isMacroTier ? 0.85 : 0.90) *
           snowAttenuation;
}

} // namespace derivean::engine::surfaceClutter::detail
