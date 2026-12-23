#pragma once

#include "math/fn/Smoothstep.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnHydrosphere::detail {

inline constexpr std::size_t oceanWaveCubeFaceCount = 6U;
inline constexpr std::size_t maximumActiveOceanWaveFaces = 3U;

// Mean conformal stereographic scale factor over a cube face (ranges [1.0, 1.268] from center to corner) so physical
// wave wavelengths remain isotropic and accurate within +/-13% across the entire sphere with zero polar singularities.
inline constexpr double stereographicCubeFaceMeanScale = 1.12;
inline constexpr double cubeFaceBlendCosineMargin = 0.08;

struct OceanWaveCubeFaceBasis {
    core::Vector3Double normalUnit{};
    core::Vector3Double horizontalTangentUnit{};
    core::Vector3Double verticalTangentUnit{};
};

inline constexpr std::array<OceanWaveCubeFaceBasis, oceanWaveCubeFaceCount> oceanWaveCubeFaceBases{{
    {{1.0, 0.0, 0.0}, {0.0, 0.0, -1.0}, {0.0, 1.0, 0.0}},
    {{-1.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, 1.0, 0.0}},
    {{0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 0.0, -1.0}},
    {{0.0, -1.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 0.0, 1.0}},
    {{0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}},
    {{0.0, 0.0, -1.0}, {-1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}},
}};

struct OceanWaveCubeFaceProjection {
    std::size_t faceIndex = 0U;
    double blendWeight = 0.0;
    double horizontalCoordinateMeters = 0.0;
    double verticalCoordinateMeters = 0.0;
    double windAngleRadians = 0.0;
};

struct OceanWaveCubeFaceEvaluationSet {
    std::array<OceanWaveCubeFaceProjection, maximumActiveOceanWaveFaces> faces{};
    std::size_t activeFaceCount = 0U;
};

[[nodiscard]] inline core::Vector3Double computeOrthogonalTangentWindUnit(
    const core::Vector3Double& surfaceDirectionUnit, const core::Vector3Double& dominantWaveDirectionUnit) noexcept {
    const bool windIsFinite = std::isfinite(dominantWaveDirectionUnit.coordinateX) &&
                              std::isfinite(dominantWaveDirectionUnit.coordinateY) &&
                              std::isfinite(dominantWaveDirectionUnit.coordinateZ);
    if (windIsFinite) {
        const double normalComponent = core::computeDotProduct(dominantWaveDirectionUnit, surfaceDirectionUnit);
        const core::Vector3Double tangentWind =
            core::subtractVectors(dominantWaveDirectionUnit, core::scaleVector(surfaceDirectionUnit, normalComponent));
        const double tangentLengthSquared = core::computeDotProduct(tangentWind, tangentWind);
        if (tangentLengthSquared > 1.0e-12) {
            const double inverseLength =
                std::abs(tangentLengthSquared - 1.0) < 1.0e-12 ? 1.0 : (1.0 / std::sqrt(tangentLengthSquared));
            return core::scaleVector(tangentWind, inverseLength);
        }
    }
    const core::Vector3Double referenceAxis = std::abs(surfaceDirectionUnit.coordinateY) < 0.9
                                                  ? core::Vector3Double{0.0, 1.0, 0.0}
                                                  : core::Vector3Double{1.0, 0.0, 0.0};
    return core::normalizeVector(core::computeCrossProduct(referenceAxis, surfaceDirectionUnit));
}

// Conformal stereographic projection onto active cube faces with C^1-smooth variance-preserving weights (sum W_f^2 = 1)
// and exact conformal pushforward of the local tangent wind vector.
[[nodiscard]] inline OceanWaveCubeFaceEvaluationSet projectSpherePointToOceanWaveCubeFaces(
    const core::Vector3Double& rawSurfaceDirection, const core::Vector3Double& dominantWaveDirectionUnit,
    double planetRadiusMeters) noexcept {
    OceanWaveCubeFaceEvaluationSet result{};
    const double lengthSquared = core::computeDotProduct(rawSurfaceDirection, rawSurfaceDirection);
    if (!(lengthSquared > 1.0e-18) || !std::isfinite(lengthSquared)) {
        return result;
    }
    const core::Vector3Double surfaceDirectionUnit =
        std::abs(lengthSquared - 1.0) < 1.0e-12
            ? rawSurfaceDirection
            : core::scaleVector(rawSurfaceDirection, 1.0 / std::sqrt(lengthSquared));
    const core::Vector3Double tangentWindUnit =
        computeOrthogonalTangentWindUnit(surfaceDirectionUnit, dominantWaveDirectionUnit);

    // Only the three non-negative-cosine faces along +/-X, +/-Y, +/-Z can ever participate in the blend.
    const std::array<std::size_t, maximumActiveOceanWaveFaces> candidateFaceIndices{
        surfaceDirectionUnit.coordinateX >= 0.0 ? 0U : 1U,
        surfaceDirectionUnit.coordinateY >= 0.0 ? 2U : 3U,
        surfaceDirectionUnit.coordinateZ >= 0.0 ? 4U : 5U,
    };
    const std::array<double, maximumActiveOceanWaveFaces> candidateCosines{
        std::abs(surfaceDirectionUnit.coordinateX),
        std::abs(surfaceDirectionUnit.coordinateY),
        std::abs(surfaceDirectionUnit.coordinateZ),
    };
    const double maximumNormalCosine =
        std::max(candidateCosines[0U], std::max(candidateCosines[1U], candidateCosines[2U]));
    const double blendThresholdCosine = maximumNormalCosine - cubeFaceBlendCosineMargin;
    const double scaledRadiusMeters = (2.0 * planetRadiusMeters) / stereographicCubeFaceMeanScale;

    double squaredWeightSum = 0.0;
    for (std::size_t candidateSlot = 0U; candidateSlot < maximumActiveOceanWaveFaces; ++candidateSlot) {
        const double normalCosine = candidateCosines[candidateSlot];
        if (normalCosine <= blendThresholdCosine || !(normalCosine > 0.0)) {
            continue;
        }
        const double rawWeight =
            normalCosine >= maximumNormalCosine
                ? 1.0
                : math::evaluateSmoothStep(blendThresholdCosine, maximumNormalCosine, normalCosine);
        if (!(rawWeight > 0.0)) {
            continue;
        }
        const std::size_t faceIndex = candidateFaceIndices[candidateSlot];
        const OceanWaveCubeFaceBasis& basis = oceanWaveCubeFaceBases[faceIndex];
        const double horizontalProjection = core::computeDotProduct(surfaceDirectionUnit, basis.horizontalTangentUnit);
        const double verticalProjection = core::computeDotProduct(surfaceDirectionUnit, basis.verticalTangentUnit);
        const double inverseDenominator = 1.0 / (1.0 + normalCosine);

        // Exact stereographic differential pushforward: preserves angles and unit length for every tangent vector.
        const double windHorizontalDot = core::computeDotProduct(tangentWindUnit, basis.horizontalTangentUnit);
        const double windVerticalDot = core::computeDotProduct(tangentWindUnit, basis.verticalTangentUnit);
        const double windNormalDot = core::computeDotProduct(tangentWindUnit, basis.normalUnit);
        const double pushedWindHorizontal =
            windHorizontalDot - (horizontalProjection * inverseDenominator) * windNormalDot;
        const double pushedWindVertical = windVerticalDot - (verticalProjection * inverseDenominator) * windNormalDot;

        result.faces[result.activeFaceCount] = OceanWaveCubeFaceProjection{
            .faceIndex = faceIndex,
            .blendWeight = rawWeight,
            .horizontalCoordinateMeters = scaledRadiusMeters * horizontalProjection * inverseDenominator,
            .verticalCoordinateMeters = scaledRadiusMeters * verticalProjection * inverseDenominator,
            .windAngleRadians = std::atan2(pushedWindVertical, pushedWindHorizontal),
        };
        squaredWeightSum += rawWeight * rawWeight;
        ++result.activeFaceCount;
    }

    if (result.activeFaceCount > 1U && squaredWeightSum > 1.0e-18) {
        const double inverseRootSum = 1.0 / std::sqrt(squaredWeightSum);
        for (std::size_t slot = 0U; slot < result.activeFaceCount; ++slot) {
            result.faces[slot].blendWeight *= inverseRootSum;
        }
    }
    return result;
}

} // namespace derivean::simulation::columnHydrosphere::detail
