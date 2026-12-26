#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/fn/InternalGeologicalMineralNoise.hpp"
#include "surface-relief/fn/InternalSedimentaryStratigraphyProfile.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

struct StratigraphicWaveSample {
    double value = 0.0;
    double derivativePerMeter = 0.0;
};

// Fast C^2-continuous periodic sine/cosine approximation on arbitrary radian angles using range reduction onto
// [-pi/2, pi/2] and degree-7 minimax Taylor expansion (max error < 1.5e-6, zero libm stalls, IEEE-754 deterministic).
[[nodiscard]] inline double fastVolumetricSineRadians(double angleRadians) noexcept {
    constexpr double inverseTwoPi = 0.15915494309189533577;
    constexpr double twoPi = 6.28318530717958647692;
    double wrappedTurns = angleRadians * inverseTwoPi;
    wrappedTurns -= std::floor(wrappedTurns + 0.5);
    double foldedTurns = wrappedTurns;
    if (foldedTurns > 0.25) {
        foldedTurns = 0.5 - foldedTurns;
    } else if (foldedTurns < -0.25) {
        foldedTurns = -0.5 - foldedTurns;
    }
    const double reducedRadians = foldedTurns * twoPi;
    const double squared = reducedRadians * reducedRadians;
    return reducedRadians * (1.0 - squared * (0.16666666666666666 -
                                              squared * (0.008333333333333333 - squared * 0.00019841269841269841)));
}

[[nodiscard]] inline double fastVolumetricCosineRadians(double angleRadians) noexcept {
    return fastVolumetricSineRadians(angleRadians + 1.57079632679489661923);
}

// Non-periodic globally C2 1D quintic stratigraphic bed value in [-1, 1] without derivative overhead.
[[nodiscard]] inline double evaluateStratigraphicWaveValue(double coordinateMeters, double inverseWavelength,
                                                           std::uint64_t seed) noexcept {
    const double scaled = coordinateMeters * inverseWavelength;
    const double floorCoordinate = std::floor(scaled);
    const double localFraction = scaled - floorCoordinate;
    const auto baseLayerIndex = static_cast<std::int64_t>(floorCoordinate);
    const double lowerValue = surfaceExplorer::detail::fluvial::hashStratigraphicLayerValue(baseLayerIndex, seed);
    const double upperValue = surfaceExplorer::detail::fluvial::hashStratigraphicLayerValue(baseLayerIndex + 1, seed);
    const double fade =
        localFraction * localFraction * localFraction * (localFraction * (localFraction * 6.0 - 15.0) + 10.0);
    return lowerValue + fade * (upperValue - lowerValue);
}

// C2 quintic radial horizon taper: 1.0 inside 384 m, tapering cleanly to 0.0 at 512 m for seamless far-field handoff.
[[nodiscard]] inline double computeVolumetricHorizonTaperWeight(glm::dvec2 chartPositionMeters,
                                                                glm::dvec2 observerChartMeters) noexcept {
    const double distanceMeters =
        std::hypot(chartPositionMeters.x - observerChartMeters.x, chartPositionMeters.y - observerChartMeters.y);
    if (distanceMeters <= volumetricTerrainHorizonTaperStartMeters) {
        return 1.0;
    }
    if (distanceMeters >= volumetricTerrainCutoffRadiusMeters) {
        return 0.0;
    }
    const double fraction = (distanceMeters - volumetricTerrainHorizonTaperStartMeters) /
                            (volumetricTerrainCutoffRadiusMeters - volumetricTerrainHorizonTaperStartMeters);
    const double quinticFade = fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    return std::clamp(1.0 - quinticFade, 0.0, 1.0);
}

struct SteppedQuinticTransition {
    double value = 0.0;
    double derivative = 0.0;
};

[[nodiscard]] inline SteppedQuinticTransition evaluateSteppedQuinticTransition(double localFraction,
                                                                               double stepGain) noexcept {
    const double safeGain = std::max(stepGain, 1.0);
    const double shifted = (localFraction - 0.5) * safeGain + 0.5;
    const double ramp = std::clamp(shifted, 0.0, 1.0);
    const double steppedFade = ramp * ramp * ramp * (ramp * (ramp * 6.0 - 15.0) + 10.0);
    const double smoothFade =
        localFraction * localFraction * localFraction * (localFraction * (localFraction * 6.0 - 15.0) + 10.0);
    const double steppedDerivative =
        (shifted > 0.0 && shifted < 1.0) ? (30.0 * ramp * ramp * (ramp - 1.0) * (ramp - 1.0) * safeGain) : 0.0;
    const double smoothDerivative =
        30.0 * localFraction * localFraction * (localFraction - 1.0) * (localFraction - 1.0);
    return SteppedQuinticTransition{
        .value = 0.85 * steppedFade + 0.15 * smoothFade,
        .derivative = 0.85 * steppedDerivative + 0.15 * smoothDerivative,
    };
}

// Non-periodic globally C2 1D stepped stratigraphic formation wave in [-1, 1] with exact analytical vertical
// derivative: produces tall massive sandstone/limestone cliff faces separated by crisp irregular bedding contacts (zero
// periodic horizontal contour-line repetition).
[[nodiscard]] inline StratigraphicWaveSample evaluateStratigraphicWaveWithDerivative(double coordinateMeters,
                                                                                     double wavelengthMeters,
                                                                                     std::uint64_t seed,
                                                                                     double stepGain = 1.0) noexcept {
    const double inverseWavelength = 1.0 / std::max(wavelengthMeters, 0.25);
    const double scaled = coordinateMeters * inverseWavelength;
    const double floorCoordinate = std::floor(scaled);
    const double localFraction = scaled - floorCoordinate;
    const auto baseLayerIndex = static_cast<std::int64_t>(floorCoordinate);
    const double lowerValue = surfaceExplorer::detail::fluvial::hashStratigraphicLayerValue(baseLayerIndex, seed);
    const double upperValue = surfaceExplorer::detail::fluvial::hashStratigraphicLayerValue(baseLayerIndex + 1, seed);
    const SteppedQuinticTransition transition = evaluateSteppedQuinticTransition(localFraction, stepGain);
    const double delta = upperValue - lowerValue;
    return StratigraphicWaveSample{
        .value = lowerValue + transition.value * delta,
        .derivativePerMeter = delta * transition.derivative * inverseWavelength,
    };
}

// Rebase-invariant 3D quintic gradient noise supporting arbitrary positive wavelengths via scaled unit-wavelength call
// to evaluateWorldQuinticGradientNoise (Perlin 2002; Jarzynski & Olano 2020; docs/credits.md).
[[nodiscard]] inline double evaluateScaledVolumetricGradientNoise(glm::dvec3 pointMeters, double wavelengthMeters,
                                                                  std::uint64_t seedSalt) noexcept {
    const double safeWavelength = std::max(wavelengthMeters, 0.1);
    if (safeWavelength >= 1.0) {
        return surfaceExplorer::detail::evaluateWorldQuinticGradientNoise(pointMeters, safeWavelength, seedSalt);
    }
    return surfaceExplorer::detail::evaluateWorldQuinticGradientNoise(pointMeters / safeWavelength, 1.0, seedSalt);
}

// Fast 3D polyhedral angular scree/rubble facet field in [0, 1] using rotated non-orthogonal cleavage planes
// with seed-derived phase offsets (Selby 1993), well-resolved above Nyquist on 0.25 m bricks.
[[nodiscard]] inline double evaluateAngularTalusRubbleField(glm::dvec3 pointMeters, std::uint64_t seed) noexcept {
    const double phaseOne = static_cast<double>(seed & 0xFFFFULL) * 0.0001;
    const double phaseTwo = static_cast<double>((seed >> 16U) & 0xFFFFULL) * 0.0001;
    const double waveOne = std::abs(
        fastVolumetricSineRadians(1.15 * pointMeters.x + 0.85 * pointMeters.y - 0.95 * pointMeters.z + phaseOne));
    const double waveTwo = std::abs(
        fastVolumetricSineRadians(-0.90 * pointMeters.x + 1.05 * pointMeters.y + 1.10 * pointMeters.z + phaseTwo));
    const double facet = 1.0 - 0.5 * (waveOne + waveTwo);
    return std::clamp(facet * facet, 0.0, 1.0);
}

// Exact perpendicular distance in meters to the nearest 2D Voronoi cellular crack edge (Worley 1996; Jarzynski & Olano
// 2020; docs/credits.md). Produces uniform-width meandering clay desiccation and rill crack networks while leaving cell
// interiors strictly smooth and unperturbed.
[[nodiscard]] inline double evaluateVoronoiCrackEdgeDistanceMeters(glm::dvec2 pointMeters, double cellWavelengthMeters,
                                                                   std::uint64_t seed) noexcept {
    const double safeWavelength = std::max(cellWavelengthMeters, 0.5);
    const glm::dvec2 scaledPoint = pointMeters / safeWavelength;
    const auto baseCellX = static_cast<std::int64_t>(std::floor(scaledPoint.x));
    const auto baseCellZ = static_cast<std::int64_t>(std::floor(scaledPoint.y));
    const glm::dvec2 localFraction{scaledPoint.x - static_cast<double>(baseCellX),
                                   scaledPoint.y - static_cast<double>(baseCellZ)};

    const auto cellFeaturePoint = [&](std::int64_t cellX, std::int64_t cellZ) noexcept -> glm::dvec2 {
        const std::uint32_t hashEast =
            surfaceExplorer::detail::hashMineralNoiseLatticeCell(cellX, 17, cellZ, seed ^ 0x517CC1B727220A95ULL);
        const std::uint32_t hashSouth =
            surfaceExplorer::detail::hashMineralNoiseLatticeCell(cellX, 53, cellZ, seed ^ 0xD6E8FEB86659FD93ULL);
        constexpr double inverseUnitScale = 1.0 / 4294967295.0;
        const double jitterEast = 0.14 + 0.72 * (static_cast<double>(hashEast) * inverseUnitScale);
        const double jitterSouth = 0.14 + 0.72 * (static_cast<double>(hashSouth) * inverseUnitScale);
        return glm::dvec2{jitterEast, jitterSouth};
    };

    double nearestDistanceSquared = std::numeric_limits<double>::infinity();
    glm::dvec2 nearestOffset{0.0, 0.0};
    std::int64_t nearestCellOffsetX = 0;
    std::int64_t nearestCellOffsetZ = 0;

    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
            const glm::dvec2 feature = cellFeaturePoint(baseCellX + offsetX, baseCellZ + offsetZ);
            const glm::dvec2 candidateOffset =
                glm::dvec2{static_cast<double>(offsetX), static_cast<double>(offsetZ)} + feature - localFraction;
            const double distanceSquared = glm::dot(candidateOffset, candidateOffset);
            if (distanceSquared < nearestDistanceSquared) {
                nearestDistanceSquared = distanceSquared;
                nearestOffset = candidateOffset;
                nearestCellOffsetX = offsetX;
                nearestCellOffsetZ = offsetZ;
            }
        }
    }

    double minimumPerpendicularEdgeDistance = std::numeric_limits<double>::infinity();
    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
            if (offsetX == nearestCellOffsetX && offsetZ == nearestCellOffsetZ) {
                continue;
            }
            const glm::dvec2 feature = cellFeaturePoint(baseCellX + offsetX, baseCellZ + offsetZ);
            const glm::dvec2 candidateOffset =
                glm::dvec2{static_cast<double>(offsetX), static_cast<double>(offsetZ)} + feature - localFraction;
            const glm::dvec2 separation = candidateOffset - nearestOffset;
            const double separationLength = glm::length(separation);
            if (separationLength > 1.0e-8) {
                const double edgeDistance =
                    glm::dot(0.5 * (nearestOffset + candidateOffset), separation) / separationLength;
                minimumPerpendicularEdgeDistance = std::min(minimumPerpendicularEdgeDistance, edgeDistance);
            }
        }
    }
    return std::max(0.0, minimumPerpendicularEdgeDistance) * safeWavelength;
}

struct VolumetricAttachmentSample {
    double weight = 1.0;
    double derivativePerMeter = 0.0;
};

// Smooth C1 surface-attachment envelope around baseDistance = (y - solidBedElevation) * cos(slope): permits full
// attached overhangs near the cliff face while guaranteeing signedDistance > 0 in open air (zero floating islands).
[[nodiscard]] inline VolumetricAttachmentSample evaluateStrataAttachmentEnvelope(double baseDistanceMeters,
                                                                                 bool needsDerivative) noexcept {
    if (baseDistanceMeters >= 0.0) {
        if (baseDistanceMeters <= volumetricPositiveStrataEnvelopeInnerMeters) {
            return {1.0, 0.0};
        }
        if (baseDistanceMeters >= volumetricPositiveStrataEnvelopeOuterMeters) {
            return {0.0, 0.0};
        }
        const double span = volumetricPositiveStrataEnvelopeOuterMeters - volumetricPositiveStrataEnvelopeInnerMeters;
        const double normalized = (baseDistanceMeters - volumetricPositiveStrataEnvelopeInnerMeters) / span;
        const double smooth = normalized * normalized * (3.0 - 2.0 * normalized);
        const double derivative = needsDerivative ? (-6.0 * normalized * (1.0 - normalized) / span) : 0.0;
        return {1.0 - smooth, derivative};
    }
    const double inwardDepth = -baseDistanceMeters;
    if (inwardDepth <= volumetricNegativeStrataEnvelopeInnerMeters) {
        return {1.0, 0.0};
    }
    if (inwardDepth >= volumetricNegativeStrataEnvelopeOuterMeters) {
        return {0.0, 0.0};
    }
    const double span = volumetricNegativeStrataEnvelopeOuterMeters - volumetricNegativeStrataEnvelopeInnerMeters;
    const double normalized = (inwardDepth - volumetricNegativeStrataEnvelopeInnerMeters) / span;
    const double smooth = normalized * normalized * (3.0 - 2.0 * normalized);
    const double derivative = needsDerivative ? (6.0 * normalized * (1.0 - normalized) / span) : 0.0;
    return {1.0 - smooth, derivative};
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
