#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricTerrainNoise.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Constant planet-fixed orthonormal basis (Gram-Schmidt from irrational axes {0.731, 0.419, -0.538} and
// {-0.517, 0.842, -0.154}) for pole-free, chart-rebase-invariant 3D fracture and talus sculpting.
inline constexpr glm::dvec3 volumetricPlanetBasisAxisZero{0.73123183724443586, 0.4191328861907232,
                                                          -0.53817062713749186};
inline constexpr glm::dvec3 volumetricPlanetBasisAxisOne{-0.56016557111572451, 0.81917817209534993,
                                                         -0.12313267356439196};
inline constexpr glm::dvec3 volumetricPlanetBasisAxisTwo{0.38924867775847505, 0.39150318782349058, 0.83379297237823002};
inline constexpr glm::dvec3 volumetricTalusCleavageVectorOne{1.5871606781582008, -0.080889691068330882,
                                                             -0.043334046513916702};
inline constexpr glm::dvec3 volumetricTalusCleavageVectorTwo{-1.0407415750922042, 0.75877830442732841,
                                                             0.8491834069298495};
inline constexpr double volumetricFractureInversePrimaryHalfPeriod = std::numbers::pi / 4.8;
inline constexpr double volumetricFractureInverseConjugateHalfPeriod = std::numbers::pi / 6.2;
inline constexpr double volumetricFractureInverseTertiaryHalfPeriod = std::numbers::pi / 5.5;

struct VolumetricPlanetBasisProjection {
    double axisZeroMeters = 0.0;
    double axisOneMeters = 0.0;
    double axisTwoMeters = 0.0;
    double weightZero = 1.0;
    double weightOne = 1.0;
    double weightTwo = 1.0;
};

[[nodiscard]] inline VolumetricPlanetBasisProjection projectPlanetFixedBasis(glm::dvec3 planetFixedSurfaceMeters,
                                                                             glm::dvec3 surfaceDirectionUnit) noexcept {
    const double radialDotZero = glm::dot(surfaceDirectionUnit, volumetricPlanetBasisAxisZero);
    const double radialDotOne = glm::dot(surfaceDirectionUnit, volumetricPlanetBasisAxisOne);
    const double radialDotTwo = glm::dot(surfaceDirectionUnit, volumetricPlanetBasisAxisTwo);
    return VolumetricPlanetBasisProjection{
        .axisZeroMeters = glm::dot(planetFixedSurfaceMeters, volumetricPlanetBasisAxisZero),
        .axisOneMeters = glm::dot(planetFixedSurfaceMeters, volumetricPlanetBasisAxisOne),
        .axisTwoMeters = glm::dot(planetFixedSurfaceMeters, volumetricPlanetBasisAxisTwo),
        .weightZero = simulation::math::evaluateSmoothStep(0.30, 0.65, 1.0 - radialDotZero * radialDotZero),
        .weightOne = simulation::math::evaluateSmoothStep(0.30, 0.65, 1.0 - radialDotOne * radialDotOne),
        .weightTwo = simulation::math::evaluateSmoothStep(0.30, 0.65, 1.0 - radialDotTwo * radialDotTwo),
    };
}

// Pole-free planet-fixed 3-axis tectonic fracture cleft factor shared across fast SDF and full matter evaluators.
[[nodiscard]] inline double evaluatePlanetFixedFractureCleftFromPhases(double primaryPhase, double conjugatePhase,
                                                                       double tertiaryPhase, double weightZero,
                                                                       double weightOne, double weightTwo) noexcept {
    const double cleftZero = primaryPhase < 0.22
                                 ? (weightZero * (1.0 - simulation::math::evaluateSmoothStep(0.0, 0.22, primaryPhase)))
                                 : 0.0;
    const double cleftOne =
        conjugatePhase < 0.20
            ? (weightOne * 0.90 * (1.0 - simulation::math::evaluateSmoothStep(0.0, 0.20, conjugatePhase)))
            : 0.0;
    const double cleftTwo =
        tertiaryPhase < 0.21
            ? (weightTwo * 0.85 * (1.0 - simulation::math::evaluateSmoothStep(0.0, 0.21, tertiaryPhase)))
            : 0.0;
    return std::max({cleftZero, cleftOne, cleftTwo});
}

[[nodiscard]] inline double evaluatePlanetFixedFractureCleftFactor(double axisZeroCoordinateMeters,
                                                                   double axisOneCoordinateMeters,
                                                                   double axisTwoCoordinateMeters, double weightZero,
                                                                   double weightOne, double weightTwo) noexcept {
    const double primaryPhase =
        std::abs(fastVolumetricSineRadians(axisZeroCoordinateMeters * volumetricFractureInversePrimaryHalfPeriod));
    const double conjugatePhase =
        std::abs(fastVolumetricSineRadians(axisOneCoordinateMeters * volumetricFractureInverseConjugateHalfPeriod));
    const double tertiaryPhase =
        std::abs(fastVolumetricSineRadians(axisTwoCoordinateMeters * volumetricFractureInverseTertiaryHalfPeriod));
    return evaluatePlanetFixedFractureCleftFromPhases(primaryPhase, conjugatePhase, tertiaryPhase, weightZero,
                                                      weightOne, weightTwo);
}

// Fast planet-fixed 3D polyhedral angular scree/rubble facet field in [0, 1] using constant planet-fixed cleavage
// vectors with seed-derived phase offsets (Selby 1993), 100% invariant across chart rebases.
[[nodiscard]] inline double evaluateAngularTalusRubbleField(glm::dvec3 planetFixedSurfaceMeters, double elevationMeters,
                                                            std::uint64_t seed) noexcept {
    const double phaseOne = static_cast<double>(seed & 0xFFFFULL) * 0.0001;
    const double phaseTwo = static_cast<double>((seed >> 16U) & 0xFFFFULL) * 0.0001;
    const double angleOne =
        glm::dot(planetFixedSurfaceMeters, volumetricTalusCleavageVectorOne) + 0.85 * elevationMeters + phaseOne;
    const double angleTwo =
        glm::dot(planetFixedSurfaceMeters, volumetricTalusCleavageVectorTwo) + 1.05 * elevationMeters + phaseTwo;
    const double waveOne = std::abs(fastVolumetricSineRadians(angleOne));
    const double waveTwo = std::abs(fastVolumetricSineRadians(angleTwo));
    const double facet = 1.0 - 0.5 * (waveOne + waveTwo);
    return std::clamp(facet * facet, 0.0, 1.0);
}

// Analytical 3D chart-space gradient of planet-fixed evaluateAngularTalusRubbleField for zero-extra-eval Hermite
// normals.
[[nodiscard]] inline glm::dvec3 evaluateAngularTalusRubbleGradient(glm::dvec3 planetFixedSurfaceMeters,
                                                                   glm::dvec3 surfaceDirectionUnit,
                                                                   double elevationMeters, glm::dvec3 chartEastUnit,
                                                                   glm::dvec3 chartSouthUnit,
                                                                   std::uint64_t seed) noexcept {
    const double phaseOne = static_cast<double>(seed & 0xFFFFULL) * 0.0001;
    const double phaseTwo = static_cast<double>((seed >> 16U) & 0xFFFFULL) * 0.0001;
    const double angleOne =
        glm::dot(planetFixedSurfaceMeters, volumetricTalusCleavageVectorOne) + 0.85 * elevationMeters + phaseOne;
    const double angleTwo =
        glm::dot(planetFixedSurfaceMeters, volumetricTalusCleavageVectorTwo) + 1.05 * elevationMeters + phaseTwo;
    const double sineOne = fastVolumetricSineRadians(angleOne);
    const double sineTwo = fastVolumetricSineRadians(angleTwo);
    const double cosineOne = fastVolumetricCosineRadians(angleOne);
    const double cosineTwo = fastVolumetricCosineRadians(angleTwo);
    const double facet = std::clamp(1.0 - 0.5 * (std::abs(sineOne) + std::abs(sineTwo)), 0.0, 1.0);
    const double signOne = sineOne >= 0.0 ? 1.0 : -1.0;
    const double signTwo = sineTwo >= 0.0 ? 1.0 : -1.0;
    const glm::dvec3 tangentEast = chartEastUnit - glm::dot(chartEastUnit, surfaceDirectionUnit) * surfaceDirectionUnit;
    const glm::dvec3 tangentSouth =
        chartSouthUnit - glm::dot(chartSouthUnit, surfaceDirectionUnit) * surfaceDirectionUnit;
    const glm::dvec3 derivativeOne{glm::dot(tangentEast, volumetricTalusCleavageVectorOne), 0.85,
                                   glm::dot(tangentSouth, volumetricTalusCleavageVectorOne)};
    const glm::dvec3 derivativeTwo{glm::dot(tangentEast, volumetricTalusCleavageVectorTwo), 1.05,
                                   glm::dot(tangentSouth, volumetricTalusCleavageVectorTwo)};
    return (-facet) * (signOne * cosineOne * derivativeOne + signTwo * cosineTwo * derivativeTwo);
}

struct SphericalStrikeDipFoldOffsets {
    double beddingDipOffsetMeters = 0.0;
    double tectonicFoldWarpMeters = 0.0;
};

// Evaluates planet-fixed bedding dip and tectonic fold offsets along world-space strike and cross-strike axes using
// cubic radial weighting over the 3 planet-fixed basis axes: moving dx along crossStrikeUnit advances each axis
// coordinate u_k = -R * dot(axis_k, crossStrikeUnit) at rate +dot(directionUnit, axis_k), guaranteeing pole-free,
// branch-cut-free, 50 km + 37-degree chart-rebase invariance and exact 180-degree nematic-flip invariance.
[[nodiscard]] inline SphericalStrikeDipFoldOffsets evaluateSphericalStrikeDipAndFoldOffsets(
    glm::dvec3 directionUnit, double radiusMeters, glm::dvec3 worldStrikeUnit, glm::dvec3 crossStrikeUnit,
    double beddingDipRadians, double signedScarpPolarity, double foldEnvelope, std::uint64_t planetSeed) noexcept {
    const double polarStrikeGate =
        simulation::math::evaluateSmoothStep(0.05, 0.20, std::hypot(directionUnit.x, directionUnit.z));
    if (polarStrikeGate <= 1.0e-8) {
        return {};
    }
    const auto unitHashFromSeed = [](std::uint64_t seed) noexcept {
        const std::uint64_t mixed = (seed ^ (seed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
        return static_cast<double>((mixed >> 40U) & 0xFFFFFFULL) / 16'777'216.0;
    };
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double primaryDipWavelengthMeters = 128.0 + 32.0 * unitHashFromSeed(planetSeed ^ 0xA3C59AC31122ULL);
    const double secondaryDipWavelengthMeters = 58.0 + 18.0 * unitHashFromSeed(planetSeed ^ 0x5D1E7F293344ULL);
    const double strikePlungeWavelengthMeters = 220.0 + 80.0 * unitHashFromSeed(planetSeed ^ 0xD1B54A32D192ED03ULL);
    const double primaryDipWaveNumber = twoPi / primaryDipWavelengthMeters;
    const double secondaryDipWaveNumber = twoPi / secondaryDipWavelengthMeters;
    const double strikePlungeWaveNumber = twoPi / strikePlungeWavelengthMeters;
    const double dipAmplitudeMeters =
        (primaryDipWavelengthMeters / twoPi) * std::tan(beddingDipRadians) * polarStrikeGate;
    const double foldWavelengthMeters = 68.0 + 24.0 * unitHashFromSeed(planetSeed ^ 0x9E3779B97F4A7C15ULL);
    const double foldCrossWaveNumber = twoPi / foldWavelengthMeters;
    const double foldStrikeWaveNumber = twoPi / (2.6 * foldWavelengthMeters);
    const double gatedFoldEnvelope = foldEnvelope * polarStrikeGate;

    const std::array<glm::dvec3, 3U> basisAxes{
        volumetricPlanetBasisAxisZero,
        volumetricPlanetBasisAxisOne,
        volumetricPlanetBasisAxisTwo,
    };
    double dipWaveSum = 0.0;
    double foldWaveSum = 0.0;
    double weightSum = 0.0;
    for (const glm::dvec3& axis : basisAxes) {
        const double radialProjection = glm::dot(directionUnit, axis);
        const double cubicSignedWeight = radialProjection * radialProjection * radialProjection;
        const double absoluteWeight = std::abs(cubicSignedWeight);
        weightSum += absoluteWeight;
        const double crossDistanceMeters = -radiusMeters * glm::dot(axis, crossStrikeUnit);
        const double strikeDistanceMeters = -radiusMeters * glm::dot(axis, worldStrikeUnit);
        dipWaveSum += cubicSignedWeight * (0.76 * std::sin(primaryDipWaveNumber * crossDistanceMeters) +
                                           0.24 * std::sin(secondaryDipWaveNumber * crossDistanceMeters) *
                                               std::cos(strikePlungeWaveNumber * strikeDistanceMeters));
        if (gatedFoldEnvelope > 1.0e-5) {
            const double primaryFold = std::cos(foldCrossWaveNumber * crossDistanceMeters) *
                                       (0.72 + 0.28 * std::cos(foldStrikeWaveNumber * strikeDistanceMeters));
            const double vergentOverfold =
                signedScarpPolarity * 0.32 * std::sin(2.0 * foldCrossWaveNumber * crossDistanceMeters);
            foldWaveSum += absoluteWeight * primaryFold + cubicSignedWeight * vergentOverfold;
        }
    }
    const double inverseWeightSum = 1.0 / std::max(weightSum, 1.0e-6);
    return SphericalStrikeDipFoldOffsets{
        .beddingDipOffsetMeters = dipAmplitudeMeters * (dipWaveSum * inverseWeightSum),
        .tectonicFoldWarpMeters =
            gatedFoldEnvelope > 1.0e-5 ? (5.5 * gatedFoldEnvelope * (foldWaveSum * inverseWeightSum)) : 0.0,
    };
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
