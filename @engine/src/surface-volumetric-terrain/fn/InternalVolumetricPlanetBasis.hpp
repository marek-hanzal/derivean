#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricTerrainNoise.hpp"

#include <algorithm>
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

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
