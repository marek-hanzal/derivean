#pragma once

#include "surface-relief/fn/EvaluateGlacialAndVolcanicRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceExplorer::detail::glacialVolcanic {

// Evaluates constructive mafic shield volcanoes (5-10 deg convex shields + radial lava flow ribs + flat-floored
// collapsed summit caldera) and felsic/andesitic arc stratovolcanoes (20-33 deg concave-exponential cones + radial
// barranco gullies + summit crater rim) with globally C^2 compact support and exact DualScalar analytical gradients
// (Grosse et al. 2009; Rowland & Garbeil 2000; docs/credits.md).
[[nodiscard]] inline DualScalar evaluateConstructiveVolcanicEdifices(const GlacialAndVolcanicReliefQuery& query,
                                                                     const WarpedSpatialPoint& worldPoint,
                                                                     double radiusMeters, std::uint64_t seed,
                                                                     double& volcanicConeWeightOut,
                                                                     double& volcanicCalderaWeightOut) noexcept {
    using namespace fluvial;
    namespace constants = surfaceExplorer::glacialVolcanic;

    const double clampedWetDomain = std::clamp(query.wetDomainWeight, 0.0, 1.0);
    const double bathymetricTaper =
        clampedWetDomain > 0.0
            ? (1.0 - clampedWetDomain *
                         (1.0 - smoothStep(-500.0, -40.0,
                                           query.macroBaseElevationMeters - query.waterSurfaceElevationMeters)))
            : 1.0;
    if (!(bathymetricTaper > 0.0)) {
        return {};
    }

    DualScalar totalDelta{};
    const double maficMeters = std::max<double>(0.0, query.processSample.maficVolcanicEdificeThicknessMeters);
    const double maficGate = bathymetricTaper * smoothStep(constants::maficShieldThicknessLowerMeters,
                                                           constants::maficShieldThicknessUpperMeters, maficMeters);
    if (maficGate > 0.0) {
        const double baseHeight =
            std::clamp(maficMeters * constants::maficShieldHeightThicknessRatio,
                       constants::maficShieldMinimumHeightMeters, constants::maficShieldMaximumHeightMeters);
        forEachSphereShellCenter(
            worldPoint.value, constants::maficShieldLatticeSpacingMeters, radiusMeters,
            seed ^ constants::maficShieldLatticeSeedSalt,
            [&](const glm::dvec3& centerMeters, std::uint64_t cellHash) noexcept {
                const double shieldRadius =
                    constants::maficShieldLatticeSpacingMeters *
                    (constants::maficShieldMinimumRadiusRatio +
                     constants::maficShieldRadiusRatioSpan * extractHashUnitFloat(cellHash, 48U));
                const glm::dvec3 offset = worldPoint.value - centerMeters;
                const double squaredDistance = glm::dot(offset, offset);
                if (squaredDistance >= shieldRadius * shieldRadius) {
                    return;
                }
                const double inverseRadiusSquared = 1.0 / (shieldRadius * shieldRadius);
                const DualScalar normalizedSquared{
                    squaredDistance * inverseRadiusSquared,
                    {(2.0 * glm::dot(offset, worldPoint.eastDerivative)) * inverseRadiusSquared,
                     (2.0 * glm::dot(offset, worldPoint.northDerivative)) * inverseRadiusSquared}};
                const DualScalar radialDecay = evaluateCompactQuinticDecay(normalizedSquared);
                const DualScalar domeProfile = radialDecay * (0.25 * normalizedSquared + 1.0);
                DualScalar regularizedDistance{};
                const WarpedSpatialPoint radialUnit = buildRadialUnitDirection(
                    worldPoint, centerMeters, constants::maficCenterRegularizationMeters, regularizedDistance);
                const WarpedSpatialPoint ribCoordinates{
                    radialUnit.value * constants::maficRadialRibAngularFrequency +
                        glm::dvec3{extractHashUnitFloat(cellHash, 0U) * 11.0},
                    radialUnit.eastDerivative * constants::maficRadialRibAngularFrequency,
                    radialUnit.northDerivative * constants::maficRadialRibAngularFrequency};
                const DualScalar ribNoise =
                    sampleQuinticNoise(ribCoordinates, 1.0, seed ^ constants::maficRibNoiseSeedSalt);
                const DualScalar flankMask = normalizedSquared * radialDecay;
                const double cellScale = 0.78 + 0.42 * extractHashUnitFloat(cellHash, 32U);
                const double shieldHeight = baseHeight * cellScale * maficGate;
                const double calderaRadius =
                    constants::maficCalderaMinimumRadiusMeters +
                    constants::maficCalderaRadiusSpanMeters * extractHashUnitFloat(cellHash, 16U);
                const DualScalar calderaMask =
                    1.0 - smoothStep(0.72 * calderaRadius, 1.06 * calderaRadius, regularizedDistance);
                const double calderaDrop =
                    (constants::maficCalderaBaseDropMeters +
                     constants::maficCalderaAdditionalDropMeters * smoothStep(250.0, 3'000.0, maficMeters)) *
                    cellScale * maficGate;
                totalDelta =
                    totalDelta +
                    shieldHeight * (domeProfile + constants::maficRadialRibAmplitudeFraction * flankMask * ribNoise) -
                    calderaDrop * calderaMask;
                volcanicConeWeightOut = std::max(volcanicConeWeightOut, maficGate * domeProfile.value);
                volcanicCalderaWeightOut = std::max(volcanicCalderaWeightOut, maficGate * calderaMask.value);
            });
    }

    const double felsicMeters = std::max<double>(0.0, query.processSample.felsicVolcanicEdificeThicknessMeters);
    const double felsicGate = bathymetricTaper * smoothStep(constants::felsicConeThicknessLowerMeters,
                                                            constants::felsicConeThicknessUpperMeters, felsicMeters);
    if (felsicGate > 0.0) {
        const double baseProminence = constants::felsicConeBaseProminenceMeters +
                                      constants::felsicConeAdditionalProminenceMeters *
                                          smoothStep(constants::felsicConeThicknessLowerMeters,
                                                     constants::felsicConeThicknessSaturationMeters, felsicMeters);
        forEachSphereShellCenter(
            worldPoint.value, constants::felsicConeLatticeSpacingMeters, radiusMeters,
            seed ^ constants::felsicConeLatticeSeedSalt,
            [&](const glm::dvec3& centerMeters, std::uint64_t cellHash) noexcept {
                const double coneRadius = constants::felsicConeLatticeSpacingMeters *
                                          (constants::felsicConeMinimumRadiusRatio +
                                           constants::felsicConeRadiusRatioSpan * extractHashUnitFloat(cellHash, 48U));
                const glm::dvec3 offset = worldPoint.value - centerMeters;
                const double squaredDistance = glm::dot(offset, offset);
                if (squaredDistance >= coneRadius * coneRadius) {
                    return;
                }
                DualScalar regularizedDistance{};
                const WarpedSpatialPoint radialUnit = buildRadialUnitDirection(
                    worldPoint, centerMeters, constants::felsicCenterRegularizationMeters, regularizedDistance);
                const double inverseRadius = 1.0 / coneRadius;
                const double inverseRadiusSquared = inverseRadius * inverseRadius;
                const DualScalar normalizedRadius = inverseRadius * regularizedDistance;
                const DualScalar radialEnvelope = evaluateCompactQuinticDecay(
                    {squaredDistance * inverseRadiusSquared,
                     {(2.0 * glm::dot(offset, worldPoint.eastDerivative)) * inverseRadiusSquared,
                      (2.0 * glm::dot(offset, worldPoint.northDerivative)) * inverseRadiusSquared}});
                const double powerArgument = std::pow(normalizedRadius.value, constants::felsicConeExponent);
                const double exponentialValue = std::exp(-constants::felsicConeExponentialDecay * powerArgument);
                const double exponentialSlope =
                    (-constants::felsicConeExponentialDecay * constants::felsicConeExponent *
                     std::pow(normalizedRadius.value, constants::felsicConeExponent - 1.0)) *
                    exponentialValue;
                const DualScalar coneProfile =
                    radialEnvelope *
                    DualScalar{exponentialValue, exponentialSlope * normalizedRadius.gradientEastNorth};
                const WarpedSpatialPoint gullyCoordinates{
                    radialUnit.value * constants::felsicBarrancoAngularFrequency +
                        glm::dvec3{extractHashUnitFloat(cellHash, 0U) * 13.0},
                    radialUnit.eastDerivative * constants::felsicBarrancoAngularFrequency,
                    radialUnit.northDerivative * constants::felsicBarrancoAngularFrequency};
                const DualScalar gullyNoise =
                    sampleQuinticNoise(gullyCoordinates, 1.0, seed ^ constants::felsicBarrancoNoiseSeedSalt);
                const DualScalar gullyMask =
                    smoothStep(0.12, 0.32, normalizedRadius) * (1.0 - smoothStep(0.65, 0.96, normalizedRadius));
                const double cellScale = 0.80 + 0.35 * extractHashUnitFloat(cellHash, 32U);
                const double coneHeight = baseProminence * cellScale * felsicGate;
                const double craterRadius =
                    constants::felsicCraterMinimumRadiusMeters +
                    constants::felsicCraterRadiusSpanMeters * extractHashUnitFloat(cellHash, 16U);
                const DualScalar craterMask =
                    1.0 - smoothStep(0.55 * craterRadius, 1.05 * craterRadius, regularizedDistance);
                totalDelta =
                    totalDelta +
                    coneHeight * (coneProfile + constants::felsicBarrancoDepthFraction * gullyMask * gullyNoise -
                                  constants::felsicCraterDepthFraction * craterMask);
                volcanicConeWeightOut = std::max(volcanicConeWeightOut, felsicGate * coneProfile.value);
                volcanicCalderaWeightOut = std::max(volcanicCalderaWeightOut, felsicGate * craterMask.value);
            });
    }
    return totalDelta;
}

} // namespace derivean::engine::surfaceExplorer::detail::glacialVolcanic
