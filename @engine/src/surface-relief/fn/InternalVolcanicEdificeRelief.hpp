#pragma once

#include "surface-relief/fn/InternalVolcanicVentFootprint.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceExplorer::detail::glacialVolcanic {

// Evaluates sparse macro-spaced mafic shield complexes and felsic arc stratovolcanoes deformed along local tectonic
// strike with asymmetric ridge buttresses, gravitational sector-collapse horseshoe breaches, and volume-conserving
// lithospheric flexural moats (Watts 2001; Grosse et al. 2009; Rowland & Garbeil 2000), preserving exact DualScalar
// analytical gradients and global C^2 compact support strictly inside the 3x3x3 shell lattice (<= 0.76 * L).
[[nodiscard]] inline DualScalar evaluateConstructiveVolcanicEdifices(const GlacialAndVolcanicReliefQuery& query,
                                                                     const fluvial::SphericalTangentFrame& frame,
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
    const double maficMeters = std::max<double>(0.0, query.processSample.maficVolcanicEdificeThicknessMeters);
    const double felsicMeters = std::max<double>(0.0, query.processSample.felsicVolcanicEdificeThicknessMeters);
    const double maficGate = bathymetricTaper * smoothStep(constants::maficShieldThicknessLowerMeters,
                                                           constants::maficShieldThicknessUpperMeters, maficMeters);
    const double felsicGate = bathymetricTaper * smoothStep(constants::felsicConeThicknessLowerMeters,
                                                            constants::felsicConeThicknessUpperMeters, felsicMeters);
    if (!(maficGate > 0.0) && !(felsicGate > 0.0)) {
        return {};
    }
    const VolcanicTectonicContext tectonicContext = buildVolcanicTectonicContext(query, frame);
    DualScalar totalDelta{};
    if (maficGate > 0.0) {
        const double baseHeight =
            std::clamp(maficMeters * constants::maficShieldHeightThicknessRatio,
                       constants::maficShieldMinimumHeightMeters, constants::maficShieldMaximumHeightMeters);
        const double occupancyProbability =
            constants::maficShieldBaseOccupancyProbability +
            constants::maficShieldAdditionalOccupancyProbability *
                std::clamp(0.65 * smoothStep(constants::maficShieldThicknessLowerMeters, 2'800.0, maficMeters) +
                               0.35 * tectonicContext.tectonicActivity,
                           0.0, 1.0);
        forEachSparseVolcanicVentCenter(
            worldPoint.value, constants::maficShieldLatticeSpacingMeters, radiusMeters,
            seed ^ constants::maficShieldLatticeSeedSalt, constants::maficAttributeHashSalt, occupancyProbability,
            [&](const glm::dvec3& centerMeters, std::uint64_t attributeHash, double occupancyWeight) noexcept {
                const double baseRadius =
                    constants::maficShieldLatticeSpacingMeters *
                    (constants::maficShieldMinimumRadiusRatio +
                     constants::maficShieldRadiusRatioSpan * extractHashUnitFloat(attributeHash, 48U));
                const AnisotropicVentFootprint footprint = evaluateAnisotropicVentFootprint(
                    tectonicContext, worldPoint, centerMeters, attributeHash, baseRadius,
                    constants::maficShieldMinimumAspectRatio, constants::maficShieldAspectRatioSpan,
                    constants::maficCenterRegularizationMeters, constants::maficFlexuralMoatRadiusScale);
                if (!footprint.valid) {
                    return;
                }
                const std::uint64_t detailHash =
                    mixVolcanicAttributeHash(attributeHash, constants::volcanicDetailHashSalt);
                const double cellScale = 0.80 + 0.40 * extractHashUnitFloat(detailHash, 32U);
                const double activeWeight = maficGate * occupancyWeight;
                const double shieldHeight = baseHeight * cellScale * activeWeight;
                // Analytical zero-mean flexural moat compensation around the shield load (Watts 2001): preserves
                // summit prominence while balancing constructive volume over the [0, 2*R] flexural footprint.
                totalDelta = totalDelta - (shieldHeight * constants::maficFlexuralMoatVolumeBalanceCoefficient) *
                                              footprint.flexuralMoatRing;
                if (!footprint.insideEdifice) {
                    return;
                }
                const DualScalar domeProfile =
                    footprint.radialEnvelope * (0.25 * footprint.normalizedAnisotropicSquared + 1.0);
                const double noiseOffset = extractHashUnitFloat(detailHash, 48U) * 11.0;
                const DualScalar buttressMask =
                    smoothStep(0.10, 0.36, footprint.normalizedRadius) * footprint.radialEnvelope;
                const DualScalar buttressNoise =
                    sampleQuinticNoise(scaleShiftedRadialPoint(footprint.radialUnit,
                                                               constants::maficButtressAngularFrequency, noiseOffset),
                                       1.0, seed ^ constants::maficButtressNoiseSeedSalt);
                const DualScalar ribNoise = sampleQuinticNoise(
                    scaleShiftedRadialPoint(footprint.radialUnit, constants::maficRadialRibAngularFrequency,
                                            noiseOffset * 1.3),
                    1.0, seed ^ constants::maficRibNoiseSeedSalt);
                const double breachDepth =
                    constants::maficSectorCollapseMinimumDepthFraction +
                    constants::maficSectorCollapseDepthFractionSpan * extractHashUnitFloat(detailHash, 0U);
                const DualScalar sculptedDome =
                    domeProfile * (constants::maficButtressAmplitudeFraction * buttressMask * buttressNoise + 1.0) *
                    (1.0 - breachDepth * footprint.sectorBreachMask);
                const double calderaRadius =
                    constants::maficCalderaMinimumRadiusMeters +
                    constants::maficCalderaRadiusSpanMeters * extractHashUnitFloat(detailHash, 16U);
                const DualScalar calderaMask = 1.0 - smoothStep(0.72 * calderaRadius, 1.06 * calderaRadius,
                                                                footprint.regularizedAnisotropicDistance);
                const double calderaDrop =
                    (constants::maficCalderaBaseDropMeters +
                     constants::maficCalderaAdditionalDropMeters * smoothStep(250.0, 3'000.0, maficMeters)) *
                    cellScale * activeWeight;
                const DualScalar flankMask = footprint.normalizedAnisotropicSquared * footprint.radialEnvelope;
                totalDelta =
                    totalDelta +
                    shieldHeight * (sculptedDome + constants::maficRadialRibAmplitudeFraction * flankMask * ribNoise) -
                    calderaDrop * calderaMask;
                volcanicConeWeightOut = std::max(volcanicConeWeightOut, activeWeight * sculptedDome.value);
                volcanicCalderaWeightOut = std::max(volcanicCalderaWeightOut, activeWeight * calderaMask.value);
            });
    }
    if (felsicGate > 0.0) {
        const double baseProminence = constants::felsicConeBaseProminenceMeters +
                                      constants::felsicConeAdditionalProminenceMeters *
                                          smoothStep(constants::felsicConeThicknessLowerMeters,
                                                     constants::felsicConeThicknessSaturationMeters, felsicMeters);
        const double occupancyProbability =
            constants::felsicConeBaseOccupancyProbability +
            constants::felsicConeAdditionalOccupancyProbability *
                std::clamp(0.55 * smoothStep(constants::felsicConeThicknessLowerMeters,
                                             constants::felsicConeThicknessSaturationMeters, felsicMeters) +
                               0.45 * tectonicContext.tectonicActivity,
                           0.0, 1.0);
        forEachSparseVolcanicVentCenter(
            worldPoint.value, constants::felsicConeLatticeSpacingMeters, radiusMeters,
            seed ^ constants::felsicConeLatticeSeedSalt, constants::felsicAttributeHashSalt, occupancyProbability,
            [&](const glm::dvec3& centerMeters, std::uint64_t attributeHash, double occupancyWeight) noexcept {
                const double baseRadius =
                    constants::felsicConeLatticeSpacingMeters *
                    (constants::felsicConeMinimumRadiusRatio +
                     constants::felsicConeRadiusRatioSpan * extractHashUnitFloat(attributeHash, 48U));
                const AnisotropicVentFootprint footprint = evaluateAnisotropicVentFootprint(
                    tectonicContext, worldPoint, centerMeters, attributeHash, baseRadius,
                    constants::felsicConeMinimumAspectRatio, constants::felsicConeAspectRatioSpan,
                    constants::felsicCenterRegularizationMeters, constants::felsicFlexuralMoatRadiusScale);
                if (!footprint.valid) {
                    return;
                }
                const std::uint64_t detailHash =
                    mixVolcanicAttributeHash(attributeHash, constants::volcanicDetailHashSalt);
                const double cellScale = 0.80 + 0.40 * extractHashUnitFloat(detailHash, 32U);
                const double activeWeight = felsicGate * occupancyWeight;
                const double coneHeight = baseProminence * cellScale * activeWeight;
                totalDelta = totalDelta - (coneHeight * constants::felsicFlexuralMoatVolumeBalanceCoefficient) *
                                              footprint.flexuralMoatRing;
                if (!footprint.insideEdifice) {
                    return;
                }
                const double powerArgument = std::pow(footprint.normalizedRadius.value, constants::felsicConeExponent);
                const double exponentialValue = std::exp(-constants::felsicConeExponentialDecay * powerArgument);
                const double exponentialSlope =
                    (-constants::felsicConeExponentialDecay * constants::felsicConeExponent *
                     std::pow(footprint.normalizedRadius.value, constants::felsicConeExponent - 1.0)) *
                    exponentialValue;
                const DualScalar coneProfile =
                    footprint.radialEnvelope *
                    DualScalar{exponentialValue, exponentialSlope * footprint.normalizedRadius.gradientEastNorth};
                const double noiseOffset = extractHashUnitFloat(detailHash, 48U) * 13.0;
                const DualScalar buttressMask =
                    smoothStep(0.08, 0.30, footprint.normalizedRadius) * footprint.radialEnvelope;
                const DualScalar buttressNoise =
                    sampleQuinticNoise(scaleShiftedRadialPoint(footprint.radialUnit,
                                                               constants::felsicButtressAngularFrequency, noiseOffset),
                                       1.0, seed ^ constants::felsicButtressNoiseSeedSalt);
                const DualScalar gullyNoise = sampleQuinticNoise(
                    scaleShiftedRadialPoint(footprint.radialUnit, constants::felsicBarrancoAngularFrequency,
                                            noiseOffset * 1.4),
                    1.0, seed ^ constants::felsicBarrancoNoiseSeedSalt);
                const DualScalar gullyMask = smoothStep(0.12, 0.32, footprint.normalizedRadius) *
                                             (1.0 - smoothStep(0.65, 0.96, footprint.normalizedRadius));
                const double breachDepth =
                    constants::felsicSectorCollapseMinimumDepthFraction +
                    constants::felsicSectorCollapseDepthFractionSpan * extractHashUnitFloat(detailHash, 0U);
                const DualScalar sculptedCone =
                    coneProfile * (constants::felsicButtressAmplitudeFraction * buttressMask * buttressNoise + 1.0) *
                    (1.0 - breachDepth * footprint.sectorBreachMask);
                const double craterRadius =
                    constants::felsicCraterMinimumRadiusMeters +
                    constants::felsicCraterRadiusSpanMeters * extractHashUnitFloat(detailHash, 16U);
                const DualScalar craterMask = 1.0 - smoothStep(0.55 * craterRadius, 1.05 * craterRadius,
                                                               footprint.regularizedAnisotropicDistance);
                totalDelta =
                    totalDelta +
                    coneHeight * (sculptedCone + constants::felsicBarrancoDepthFraction * gullyMask * gullyNoise -
                                  constants::felsicCraterDepthFraction * craterMask);
                volcanicConeWeightOut = std::max(volcanicConeWeightOut, activeWeight * sculptedCone.value);
                volcanicCalderaWeightOut = std::max(volcanicCalderaWeightOut, activeWeight * craterMask.value);
            });
    }
    return totalDelta;
}

} // namespace derivean::engine::surfaceExplorer::detail::glacialVolcanic
