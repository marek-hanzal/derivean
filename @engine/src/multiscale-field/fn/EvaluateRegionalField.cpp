#include "multiscale-field/fn/EvaluateRegionalField.hpp"

#include "multiscale-field/constant/MultiscaleFieldConstants.hpp"
#include "multiscale-field/fn/EvaluatePlanetaryCirculationWind.hpp"
#include "multiscale-field/fn/EvaluatePreservedImpactBasin.hpp"
#include "multiscale-field/fn/InternalMultiscaleFieldMath.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::multiscaleField {

RegionalFieldSample evaluateRegionalField(const PlanetaryTruthSample& planetaryTruthSample,
                                          const core::Vector3Double& surfacePointMeters,
                                          std::uint64_t planetSeed) noexcept {
    const core::Vector3Double unitNormal =
        detail::resolveSurfaceUnitNormal(planetaryTruthSample.surfaceUnitNormal, surfacePointMeters);
    const double submergedAttenuation = detail::evaluateSubmergedAttenuation(planetaryTruthSample.waterDepthMeters);

    const detail::RotatedPotentialSample strikePrimarySample = detail::evaluateRotatedNonicPotential(
        surfacePointMeters, unitNormal, regionalStrikeCurlWavelengthMeters, planetSeed, regionalStrikePrimarySalt);
    const detail::RotatedPotentialSample strikeSecondarySample =
        detail::evaluateRotatedNonicPotential(surfacePointMeters, unitNormal, regionalStrikeSecondaryWavelengthMeters,
                                              planetSeed, regionalStrikeSecondarySalt);
    const detail::RotatedPotentialSample beltPrimarySample = detail::evaluateRotatedNonicPotential(
        surfacePointMeters, unitNormal, regionalBeltPrimaryWavelengthMeters, planetSeed, regionalBeltPrimarySalt);
    const detail::RotatedPotentialSample beltSecondarySample = detail::evaluateRotatedNonicPotential(
        surfacePointMeters, unitNormal, regionalBeltSecondaryWavelengthMeters, planetSeed, regionalBeltSecondarySalt);
    const double orientationModulationValue =
        0.60 * beltPrimarySample.potentialValue - 0.40 * beltSecondarySample.potentialValue;

    bool hasValidMacroStrike = false;
    core::Vector3Double baseStrikeTangent =
        detail::projectTangentUnitVector(planetaryTruthSample.macroStrikeTangent, unitNormal, hasValidMacroStrike);
    if (hasValidMacroStrike) {
        const double deviationAngleRadians =
            regionalMaximumStrikeDeviationRadians *
            (0.58 * strikePrimarySample.potentialValue + 0.26 * strikeSecondarySample.potentialValue +
             0.16 * orientationModulationValue);
        baseStrikeTangent = detail::rotateUnitTangentAroundNormal(baseStrikeTangent, unitNormal, deviationAngleRadians);
    } else {
        const core::Vector3Double primaryCurl =
            core::computeCrossProduct(unitNormal, strikePrimarySample.worldTangentGradient);
        const core::Vector3Double secondaryCurl =
            core::computeCrossProduct(unitNormal, strikeSecondarySample.worldTangentGradient);
        const core::Vector3Double blendedCurl =
            core::addVectors(core::scaleVector(primaryCurl, 0.72), core::scaleVector(secondaryCurl, 0.28));
        bool validCurl = false;
        baseStrikeTangent = detail::projectTangentUnitVector(blendedCurl, unitNormal, validCurl);
        if (!validCurl) {
            const detail::RotatedPotentialSample fallbackPotential = detail::evaluateRotatedNonicPotential(
                surfacePointMeters, unitNormal, regionalStrikeCurlWavelengthMeters, planetSeed,
                regionalStrikeFallbackSalt);
            const core::Vector3Double fallbackCurl =
                core::computeCrossProduct(unitNormal, fallbackPotential.worldTangentGradient);
            baseStrikeTangent = detail::projectTangentUnitVector(fallbackCurl, unitNormal, validCurl);
        }
        if (!validCurl) {
            const core::Vector3Double referenceAxis = std::abs(unitNormal.coordinateY) < 0.9
                                                          ? core::Vector3Double{0.0, 1.0, 0.0}
                                                          : core::Vector3Double{1.0, 0.0, 0.0};
            baseStrikeTangent = detail::projectTangentUnitVector(core::computeCrossProduct(referenceAxis, unitNormal),
                                                                 unitNormal, validCurl);
        }
        baseStrikeTangent =
            detail::rotateUnitTangentAroundNormal(baseStrikeTangent, unitNormal, 0.24 * orientationModulationValue);
    }

    const double elevationAboveSeaLevelMeters =
        detail::sanitizeFiniteScalar(planetaryTruthSample.elevationAboveSeaLevelMeters, 0.0);
    const double crustalThicknessMeters =
        detail::sanitizeNonNegativeScalar(planetaryTruthSample.crustalThicknessMeters);
    const double surfaceSlopeTangent = detail::sanitizeNonNegativeScalar(planetaryTruthSample.surfaceSlopeTangent);
    const double regionalReliefMeters = detail::sanitizeNonNegativeScalar(planetaryTruthSample.regionalReliefMeters);
    const double tectonicStrainRate = std::abs(detail::sanitizeFiniteScalar(planetaryTruthSample.tectonicStrainRate));
    const double brittleDamageFraction = detail::sanitizeUnitScalar(planetaryTruthSample.brittleDamageFraction);

    const double elevationBeltDriver = detail::evaluateSmoothStep(450.0, 1'850.0, elevationAboveSeaLevelMeters);
    const double crustalBeltDriver = detail::evaluateSmoothStep(35'000.0, 48'000.0, crustalThicknessMeters);
    const double strainBeltDriver = detail::evaluateSmoothStep(1.5e-16, 2.5e-15, tectonicStrainRate);
    const double slopeBeltDriver = detail::evaluateSmoothStep(0.012, 0.085, surfaceSlopeTangent);
    const double reliefBeltDriver = detail::evaluateSmoothStep(300.0, 1'400.0, regionalReliefMeters);
    const double baseBeltStrength = std::clamp(
        std::max({elevationBeltDriver * std::max({crustalBeltDriver, strainBeltDriver, slopeBeltDriver,
                                                  detail::evaluateSmoothStep(0.08, 0.40, brittleDamageFraction)}),
                  0.85 * reliefBeltDriver * std::max(crustalBeltDriver, strainBeltDriver)}),
        0.0, 1.0);

    const double beltSpatialWave = 0.65 * beltPrimarySample.potentialValue + 0.35 * beltSecondarySample.potentialValue;
    const double beltSpatialModulator =
        std::clamp(0.54 + 0.46 * detail::evaluateSmoothStep(-0.65, 0.65, beltSpatialWave), 0.0, 1.0);
    const double orogenicBeltEnvelope =
        std::clamp(baseBeltStrength * beltSpatialModulator * submergedAttenuation, 0.0, 1.0);

    const detail::RotatedPotentialSample watershedPrimarySample =
        detail::evaluateRotatedNonicPotential(surfacePointMeters, unitNormal, regionalWatershedPrimaryWavelengthMeters,
                                              planetSeed, regionalWatershedPrimarySalt);
    const detail::RotatedPotentialSample watershedSecondarySample = detail::evaluateRotatedNonicPotential(
        surfacePointMeters, unitNormal, regionalWatershedSecondaryWavelengthMeters, planetSeed,
        regionalWatershedSecondarySalt);

    const double annualPrecipitationMeters =
        detail::sanitizeNonNegativeScalar(planetaryTruthSample.annualPrecipitationMeters);
    const double surfaceRunoffIntensity =
        detail::sanitizeNonNegativeScalar(planetaryTruthSample.surfaceRunoffIntensity);
    const double hydrologicSupply =
        std::clamp(std::max(detail::evaluateSmoothStep(0.08, 1.20, annualPrecipitationMeters),
                            detail::evaluateSmoothStep(0.05, 0.85, surfaceRunoffIntensity)),
                   0.0, 1.0);
    const double basinConcavity = std::clamp(
        0.62 * (0.5 + 0.5 * std::clamp(watershedPrimarySample.dimensionlessSurfaceLaplacian / 5.2, -1.0, 1.0)) +
            0.38 * (1.0 - detail::evaluateSmoothStep(-0.55, 0.55, watershedSecondarySample.potentialValue)),
        0.0, 1.0);
    const double watershedConvergenceFactor =
        std::clamp(basinConcavity * (0.28 + 0.72 * hydrologicSupply) * submergedAttenuation, 0.0, 1.0);

    const double lithifiedStrataFraction = detail::sanitizeUnitScalar(planetaryTruthSample.lithifiedStrataFraction);
    const double sedimentThicknessMeters =
        detail::sanitizeNonNegativeScalar(planetaryTruthSample.sedimentThicknessMeters);
    const double lithifiedTablelandSignal = detail::evaluateSmoothStep(18.0, 110.0, sedimentThicknessMeters) *
                                            detail::evaluateSmoothStep(0.35, 0.80, lithifiedStrataFraction);
    const double structuralWave =
        0.5 + 0.5 * std::clamp(0.55 * beltSecondarySample.potentialValue - 0.45 * strikePrimarySample.potentialValue,
                               -1.0, 1.0);
    const double rawStructuralIntensity = std::max({
        orogenicBeltEnvelope,
        0.85 * detail::evaluateSmoothStep(0.03, 0.35, brittleDamageFraction),
        0.80 * strainBeltDriver,
        0.72 * lithifiedTablelandSignal,
    });
    const double macroStructuralIntensity =
        std::clamp(rawStructuralIntensity * (0.60 + 0.40 * structuralWave) * submergedAttenuation, 0.0, 1.0);

    const PlanetaryCirculationWindSample circulationWind =
        evaluatePlanetaryCirculationWind(unitNormal, planetSeed, planetaryTruthSample.planetaryRotationSign);
    const PreservedImpactBasinSample preservedImpactBasin = evaluatePreservedImpactBasin(
        planetaryTruthSample, surfacePointMeters, unitNormal, orogenicBeltEnvelope, planetSeed);

    return RegionalFieldSample{
        .strikeDirectionTangent = baseStrikeTangent,
        .orogenicBeltEnvelope = orogenicBeltEnvelope,
        .watershedConvergenceFactor = watershedConvergenceFactor,
        .macroStructuralIntensity = macroStructuralIntensity,
        .prevailingWindTangent = circulationWind.prevailingWindTangent,
        .prevailingWindEastComponent = circulationWind.prevailingWindEastComponent,
        .prevailingWindNorthComponent = circulationWind.prevailingWindNorthComponent,
        .prevailingWindSpeedMetersPerSecond = circulationWind.prevailingWindSpeedMetersPerSecond,
        .preservedImpactBasinWeight = preservedImpactBasin.preservedImpactBasinWeight,
        .preservedImpactBasinRadiusMeters = preservedImpactBasin.preservedImpactBasinRadiusMeters,
        .preservedImpactBasinRadialNormalized = preservedImpactBasin.preservedImpactBasinRadialNormalized,
        .preservedImpactBasinOffsetTangent = preservedImpactBasin.preservedImpactBasinOffsetTangent,
    };
}

} // namespace derivean::engine::multiscaleField
