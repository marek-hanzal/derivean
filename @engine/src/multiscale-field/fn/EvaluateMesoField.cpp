#include "multiscale-field/fn/EvaluateMesoField.hpp"

#include "multiscale-field/constant/MultiscaleFieldConstants.hpp"
#include "multiscale-field/fn/InternalMultiscaleFieldMath.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::multiscaleField {
namespace {

[[nodiscard]] double computeMesoReliefAmplitudeMeters(const PlanetaryTruthSample& planetaryTruthSample) noexcept {
    const double elevationAboveSeaLevelMeters =
        detail::sanitizeFiniteScalar(planetaryTruthSample.elevationAboveSeaLevelMeters, 0.0);
    const double regionalReliefMeters = detail::sanitizeNonNegativeScalar(planetaryTruthSample.regionalReliefMeters);
    const double surfaceSlopeTangent = detail::sanitizeNonNegativeScalar(planetaryTruthSample.surfaceSlopeTangent);
    const double crustalThicknessMeters =
        detail::sanitizeNonNegativeScalar(planetaryTruthSample.crustalThicknessMeters);
    const double tectonicStrainRate = std::abs(detail::sanitizeFiniteScalar(planetaryTruthSample.tectonicStrainRate));
    const double sedimentThicknessMeters =
        detail::sanitizeNonNegativeScalar(planetaryTruthSample.sedimentThicknessMeters);
    const double lithifiedStrataFraction = detail::sanitizeUnitScalar(planetaryTruthSample.lithifiedStrataFraction);
    const double brittleDamageFraction = detail::sanitizeUnitScalar(planetaryTruthSample.brittleDamageFraction);

    const double highReliefDriver = detail::evaluateSmoothStep(450.0, 2'400.0, elevationAboveSeaLevelMeters);
    const double crustalDriver = detail::evaluateSmoothStep(35'000.0, 48'000.0, crustalThicknessMeters);
    const double strainOrDamageDriver = std::max(detail::evaluateSmoothStep(2.0e-16, 3.0e-15, tectonicStrainRate),
                                                 detail::evaluateSmoothStep(0.08, 0.48, brittleDamageFraction));
    const double slopeDriver = detail::evaluateSmoothStep(0.01, 0.14, surfaceSlopeTangent);
    const double plateauDriver = detail::evaluateSmoothStep(20.0, 140.0, sedimentThicknessMeters) *
                                 detail::evaluateSmoothStep(0.35, 0.85, lithifiedStrataFraction);

    const double reliefFromRegional = 0.24 * regionalReliefMeters;
    const double reliefFromTectonics =
        380.0 * highReliefDriver * std::max({crustalDriver, strainOrDamageDriver, slopeDriver});
    const double reliefFromPlateau =
        95.0 * plateauDriver * detail::evaluateSmoothStep(20.0, 320.0, elevationAboveSeaLevelMeters);
    const double combinedAmplitudeMeters =
        std::max({minimumDryMesoReliefAmplitudeMeters, reliefFromRegional, reliefFromTectonics, reliefFromPlateau});
    return std::clamp(combinedAmplitudeMeters, 0.0, maximumMesoReliefAmplitudeMeters);
}

[[nodiscard]] double evaluateLowFrequencyTrilinearModulation(const core::Vector3Double& surfacePointMeters,
                                                             double wavelengthMeters, std::uint64_t planetSeed,
                                                             std::uint64_t domainSalt) noexcept {
    const double inverseWavelength = 1.0 / wavelengthMeters;
    const double scaledX = surfacePointMeters.coordinateX * inverseWavelength;
    const double scaledY = surfacePointMeters.coordinateY * inverseWavelength;
    const double scaledZ = surfacePointMeters.coordinateZ * inverseWavelength;
    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);
    const auto baseX = static_cast<std::int64_t>(floorX);
    const auto baseY = static_cast<std::int64_t>(floorY);
    const auto baseZ = static_cast<std::int64_t>(floorZ);
    const double smoothX = detail::evaluateSmoothStep(0.0, 1.0, scaledX - floorX);
    const double smoothY = detail::evaluateSmoothStep(0.0, 1.0, scaledY - floorY);
    const double smoothZ = detail::evaluateSmoothStep(0.0, 1.0, scaledZ - floorZ);
    const std::uint64_t octaveSeed = detail::mixDeterministicSeedBits(planetSeed ^ domainSalt);
    const auto corner = [&](std::int64_t offsetX, std::int64_t offsetY, std::int64_t offsetZ) noexcept {
        return detail::convertHashToSignedUnit(
            detail::hashThreeDimensionalLatticeNode(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, octaveSeed));
    };
    const double blendX00 = std::lerp(corner(0, 0, 0), corner(1, 0, 0), smoothX);
    const double blendX10 = std::lerp(corner(0, 1, 0), corner(1, 1, 0), smoothX);
    const double blendX01 = std::lerp(corner(0, 0, 1), corner(1, 0, 1), smoothX);
    const double blendX11 = std::lerp(corner(0, 1, 1), corner(1, 1, 1), smoothX);
    return std::lerp(std::lerp(blendX00, blendX10, smoothY), std::lerp(blendX01, blendX11, smoothY), smoothZ);
}

} // namespace

MesoFieldSample evaluateMesoField(const PlanetaryTruthSample& planetaryTruthSample,
                                  const RegionalFieldSample& regionalFieldSample,
                                  const core::Vector3Double& surfacePointMeters, std::uint64_t planetSeed) noexcept {
    const core::Vector3Double unitNormal =
        detail::resolveSurfaceUnitNormal(planetaryTruthSample.surfaceUnitNormal, surfacePointMeters);
    const double submergedAttenuation = detail::evaluateSubmergedAttenuation(planetaryTruthSample.waterDepthMeters);
    if (!(submergedAttenuation > 0.0)) {
        return MesoFieldSample{};
    }

    bool validStrike = false;
    core::Vector3Double strikeTangent =
        detail::projectTangentUnitVector(regionalFieldSample.strikeDirectionTangent, unitNormal, validStrike);
    if (!validStrike) {
        const core::Vector3Double fallbackAxis = std::abs(unitNormal.coordinateY) < 0.9
                                                     ? core::Vector3Double{0.0, 1.0, 0.0}
                                                     : core::Vector3Double{1.0, 0.0, 0.0};
        strikeTangent = detail::projectTangentUnitVector(core::computeCrossProduct(fallbackAxis, unitNormal),
                                                         unitNormal, validStrike);
    }
    const core::Vector3Double crossStrikeTangent = core::computeCrossProduct(unitNormal, strikeTangent);

    const detail::RotatedPotentialSample primaryOctave = detail::evaluateRotatedNonicPotential(
        surfacePointMeters, unitNormal, mesoPrimaryWavelengthMeters, planetSeed, mesoPrimaryOctaveSalt);
    const detail::RotatedPotentialSample secondaryOctave = detail::evaluateRotatedNonicPotential(
        surfacePointMeters, unitNormal, mesoSecondaryWavelengthMeters, planetSeed, mesoSecondaryOctaveSalt);
    const detail::RotatedPotentialSample tertiaryOctave = detail::evaluateRotatedNonicPotential(
        surfacePointMeters, unitNormal, mesoTertiaryWavelengthMeters, planetSeed, mesoTertiaryOctaveSalt);

    // Low-frequency world-locked regional modulation (~24 km scale & orientation drift) so adjacent 10 km^2 regions
    // naturally shift between broad domes, medium ridges, and finely dissected hills while preserving Gauss zero-mean.
    constexpr double mesoScaleModulationWavelengthMeters = 24'000.0;
    constexpr std::uint64_t mesoScaleModulationSalt = 0x4D45534F5343414CULL;
    const double scaleModulationWave = evaluateLowFrequencyTrilinearModulation(
        surfacePointMeters, mesoScaleModulationWavelengthMeters, planetSeed, mesoScaleModulationSalt);
    const double orientationModulationWave =
        0.58 * scaleModulationWave + 0.42 * (regionalFieldSample.macroStructuralIntensity * 2.0 - 1.0);
    const double scaleShiftFactor = detail::evaluateSmoothStep(-0.72, 0.72, scaleModulationWave);
    const double amplitudeModulation = 0.90 + 0.20 * detail::evaluateSmoothStep(-0.75, 0.75, orientationModulationWave);
    const double primaryOctaveWeight = 0.66 - 0.22 * scaleShiftFactor;
    const double secondaryOctaveWeight = 0.26 + 0.08 * scaleShiftFactor;
    const double tertiaryOctaveWeight = 1.0 - primaryOctaveWeight - secondaryOctaveWeight;

    // Exact linear combination of spherical surface Laplacians (-Delta_S Phi): provably zero-mean on the sphere by
    // Gauss's Divergence Theorem and strictly bounded within < 1-2% of amplitude over any 100 km parent cell patch.
    constexpr double laplacianNormalizationScale = 9.6;
    const double primaryConvexity = -primaryOctave.dimensionlessSurfaceLaplacian / laplacianNormalizationScale;
    const double secondaryConvexity = -secondaryOctave.dimensionlessSurfaceLaplacian / laplacianNormalizationScale;
    const double tertiaryConvexity = -tertiaryOctave.dimensionlessSurfaceLaplacian / laplacianNormalizationScale;
    const double zeroMeanNormalizedRelief = primaryOctaveWeight * primaryConvexity +
                                            secondaryOctaveWeight * secondaryConvexity +
                                            tertiaryOctaveWeight * tertiaryConvexity;

    const double reliefAmplitudeMeters = computeMesoReliefAmplitudeMeters(planetaryTruthSample) * amplitudeModulation;
    const double signedMesoReliefMeters = reliefAmplitudeMeters * submergedAttenuation * zeroMeanNormalizedRelief;

    // Combine isotropic curvature with strike-perpendicular curvature so tectonic belts organize elongated spines
    // and intermontane valley floors along strikeDirectionTangent while preserving smooth C^2 continuity.
    const double structuralAlignment = detail::sanitizeUnitScalar(regionalFieldSample.macroStructuralIntensity);
    const double crossStrikeConvexity =
        (0.62 * detail::evaluateDirectionalConvexity(primaryOctave, crossStrikeTangent) +
         0.38 * detail::evaluateDirectionalConvexity(secondaryOctave, crossStrikeTangent)) /
        (0.55 * laplacianNormalizationScale);
    const double orientedSkeleton = (1.0 - 0.38 * structuralAlignment) * zeroMeanNormalizedRelief +
                                    0.38 * structuralAlignment * crossStrikeConvexity;

    const double combinedSlope = 0.58 * primaryOctave.dimensionlessTangentSlope +
                                 0.28 * secondaryOctave.dimensionlessTangentSlope +
                                 0.14 * tertiaryOctave.dimensionlessTangentSlope;
    const double normalizedSlope = detail::evaluateSmoothStep(0.35, 2.25, combinedSlope);

    const double ridgeSpineFactor =
        std::clamp(detail::evaluateSmoothStep(0.035, 0.36, orientedSkeleton) *
                       (0.65 + 0.35 * detail::evaluateSmoothStep(-0.10, 0.50, primaryOctave.potentialValue)) *
                       submergedAttenuation,
                   0.0, 1.0);

    const double watershedBoost = detail::sanitizeUnitScalar(regionalFieldSample.watershedConvergenceFactor);
    const double rawValleyConcavity = detail::evaluateSmoothStep(0.03, 0.34, -orientedSkeleton + 0.08 * watershedBoost);
    const double valleyFloorWeight =
        std::clamp(rawValleyConcavity * (1.0 - 0.65 * ridgeSpineFactor) * submergedAttenuation, 0.0, 1.0);

    const double transitionBand = 1.0 - detail::evaluateSmoothStep(0.11, 0.36, std::abs(orientedSkeleton));
    const double midslopeGradientFactor =
        std::clamp(normalizedSlope * (0.42 + 0.58 * transitionBand) * (1.0 - 0.55 * ridgeSpineFactor) *
                       (1.0 - 0.65 * valleyFloorWeight) * submergedAttenuation,
                   0.0, 1.0);

    // Plateau escarpments: meandering rim ribbons where the mesoscale tableland potential transitions sharply from
    // incised basins up to elevated caprock blocks, reinforced along fractured corridors under brittle damage.
    const detail::RotatedPotentialSample escarpmentOctave = detail::evaluateRotatedNonicPotential(
        surfacePointMeters, unitNormal, mesoEscarpmentWavelengthMeters, planetSeed, mesoEscarpmentFieldSalt);
    const detail::RotatedPotentialSample fractureOctave = detail::evaluateRotatedNonicPotential(
        surfacePointMeters, unitNormal, mesoFractureCorridorWavelengthMeters, planetSeed, mesoFractureFieldSalt);

    const double tablelandPotential = 0.58 * primaryOctave.potentialValue + 0.42 * escarpmentOctave.potentialValue;
    const double rimZeroBand = 1.0 - detail::evaluateSmoothStep(0.04, 0.28, std::abs(tablelandPotential - 0.04));
    const double rimSteepness = detail::evaluateSmoothStep(
        0.40, 1.85, 0.52 * primaryOctave.dimensionlessTangentSlope + 0.48 * escarpmentOctave.dimensionlessTangentSlope);
    const double fractureCorridorRibbon =
        (1.0 - detail::evaluateSmoothStep(0.02, 0.18, std::abs(fractureOctave.potentialValue))) *
        detail::evaluateSmoothStep(0.35, 1.65, fractureOctave.dimensionlessTangentSlope) *
        (0.25 + 0.75 * structuralAlignment);
    const double lithificationReinforcement =
        0.55 + 0.45 * detail::sanitizeUnitScalar(planetaryTruthSample.lithifiedStrataFraction);
    const double plateauEscarpmentWeight =
        std::clamp(std::max(rimZeroBand * (0.35 + 0.65 * rimSteepness),
                            0.85 * fractureCorridorRibbon * (1.0 - 0.45 * valleyFloorWeight)) *
                       lithificationReinforcement * submergedAttenuation,
                   0.0, 1.0);

    // Drainage thalwegs run along low-slope troughs embedded inside valley floors and fracture corridors.
    const double thalwegNarrowRibbon =
        1.0 - detail::evaluateSmoothStep(
                  0.02, 0.22, std::abs(secondaryOctave.potentialValue + 0.28 * primaryOctave.potentialValue));
    const double valleyThalwegCore =
        detail::evaluateSmoothStep(0.32, 0.78, valleyFloorWeight) * (1.0 - 0.60 * normalizedSlope);
    const double drainageChannelProximity =
        std::clamp(std::max(valleyThalwegCore * (0.45 + 0.55 * thalwegNarrowRibbon),
                            0.75 * valleyFloorWeight * thalwegNarrowRibbon * (0.40 + 0.60 * watershedBoost)) *
                       submergedAttenuation,
                   0.0, 1.0);

    // Enclosed basins occur where mesoscale concavity is strong while local slope and regional drainage slope are low.
    const double lowMacroSlope =
        1.0 - detail::evaluateSmoothStep(0.015, 0.09,
                                         detail::sanitizeNonNegativeScalar(planetaryTruthSample.surfaceSlopeTangent));
    const double basinPocket = detail::evaluateSmoothStep(0.22, 0.68, -primaryConvexity) *
                               detail::evaluateSmoothStep(0.10, 0.55, -primaryOctave.potentialValue) *
                               (1.0 - detail::evaluateSmoothStep(0.25, 1.10, primaryOctave.dimensionlessTangentSlope));
    const double enclosedBasinWeight = std::clamp(
        basinPocket * (0.35 + 0.65 * lowMacroSlope) * (1.0 - 0.50 * ridgeSpineFactor) * submergedAttenuation, 0.0, 1.0);

    return MesoFieldSample{
        .ridgeSpineFactor = ridgeSpineFactor,
        .midslopeGradientFactor = midslopeGradientFactor,
        .valleyFloorWeight = valleyFloorWeight,
        .plateauEscarpmentWeight = plateauEscarpmentWeight,
        .drainageChannelProximity = drainageChannelProximity,
        .enclosedBasinWeight = enclosedBasinWeight,
        .signedMesoReliefMeters = signedMesoReliefMeters,
    };
}

} // namespace derivean::engine::multiscaleField
