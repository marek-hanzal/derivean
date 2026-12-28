#include "brittle-discontinuity/fn/EvaluateBrittleDiscontinuityField.hpp"

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec3.hpp>

namespace derivean::engine::brittleDiscontinuity {

ShearDiscontinuityPlane synthesizeShellDiscontinuityPlane(const StructuralShellSite& shellSite,
                                                          const TectonicStrainRegimeInput& siteRegimeInput,
                                                          bool isMacroScaleTier) noexcept {
    const std::uint64_t geometryHash =
        finalizeDeterministicBitMix(shellSite.deterministicHashBits ^ 0xA0761D6478BD642FULL);
    const double strikeLengthFraction = extractNormalizedUnitSample(geometryHash, 0U);
    const double dipSampleFraction = extractNormalizedUnitSample(geometryHash, 16U);
    const double aspectRatioFraction = extractNormalizedUnitSample(geometryHash, 32U);
    const double slipScaleFraction = extractNormalizedUnitSample(geometryHash, 48U);
    const bool flipDipPolarity = ((shellSite.deterministicHashBits >> 63U) & 1ULL) != 0ULL;

    const double strikeLowerMeters = isMacroScaleTier ? macroStrikeLengthLowerMeters : mesoStrikeLengthLowerMeters;
    const double strikeUpperMeters = isMacroScaleTier ? macroStrikeLengthUpperMeters : mesoStrikeLengthUpperMeters;
    const double strikeLengthMeters =
        strikeLowerMeters + (strikeUpperMeters - strikeLowerMeters) * strikeLengthFraction;
    const double downDipWidthMeters =
        strikeLengthMeters *
        (minimumDownDipAspectRatio + (maximumDownDipAspectRatio - minimumDownDipAspectRatio) * aspectRatioFraction);

    const double normalizedConvergence =
        siteRegimeInput.signedHorizontalConvergencePerSecond / referenceConvergenceRatePerSecond;
    const double normalizedShearRate =
        std::max(0.0, siteRegimeInput.shearStrainRatePerSecond) / referenceShearStrainRatePerSecond;
    const double absoluteConvergence = std::abs(normalizedConvergence);

    // Smooth C^1 regime weights eliminate step cliffs across convergence == 0 and transcurrent transitions.
    const double dipSlipPolarity =
        normalizedConvergence / std::hypot(normalizedConvergence, std::max(0.25, normalizedShearRate));
    const double strikeSlipWeight =
        normalizedShearRate / std::hypot(normalizedShearRate, std::max(0.25, absoluteConvergence));
    const double compressionBlend = 0.5 * (1.0 + normalizedConvergence / std::hypot(normalizedConvergence, 0.35));
    const double transcurrentBlend = evaluateSmoothRamp(0.35, 0.85, strikeSlipWeight);

    const double dipSlipLowerRadians =
        extensionalDipLowerRadians + (compressionalDipLowerRadians - extensionalDipLowerRadians) * compressionBlend;
    const double dipSlipUpperRadians =
        extensionalDipUpperRadians + (compressionalDipUpperRadians - extensionalDipUpperRadians) * compressionBlend;
    const double dipLowerRadians =
        dipSlipLowerRadians + (transcurrentDipLowerRadians - dipSlipLowerRadians) * transcurrentBlend;
    const double dipUpperRadians =
        dipSlipUpperRadians + (transcurrentDipUpperRadians - dipSlipUpperRadians) * transcurrentBlend;

    const double dipAngleRadians = std::clamp(dipLowerRadians + (dipUpperRadians - dipLowerRadians) * dipSampleFraction,
                                              minimumDipAngleRadians, maximumDipAngleRadians);
    const double sineDipAngle = std::sin(dipAngleRadians);
    const double lowerEdgeDepthMeters = downDipWidthMeters * sineDipAngle;

    const double brittleGate = evaluateSmoothRamp(0.08, 0.70, siteRegimeInput.brittleDamageFraction);
    const double strainGate = evaluateSmoothRamp(0.05, 1.80, std::hypot(absoluteConvergence, normalizedShearRate));
    const double activationGate = brittleGate * strainGate;
    const double tierSlipFactor = isMacroScaleTier ? 1.0 : 0.35;
    const double fullScaleVerticalOffsetMeters =
        (minimumVerticalScarpOffsetMeters + (maximumVerticalScarpOffsetMeters - minimumVerticalScarpOffsetMeters) *
                                                std::clamp(0.35 + 0.65 * slipScaleFraction, 0.0, 1.0)) *
        tierSlipFactor;
    const double targetVerticalOffsetMeters = fullScaleVerticalOffsetMeters * activationGate;

    const double dipSlipMeters = dipSlipPolarity * (targetVerticalOffsetMeters / std::max(sineDipAngle, 0.25));
    const double strikeSlipSign = ((geometryHash >> 62U) & 1ULL) != 0ULL ? 1.0 : -1.0;
    const double strikeSlipMeters = strikeSlipSign * strikeSlipWeight * targetVerticalOffsetMeters * 1.4;

    glm::dvec3 strikeUnit{};
    glm::dvec3 upDipHorizontalUnit{};
    glm::dvec3 radialUpUnit{};
    const glm::dvec3 orientedStrikeSeed =
        flipDipPolarity ? -siteRegimeInput.principalStrikeUnitDirection : siteRegimeInput.principalStrikeUnitDirection;
    buildRightHandedTangentBasis(shellSite.originUnitDirection, orientedStrikeSeed, strikeUnit, upDipHorizontalUnit,
                                 radialUpUnit);

    const double crushedHalfWidthMeters =
        std::clamp(0.004 * strikeLengthMeters, minimumCrushedZoneHalfWidthMeters, maximumCrushedZoneHalfWidthMeters);
    const double crushedPeakDamage =
        std::clamp((0.35 + 0.40 * brittleGate) * activationGate, 0.0, maximumCrushedZoneDamageAddition);

    return ShearDiscontinuityPlane{
        .centerOriginDirection = shellSite.originUnitDirection,
        .strikeUnitDirection = strikeUnit,
        .upDipHorizontalUnitDirection = upDipHorizontalUnit,
        .radialUpUnitDirection = radialUpUnit,
        .referenceElevationMeters = siteRegimeInput.referenceDatumElevationMeters,
        .strikeLengthMeters = strikeLengthMeters,
        .downDipWidthMeters = downDipWidthMeters,
        .lowerEdgeDepthMeters = lowerEdgeDepthMeters,
        .dipAngleRadians = dipAngleRadians,
        .strikeSlipMeters = strikeSlipMeters,
        .dipSlipMeters = dipSlipMeters,
        .tensileOpeningMeters = 0.0,
        .poissonRatio = defaultElasticPoissonRatio,
        .crushedZoneHalfWidthMeters = crushedHalfWidthMeters,
        .crushedZonePeakDamageFraction = crushedPeakDamage,
        .supportPlateauRadiusMeters = isMacroScaleTier ? macroShearPlateauRadiusMeters : mesoShearPlateauRadiusMeters,
        .supportCutoffRadiusMeters = isMacroScaleTier ? macroShearSupportRadiusMeters : mesoShearSupportRadiusMeters,
    };
}

} // namespace derivean::engine::brittleDiscontinuity
