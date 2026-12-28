#include "mesoscale-incision/fn/EvaluateHorizonMaterialProperties.hpp"

#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"

#include <algorithm>

namespace derivean::engine::mesoscaleIncision {

EvaluatedHorizonProperties sampleExposedHorizonAtElevation(
    const StratifiedHorizonProfile& profile, double localEastMeters, double localNorthMeters, double elevationMeters,
    const brittleDiscontinuity::StructuralFieldEvaluation& structuralEvaluation, const glm::dvec3& beddingNormalUnit,
    const glm::dvec3& strikeUnit, double signedHorizontalConvergencePerSecond,
    double carrierFluidDensityKilogramsPerCubicMeter, double carrierFluidDynamicViscosityPascalSeconds,
    double surfaceGravityMetersPerSecondSquared, std::uint32_t* outHorizonIndex,
    double* outDistanceToLowerContactMeters) noexcept {
    if (profile.horizonCount == 0U) {
        if (outHorizonIndex != nullptr) {
            *outHorizonIndex = 0U;
        }
        if (outDistanceToLowerContactMeters != nullptr) {
            *outDistanceToLowerContactMeters = 1.0e9;
        }
        return EvaluatedHorizonProperties{};
    }

    const std::uint32_t boundedCount = std::min(profile.horizonCount, maximumStratigraphicHorizonsPerColumn);
    const double beddingTiltOffsetMeters =
        localEastMeters * profile.beddingDipGradientEast + localNorthMeters * profile.beddingDipGradientNorth;
    const double stratigraphicElevationMeters = elevationMeters - structuralEvaluation.verticalShearOffsetMeters -
                                                structuralEvaluation.foldField.stratigraphicVerticalWarpMeters -
                                                beddingTiltOffsetMeters;

    double runningBottomElevationMeters = profile.baseElevationMeters;
    std::uint32_t selectedIndex = 0U;
    double distanceToLowerContactMeters = 1.0e9;
    bool foundHorizon = false;

    for (std::uint32_t horizonIndex = 0U; horizonIndex < boundedCount; ++horizonIndex) {
        const double thicknessMeters = computeStratifiedHorizonThicknessMeters(profile.horizons[horizonIndex]);
        const double topElevationMeters = runningBottomElevationMeters + thicknessMeters;
        if (stratigraphicElevationMeters <= topElevationMeters || horizonIndex + 1U == boundedCount) {
            selectedIndex = horizonIndex;
            if (horizonIndex > 0U) {
                distanceToLowerContactMeters =
                    std::max(0.0, stratigraphicElevationMeters - runningBottomElevationMeters);
            } else {
                distanceToLowerContactMeters = 1.0e9;
            }
            foundHorizon = true;
            break;
        }
        runningBottomElevationMeters = topElevationMeters;
    }
    if (!foundHorizon) {
        selectedIndex = boundedCount - 1U;
    }

    if (outHorizonIndex != nullptr) {
        *outHorizonIndex = selectedIndex;
    }
    if (outDistanceToLowerContactMeters != nullptr) {
        *outDistanceToLowerContactMeters = distanceToLowerContactMeters;
    }

    EvaluatedHorizonProperties properties = evaluateStratifiedHorizonProperties(
        profile.horizons[selectedIndex], beddingNormalUnit, strikeUnit, signedHorizontalConvergencePerSecond,
        structuralEvaluation.crushedZoneDamageAddition, structuralEvaluation.intrusionBody.contactCementationBoost,
        carrierFluidDensityKilogramsPerCubicMeter, carrierFluidDynamicViscosityPascalSeconds,
        surfaceGravityMetersPerSecondSquared);

    // Cross-cutting solidified intrusion core locally replaces host erodibility with dense competent solid matrix.
    const double intrusionOccupancy =
        std::clamp(structuralEvaluation.intrusionBody.intrusionOccupancyFraction, 0.0, 1.0);
    if (intrusionOccupancy > 1.0e-5) {
        const double competentErodibility = referenceStreamPowerErodibilityPerYear * 0.48;
        properties.streamPowerErodibilityPerYear =
            properties.streamPowerErodibilityPerYear * (1.0 - intrusionOccupancy) +
            competentErodibility * intrusionOccupancy;
        properties.competenceFraction =
            properties.competenceFraction * (1.0 - intrusionOccupancy) + 0.88 * intrusionOccupancy;
        properties.criticalHillslopeGradient = properties.criticalHillslopeGradient * (1.0 - intrusionOccupancy) +
                                               maximumCriticalHillslopeGradient * intrusionOccupancy;
    }

    return properties;
}

} // namespace derivean::engine::mesoscaleIncision
