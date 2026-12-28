#include "mesoscale-incision/fn/EvaluateHorizonMaterialProperties.hpp"

#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"

#include <algorithm>
#include <glm/geometric.hpp>

namespace derivean::engine::mesoscaleIncision {

void applyIntrusionMaterialOverride(EvaluatedHorizonProperties& properties, double intrusionOccupancyFraction,
                                    double carrierFluidDensityKilogramsPerCubicMeter,
                                    double carrierFluidDynamicViscosityPascalSeconds,
                                    double surfaceGravityMetersPerSecondSquared) noexcept {
    const double intrusionOccupancy = std::clamp(intrusionOccupancyFraction, 0.0, 1.0);
    if (!(intrusionOccupancy > 1.0e-5)) {
        return;
    }
    const double competentErodibility = referenceStreamPowerErodibilityPerYear * 0.48;
    properties.streamPowerErodibilityPerYear = properties.streamPowerErodibilityPerYear * (1.0 - intrusionOccupancy) +
                                               competentErodibility * intrusionOccupancy;
    properties.competenceFraction =
        properties.competenceFraction * (1.0 - intrusionOccupancy) + 0.88 * intrusionOccupancy;
    properties.criticalHillslopeGradient = properties.criticalHillslopeGradient * (1.0 - intrusionOccupancy) +
                                           maximumCriticalHillslopeGradient * intrusionOccupancy;

    // Solidified intrusive core acts as a dense low-permeability hydraulic barrier compartmentalizing pore flow.
    const double remainingHostConductance = (1.0 - intrusionOccupancy) * (1.0 - intrusionOccupancy);
    constexpr double intrusionCorePermeabilitySquareMeters = 1.0e-20;
    properties.matrixPermeabilitySquareMeters =
        properties.matrixPermeabilitySquareMeters * remainingHostConductance +
        intrusionCorePermeabilitySquareMeters * (1.0 - remainingHostConductance);
    properties.horizontalFracturePermeabilitySquareMeters *= remainingHostConductance;
    properties.verticalFracturePermeabilitySquareMeters *= remainingHostConductance;
    properties.effectiveHorizontalPermeabilitySquareMeters =
        properties.matrixPermeabilitySquareMeters + properties.horizontalFracturePermeabilitySquareMeters;
    properties.effectiveVerticalPermeabilitySquareMeters =
        properties.matrixPermeabilitySquareMeters + properties.verticalFracturePermeabilitySquareMeters;
    const double mobilityFactorPerMeterSecond = (std::max(carrierFluidDensityKilogramsPerCubicMeter, 1.0) *
                                                 std::max(surfaceGravityMetersPerSecondSquared, 0.0)) /
                                                std::max(carrierFluidDynamicViscosityPascalSeconds, 1.0e-9);
    properties.horizontalHydraulicConductivityMetersPerSecond =
        properties.effectiveHorizontalPermeabilitySquareMeters * mobilityFactorPerMeterSecond;
    properties.verticalHydraulicConductivityMetersPerSecond =
        properties.effectiveVerticalPermeabilitySquareMeters * mobilityFactorPerMeterSecond;
}

EvaluatedHorizonProperties sampleExposedHorizonAtElevation(
    const StratifiedHorizonProfile& profile, double localEastMeters, double localNorthMeters, double elevationMeters,
    const brittleDiscontinuity::StructuralFieldEvaluation& structuralEvaluation, const glm::dvec3& eastUnitDirection,
    const glm::dvec3& northUnitDirection, const glm::dvec3& beddingNormalUnit, const glm::dvec3& strikeUnit,
    double signedHorizontalConvergencePerSecond, double carrierFluidDensityKilogramsPerCubicMeter,
    double carrierFluidDynamicViscosityPascalSeconds, double surfaceGravityMetersPerSecondSquared,
    std::uint32_t* outHorizonIndex, double* outDistanceToLowerContactMeters) noexcept {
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
    // Apply full 3D inverse Lagrangian mapping x_restored = x - Delta_u(x), including horizontal slip on tilted beds.
    const double restoredEastMeters =
        localEastMeters - glm::dot(structuralEvaluation.totalMaterialDisplacementMeters, eastUnitDirection);
    const double restoredNorthMeters =
        localNorthMeters - glm::dot(structuralEvaluation.totalMaterialDisplacementMeters, northUnitDirection);
    const double beddingTiltOffsetMeters =
        restoredEastMeters * profile.beddingDipGradientEast + restoredNorthMeters * profile.beddingDipGradientNorth;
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
    applyIntrusionMaterialOverride(properties, structuralEvaluation.intrusionBody.intrusionOccupancyFraction,
                                   carrierFluidDensityKilogramsPerCubicMeter, carrierFluidDynamicViscosityPascalSeconds,
                                   surfaceGravityMetersPerSecondSquared);
    return properties;
}

} // namespace derivean::engine::mesoscaleIncision
