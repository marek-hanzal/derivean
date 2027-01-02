#include "crustal-impacts/fn/EvaluateBolideAtmosphericEntry.hpp"

#include "crustal-impacts/fn/BolideScreeningInternal.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::crustalImpacts {
namespace {

[[nodiscard]] double computeEffectiveIntactBoundaryDiameterMeters(double surfaceAirDensityKilogramsPerCubicMeter,
                                                                  double yieldStrengthPascals,
                                                                  double nominalSpeedSquared,
                                                                  double intactBreakupBoundaryDiameter) noexcept {
    const double yieldOverSpeedSquared = yieldStrengthPascals / nominalSpeedSquared;
    if (surfaceAirDensityKilogramsPerCubicMeter <= yieldOverSpeedSquared) {
        return std::numeric_limits<double>::infinity();
    }
    if (surfaceAirDensityKilogramsPerCubicMeter < std::numbers::e * yieldOverSpeedSquared) {
        const double onsetBreakupProduct = std::log(surfaceAirDensityKilogramsPerCubicMeter / yieldOverSpeedSquared);
        if (onsetBreakupProduct > 0.0) {
            const double onsetDiameter =
                intactBreakupBoundaryDiameter * (std::exp(onsetBreakupProduct - 1.0) / onsetBreakupProduct);
            return std::max(intactBreakupBoundaryDiameter, onsetDiameter);
        }
        return std::numeric_limits<double>::infinity();
    }
    return intactBreakupBoundaryDiameter;
}

[[nodiscard]] bool doesIntactBolideSurviveToCrater(const BolideAtmosphericScreeningContext& context,
                                                   double diameterMeters) noexcept {
    const double dragDensityScale =
        (1.5 * bolideAtmosphericDragCoefficient * context.scaleHeightMeters) /
        (context.projectileDensityKilogramsPerCubicMeter * diameterMeters * context.sineEntryAngle);
    const double surfaceSpeed =
        context.nominalSpeedMetersPerSecond *
        std::exp(-std::min(0.5 * dragDensityScale * context.surfaceAirDensityKilogramsPerCubicMeter, 700.0));
    if (surfaceSpeed < minimumCrateringSurfaceSpeedMetersPerSecond) {
        return false;
    }
    if (context.minimumTargetCraterDiameterMeters > 0.0) {
        return computeVacuumCraterFinalDiameterMeters(
                   diameterMeters, context.projectileDensityKilogramsPerCubicMeter,
                   context.targetDensityKilogramsPerCubicMeter, context.surfaceGravityMetersPerSecondSquared,
                   surfaceSpeed, context.sineEntryAngle) >= context.minimumTargetCraterDiameterMeters;
    }
    return true;
}

} // namespace

namespace detail {

BolideAtmosphericEntryResult evaluateScreeningEntryAtDiameter(const BolideAtmosphericScreeningContext& context,
                                                              double diameterMeters) noexcept {
    const double mass = context.projectileDensityKilogramsPerCubicMeter * (std::numbers::pi / 6.0) * diameterMeters *
                        diameterMeters * diameterMeters;
    PhysicalBolideImpactEvent probe{};
    probe.projectileMassKilograms = mass;
    probe.projectileDensityKilogramsPerCubicMeter = context.projectileDensityKilogramsPerCubicMeter;
    probe.impactSpeedMetersPerSecond = context.nominalSpeedMetersPerSecond;
    probe.impactAngleRadians = context.entryAngleRadians;
    probe.kineticEnergyJoules = 0.5 * mass * context.nominalSpeedMetersPerSecond * context.nominalSpeedMetersPerSecond;
    return evaluateBolideAtmosphericEntry(probe, context.surfaceAirDensityKilogramsPerCubicMeter,
                                          context.scaleHeightMeters);
}

bool doesBolideSurviveToCrater(const BolideAtmosphericScreeningContext& context, double diameterMeters) noexcept {
    const auto entry = evaluateScreeningEntryAtDiameter(context, diameterMeters);
    if (entry.airburstOccurred ||
        entry.surfaceImpactSpeedMetersPerSecond < minimumCrateringSurfaceSpeedMetersPerSecond) {
        return false;
    }
    if (context.minimumTargetCraterDiameterMeters > 0.0) {
        return computeVacuumCraterFinalDiameterMeters(
                   diameterMeters, context.projectileDensityKilogramsPerCubicMeter,
                   context.targetDensityKilogramsPerCubicMeter, context.surfaceGravityMetersPerSecondSquared,
                   entry.surfaceImpactSpeedMetersPerSecond,
                   context.sineEntryAngle) >= context.minimumTargetCraterDiameterMeters;
    }
    return true;
}

} // namespace detail

// Evaluates the exact three-regime broken power-law atmospheric entry transmission fraction in [0, 1] for one species
// across projectile diameter interval [minimumDiameterMeters, maximumDiameterMeters].
double computeSpeciesAtmosphericTransmissionOnProjectileRange(
    double surfaceAirDensityKilogramsPerCubicMeter, double scaleHeightMeters, double nominalSpeedMetersPerSecond,
    double entryAngleRadians, double projectileDensityKilogramsPerCubicMeter, double minimumDiameterMeters,
    double maximumDiameterMeters, double minimumTargetCraterDiameterMeters, double surfaceGravityMetersPerSecondSquared,
    double targetDensityKilogramsPerCubicMeter) noexcept {
    if (!std::isfinite(maximumDiameterMeters) || !std::isfinite(minimumDiameterMeters) ||
        !(maximumDiameterMeters > minimumDiameterMeters) || !(minimumDiameterMeters > 0.0) ||
        !std::isfinite(nominalSpeedMetersPerSecond) ||
        !(nominalSpeedMetersPerSecond > minimumCrateringSurfaceSpeedMetersPerSecond) ||
        !std::isfinite(projectileDensityKilogramsPerCubicMeter) || !(projectileDensityKilogramsPerCubicMeter > 0.0)) {
        return 0.0;
    }
    const double totalCumulativeSpan = evaluateModernEarthNormalizedCumulativeRate(minimumDiameterMeters) -
                                       evaluateModernEarthNormalizedCumulativeRate(maximumDiameterMeters);
    if (!(totalCumulativeSpan > 0.0)) {
        return 0.0;
    }

    const BolideAtmosphericScreeningContext context{
        .surfaceAirDensityKilogramsPerCubicMeter = surfaceAirDensityKilogramsPerCubicMeter,
        .scaleHeightMeters = std::max(scaleHeightMeters, 100.0),
        .nominalSpeedMetersPerSecond = nominalSpeedMetersPerSecond,
        .entryAngleRadians = entryAngleRadians,
        .sineEntryAngle = std::clamp(std::sin(entryAngleRadians), 1.0e-3, 1.0),
        .projectileDensityKilogramsPerCubicMeter = projectileDensityKilogramsPerCubicMeter,
        .minimumTargetCraterDiameterMeters = minimumTargetCraterDiameterMeters,
        .surfaceGravityMetersPerSecondSquared = surfaceGravityMetersPerSecondSquared,
        .targetDensityKilogramsPerCubicMeter = targetDensityKilogramsPerCubicMeter,
    };

    const double yieldStrength = computeBolideYieldStrengthPascals(projectileDensityKilogramsPerCubicMeter);
    const double nominalSpeedSquared = nominalSpeedMetersPerSecond * nominalSpeedMetersPerSecond;
    const double intactBreakupBoundaryDiameter =
        (1.5 * std::numbers::e * bolideAtmosphericDragCoefficient * context.scaleHeightMeters * yieldStrength) /
        (projectileDensityKilogramsPerCubicMeter * context.sineEntryAngle * nominalSpeedSquared);
    const double effectiveIntactBoundaryDiameter = computeEffectiveIntactBoundaryDiameterMeters(
        surfaceAirDensityKilogramsPerCubicMeter, yieldStrength, nominalSpeedSquared, intactBreakupBoundaryDiameter);
    double survivingCumulativeSpan = 0.0;

    // 1. Intact sub-interval [minimumDiameter, min(effectiveIntactBoundaryDiameter, maximumDiameter)].
    const double intactUpperDiameter = std::min(effectiveIntactBoundaryDiameter, maximumDiameterMeters);
    if (intactUpperDiameter > minimumDiameterMeters) {
        if (minimumTargetCraterDiameterMeters > 0.0) {
            if (doesIntactBolideSurviveToCrater(context, intactUpperDiameter)) {
                const auto survivesIntact = [&](double diameterMeters) noexcept {
                    return doesIntactBolideSurviveToCrater(context, diameterMeters);
                };
                const double intactLowerDiameter =
                    survivesIntact(minimumDiameterMeters)
                        ? minimumDiameterMeters
                        : detail::bisectLogarithmicSurvivalBoundary(minimumDiameterMeters, intactUpperDiameter, true,
                                                                    survivesIntact);
                if (intactUpperDiameter > intactLowerDiameter) {
                    survivingCumulativeSpan += evaluateModernEarthNormalizedCumulativeRate(intactLowerDiameter) -
                                               evaluateModernEarthNormalizedCumulativeRate(intactUpperDiameter);
                }
            }
        } else {
            const double speedLogarithmRatio =
                std::log(nominalSpeedMetersPerSecond / minimumCrateringSurfaceSpeedMetersPerSecond);
            const double intactMinimumSurvivalDiameter =
                (0.75 * bolideAtmosphericDragCoefficient * context.scaleHeightMeters *
                 surfaceAirDensityKilogramsPerCubicMeter) /
                (projectileDensityKilogramsPerCubicMeter * context.sineEntryAngle * speedLogarithmRatio);
            const double intactLowerDiameter = std::max(minimumDiameterMeters, intactMinimumSurvivalDiameter);
            if (intactUpperDiameter > intactLowerDiameter) {
                survivingCumulativeSpan += evaluateModernEarthNormalizedCumulativeRate(intactLowerDiameter) -
                                           evaluateModernEarthNormalizedCumulativeRate(intactUpperDiameter);
            }
        }
    }

    // 2. Fragmentation sub-interval [max(minimumDiameter, effectiveIntactBoundaryDiameter), maximumDiameter].
    const double fragmentedSearchLower = std::max(minimumDiameterMeters, effectiveIntactBoundaryDiameter);
    if (fragmentedSearchLower < maximumDiameterMeters) {
        survivingCumulativeSpan += detail::evaluateFragmentedRegimeSurvivingSpan(
            context, fragmentedSearchLower, maximumDiameterMeters, intactBreakupBoundaryDiameter, yieldStrength);
    }

    return std::clamp(survivingCumulativeSpan / totalCumulativeSpan, 0.0, 1.0);
}

} // namespace derivean::simulation::crustalImpacts
