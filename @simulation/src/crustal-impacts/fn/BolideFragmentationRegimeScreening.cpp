#include "crustal-impacts/fn/BolideScreeningInternal.hpp"

#include "crustal-impacts/fn/EvaluateBolideAtmosphericEntry.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalImpacts::detail {
namespace {

[[nodiscard]] double solvePeakAirburstDiameterMeters(double intactBreakupBoundaryDiameter,
                                                     double nominalSpeedMetersPerSecond, double yieldStrengthPascals,
                                                     double projectileDensityKilogramsPerCubicMeter) noexcept {
    const double pancakeSpreadRoot = std::sqrt(bolidePancakeDisruptionFactor * bolidePancakeDisruptionFactor - 1.0);
    const double spreadingDimensionlessParameter =
        (0.75 * pancakeSpreadRoot / nominalSpeedMetersPerSecond) *
        std::sqrt((bolideAtmosphericDragCoefficient * yieldStrengthPascals) / projectileDensityKilogramsPerCubicMeter);
    const double rightHandScale = 2.0 * spreadingDimensionlessParameter;
    double peakRoot = 0.5;
    for (int iteration = 0; iteration < 12; ++iteration) {
        const double halfExponential = std::exp(-0.5 * peakRoot);
        const double residual = peakRoot * peakRoot * halfExponential - rightHandScale * (1.0 - peakRoot);
        const double derivative = peakRoot * (2.0 - 0.5 * peakRoot) * halfExponential + rightHandScale;
        const double nextRoot = std::clamp(peakRoot - residual / std::max(derivative, 1.0e-15), 1.0e-12, 1.0 - 1.0e-12);
        if (std::abs(nextRoot - peakRoot) <= 1.0e-15) {
            peakRoot = nextRoot;
            break;
        }
        peakRoot = nextRoot;
    }
    return intactBreakupBoundaryDiameter * (std::exp(peakRoot - 1.0) / peakRoot);
}

[[nodiscard]] double evaluateDeceleratedCraterDiameter(const BolideAtmosphericScreeningContext& context,
                                                       double diameterMeters) noexcept {
    const auto entry = evaluateScreeningEntryAtDiameter(context, diameterMeters);
    if (entry.airburstOccurred ||
        entry.surfaceImpactSpeedMetersPerSecond < minimumCrateringSurfaceSpeedMetersPerSecond) {
        return 0.0;
    }
    return computeVacuumCraterFinalDiameterMeters(
        diameterMeters, context.projectileDensityKilogramsPerCubicMeter, context.targetDensityKilogramsPerCubicMeter,
        context.surfaceGravityMetersPerSecondSquared, entry.surfaceImpactSpeedMetersPerSecond, context.sineEntryAngle);
}

[[nodiscard]] double evaluateAscendingSearchObjective(const BolideAtmosphericScreeningContext& context,
                                                      double diameterMeters) noexcept {
    const auto entry = evaluateScreeningEntryAtDiameter(context, diameterMeters);
    if (entry.airburstOccurred) {
        // Strictly decreasing with airburst altitude on ascending-z_b so golden-section search never stalls on a
        // flat zero plateau when an airburst region covers a wide suffix of [fragmentedSearchLower, ascendingUpper].
        return -1.0e6 - std::max(entry.airburstAltitudeMeters, 0.0);
    }
    if (entry.surfaceImpactSpeedMetersPerSecond < minimumCrateringSurfaceSpeedMetersPerSecond) {
        return entry.surfaceImpactSpeedMetersPerSecond - minimumCrateringSurfaceSpeedMetersPerSecond;
    }
    return computeVacuumCraterFinalDiameterMeters(
        diameterMeters, context.projectileDensityKilogramsPerCubicMeter, context.targetDensityKilogramsPerCubicMeter,
        context.surfaceGravityMetersPerSecondSquared, entry.surfaceImpactSpeedMetersPerSecond, context.sineEntryAngle);
}

[[nodiscard]] double searchGoldenSectionMaximumDiameter(const BolideAtmosphericScreeningContext& context,
                                                        double lowerDiameterMeters,
                                                        double upperDiameterMeters) noexcept {
    constexpr double goldenRatioConjugate = 0.6180339887498948482;
    double searchLowerLogarithm = std::log(lowerDiameterMeters);
    double searchUpperLogarithm = std::log(upperDiameterMeters);
    double leftInteriorLogarithm =
        searchUpperLogarithm - goldenRatioConjugate * (searchUpperLogarithm - searchLowerLogarithm);
    double rightInteriorLogarithm =
        searchLowerLogarithm + goldenRatioConjugate * (searchUpperLogarithm - searchLowerLogarithm);
    double leftObjective = evaluateAscendingSearchObjective(context, std::exp(leftInteriorLogarithm));
    double rightObjective = evaluateAscendingSearchObjective(context, std::exp(rightInteriorLogarithm));
    for (int iteration = 0; iteration < 40; ++iteration) {
        if (leftObjective < rightObjective) {
            searchLowerLogarithm = leftInteriorLogarithm;
            leftInteriorLogarithm = rightInteriorLogarithm;
            leftObjective = rightObjective;
            rightInteriorLogarithm =
                searchLowerLogarithm + goldenRatioConjugate * (searchUpperLogarithm - searchLowerLogarithm);
            rightObjective = evaluateAscendingSearchObjective(context, std::exp(rightInteriorLogarithm));
        } else {
            searchUpperLogarithm = rightInteriorLogarithm;
            rightInteriorLogarithm = leftInteriorLogarithm;
            rightObjective = leftObjective;
            leftInteriorLogarithm =
                searchUpperLogarithm - goldenRatioConjugate * (searchUpperLogarithm - searchLowerLogarithm);
            leftObjective = evaluateAscendingSearchObjective(context, std::exp(leftInteriorLogarithm));
        }
    }
    return std::exp(0.5 * (searchLowerLogarithm + searchUpperLogarithm));
}

} // namespace

double evaluateFragmentedRegimeSurvivingSpan(const BolideAtmosphericScreeningContext& context,
                                             double fragmentedSearchLower, double maximumDiameterMeters,
                                             double intactBreakupBoundaryDiameter,
                                             double yieldStrengthPascals) noexcept {
    const auto survivesToCrater = [&](double diameterMeters) noexcept {
        return doesBolideSurviveToCrater(context, diameterMeters);
    };
    const double peakAirburstDiameter =
        solvePeakAirburstDiameterMeters(intactBreakupBoundaryDiameter, context.nominalSpeedMetersPerSecond,
                                        yieldStrengthPascals, context.projectileDensityKilogramsPerCubicMeter);
    double survivingCumulativeSpan = 0.0;

    // 2a. Ascending-z_b sub-interval [fragmentedSearchLower, min(peakAirburstDiameter, maximumDiameter)]:
    const double ascendingUpper = std::min(peakAirburstDiameter, maximumDiameterMeters);
    if (ascendingUpper > fragmentedSearchLower) {
        const double ascendingProbeLower = std::min(ascendingUpper, fragmentedSearchLower * (1.0 + 1.0e-9));
        if (context.minimumTargetCraterDiameterMeters > 0.0) {
            double bestDiameterMeters = ascendingProbeLower;
            double bestCraterDiameterMeters = evaluateDeceleratedCraterDiameter(context, ascendingProbeLower);
            const double upperCraterDiameterMeters = evaluateDeceleratedCraterDiameter(context, ascendingUpper);
            if (upperCraterDiameterMeters > bestCraterDiameterMeters) {
                bestDiameterMeters = ascendingUpper;
                bestCraterDiameterMeters = upperCraterDiameterMeters;
            }
            if (ascendingUpper > ascendingProbeLower) {
                const double candidateBestDiameter =
                    searchGoldenSectionMaximumDiameter(context, ascendingProbeLower, ascendingUpper);
                const double candidateCraterDiameter =
                    evaluateDeceleratedCraterDiameter(context, candidateBestDiameter);
                if (candidateCraterDiameter > bestCraterDiameterMeters) {
                    bestDiameterMeters = candidateBestDiameter;
                    bestCraterDiameterMeters = candidateCraterDiameter;
                }
            }
            if (bestCraterDiameterMeters >= context.minimumTargetCraterDiameterMeters) {
                const double ascendingEnterDiameter =
                    survivesToCrater(ascendingProbeLower)
                        ? fragmentedSearchLower
                        : bisectLogarithmicSurvivalBoundary(ascendingProbeLower, bestDiameterMeters, true,
                                                            survivesToCrater);
                const double ascendingExitDiameter =
                    survivesToCrater(ascendingUpper) ? ascendingUpper
                                                     : bisectLogarithmicSurvivalBoundary(
                                                           bestDiameterMeters, ascendingUpper, false, survivesToCrater);
                if (ascendingExitDiameter > ascendingEnterDiameter) {
                    survivingCumulativeSpan += evaluateModernEarthNormalizedCumulativeRate(ascendingEnterDiameter) -
                                               evaluateModernEarthNormalizedCumulativeRate(ascendingExitDiameter);
                }
            }
        } else if (survivesToCrater(ascendingProbeLower)) {
            const double ascendingCutoffDiameter =
                survivesToCrater(ascendingUpper)
                    ? ascendingUpper
                    : bisectLogarithmicSurvivalBoundary(ascendingProbeLower, ascendingUpper, false, survivesToCrater);
            if (ascendingCutoffDiameter > fragmentedSearchLower) {
                survivingCumulativeSpan += evaluateModernEarthNormalizedCumulativeRate(fragmentedSearchLower) -
                                           evaluateModernEarthNormalizedCumulativeRate(ascendingCutoffDiameter);
            }
        }
    }

    // 2b. Descending-z_b sub-interval [max(fragmentedSearchLower, peakAirburstDiameter), maximumDiameter]:
    const double descendingLower = std::max(fragmentedSearchLower, peakAirburstDiameter);
    if (descendingLower < maximumDiameterMeters) {
        const double descendingProbeLower = std::min(maximumDiameterMeters, descendingLower * (1.0 + 1.0e-9));
        if (survivesToCrater(descendingProbeLower)) {
            survivingCumulativeSpan += evaluateModernEarthNormalizedCumulativeRate(descendingLower) -
                                       evaluateModernEarthNormalizedCumulativeRate(maximumDiameterMeters);
        } else if (survivesToCrater(maximumDiameterMeters)) {
            const double fragmentedSurvivalDiameter =
                bisectLogarithmicSurvivalBoundary(descendingProbeLower, maximumDiameterMeters, true, survivesToCrater);
            if (fragmentedSurvivalDiameter < maximumDiameterMeters) {
                survivingCumulativeSpan += evaluateModernEarthNormalizedCumulativeRate(fragmentedSurvivalDiameter) -
                                           evaluateModernEarthNormalizedCumulativeRate(maximumDiameterMeters);
            }
        }
    }

    return survivingCumulativeSpan;
}

} // namespace derivean::simulation::crustalImpacts::detail
