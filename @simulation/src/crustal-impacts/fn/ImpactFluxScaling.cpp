#include "crustal-impacts/fn/ImpactCraterScaling.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::crustalImpacts {
namespace {

// Modern Earth cumulative projectile arrival rate coefficient C_0 / secondsPerJulianYear [s^-1 * m^2.70].
[[nodiscard]] double modernEarthCumulativeRateCoefficientPerSecond() noexcept {
    return brownModernEarthCumulativeRateAtOneMeterPerYear / static_cast<double>(chronology::secondsPerJulianYear);
}

} // namespace

double computeBombardmentChronologyFactor(double planetAgeSeconds) noexcept {
    const double safeAgeSeconds = std::max(planetAgeSeconds, 0.0);
    return 1.0 + hadeanToPresentFluxContrastRatio * std::exp(-safeAgeSeconds / earlyBombardmentDecayTimescaleSeconds);
}

double integrateBombardmentChronologySeconds(double beginSeconds, double endSeconds) noexcept {
    if (!(endSeconds > beginSeconds) || !std::isfinite(beginSeconds) || !std::isfinite(endSeconds)) {
        return 0.0;
    }
    const double safeBegin = std::max(beginSeconds, 0.0);
    const double safeEnd = std::max(endSeconds, safeBegin);
    const double linearSeconds = safeEnd - safeBegin;
    const double exponentialSeconds = hadeanToPresentFluxContrastRatio * earlyBombardmentDecayTimescaleSeconds *
                                      (std::exp(-safeBegin / earlyBombardmentDecayTimescaleSeconds) -
                                       std::exp(-safeEnd / earlyBombardmentDecayTimescaleSeconds));
    return linearSeconds + exponentialSeconds;
}

double evaluateProjectileDifferentialFluxPerMeterPerSecond(double projectileDiameterMeters, double planetAgeSeconds,
                                                           double planetRadiusMeters,
                                                           double escapeVelocityMetersPerSecond) noexcept {
    if (!(projectileDiameterMeters > 0.0) || !(planetRadiusMeters > 0.0) || !std::isfinite(projectileDiameterMeters) ||
        !std::isfinite(planetRadiusMeters)) {
        return 0.0;
    }
    const double areaRatio =
        (4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters) / earthReferenceSurfaceAreaSquareMeters;
    const double gravitationalFocusingFactor =
        computeGravitationalFocusingFactorRelativeToEarth(escapeVelocityMetersPerSecond);
    const double slope = projectileDiameterMeters <= bolideSizeFrequencyBreakDiameterMeters
                             ? bolideDiameterCumulativeSlope
                             : largeBolideDiameterCumulativeSlope;
    const double modernDifferentialRate = modernEarthCumulativeRateCoefficientPerSecond() * slope *
                                          evaluateModernEarthNormalizedCumulativeRate(projectileDiameterMeters) /
                                          projectileDiameterMeters;
    return modernDifferentialRate * areaRatio * gravitationalFocusingFactor *
           computeBombardmentChronologyFactor(planetAgeSeconds);
}

double integrateExpectedProjectileImpactCount(double minimumProjectileDiameterMeters,
                                              double maximumProjectileDiameterMeters, double beginSeconds,
                                              double endSeconds, double planetRadiusMeters,
                                              double escapeVelocityMetersPerSecond) noexcept {
    if (!(minimumProjectileDiameterMeters > 0.0) ||
        !(maximumProjectileDiameterMeters > minimumProjectileDiameterMeters) || !(planetRadiusMeters > 0.0)) {
        return 0.0;
    }
    const double areaRatio =
        (4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters) / earthReferenceSurfaceAreaSquareMeters;
    const double gravitationalFocusingFactor =
        computeGravitationalFocusingFactorRelativeToEarth(escapeVelocityMetersPerSecond);
    const double cumulativeSpan = evaluateModernEarthNormalizedCumulativeRate(minimumProjectileDiameterMeters) -
                                  evaluateModernEarthNormalizedCumulativeRate(maximumProjectileDiameterMeters);
    if (!(cumulativeSpan > 0.0)) {
        return 0.0;
    }
    return modernEarthCumulativeRateCoefficientPerSecond() * cumulativeSpan * areaRatio * gravitationalFocusingFactor *
           integrateBombardmentChronologySeconds(beginSeconds, endSeconds);
}

double integrateBombardmentFluencePerSquareKilometer(double beginSeconds, double endSeconds,
                                                     double escapeVelocityMetersPerSecond) noexcept {
    const double focusedOneKilometerCount = integrateExpectedProjectileImpactCount(
        nominalOneKilometerCraterProjectileDiameterMeters, maximumExplicitBolideDiameterMeters, beginSeconds,
        endSeconds, earthReferenceRadiusMeters, escapeVelocityMetersPerSecond);
    return focusedOneKilometerCount / earthReferenceSurfaceAreaSquareKilometers;
}

double integrateExpectedMacroImpactCount(double beginSeconds, double endSeconds, double planetRadiusMeters,
                                         double escapeVelocityMetersPerSecond) noexcept {
    return integrateExpectedProjectileImpactCount(minimumExplicitBolideDiameterMeters,
                                                  maximumExplicitBolideDiameterMeters, beginSeconds, endSeconds,
                                                  planetRadiusMeters, escapeVelocityMetersPerSecond);
}

double samplePowerLawCraterDiameterMeters(double uniformUnitSample, double minimumDiameterMeters,
                                          double maximumDiameterMeters, double differentialExponent) noexcept {
    const double safeUniform = std::clamp(uniformUnitSample, 0.0, 1.0);
    const double cumulativeExponent = std::max(differentialExponent - 1.0, 0.25);
    const double minimumPower = std::pow(minimumDiameterMeters, -cumulativeExponent);
    const double maximumPower = std::pow(maximumDiameterMeters, -cumulativeExponent);
    const double interpolated = minimumPower + safeUniform * (maximumPower - minimumPower);
    return std::clamp(std::pow(interpolated, -1.0 / cumulativeExponent), minimumDiameterMeters, maximumDiameterMeters);
}

double sampleUnifiedProjectileDiameterMeters(double uniformUnitSample, double minimumDiameterMeters,
                                             double maximumDiameterMeters) noexcept {
    if (!(maximumDiameterMeters > minimumDiameterMeters) || !(minimumDiameterMeters > 0.0)) {
        return std::max(minimumDiameterMeters, 0.0);
    }
    if (maximumDiameterMeters <= bolideSizeFrequencyBreakDiameterMeters) {
        return samplePowerLawCraterDiameterMeters(uniformUnitSample, minimumDiameterMeters, maximumDiameterMeters,
                                                  bolideDiameterDifferentialSlope);
    }
    if (minimumDiameterMeters >= bolideSizeFrequencyBreakDiameterMeters) {
        return samplePowerLawCraterDiameterMeters(uniformUnitSample, minimumDiameterMeters, maximumDiameterMeters,
                                                  largeBolideDiameterDifferentialSlope);
    }
    const double safeUniform = std::clamp(uniformUnitSample, 0.0, 1.0);
    const double minimumCumulative = evaluateModernEarthNormalizedCumulativeRate(minimumDiameterMeters);
    const double breakCumulative = evaluateModernEarthNormalizedCumulativeRate(bolideSizeFrequencyBreakDiameterMeters);
    const double maximumCumulative = evaluateModernEarthNormalizedCumulativeRate(maximumDiameterMeters);
    const double totalSpan = minimumCumulative - maximumCumulative;
    const double lowerSpan = minimumCumulative - breakCumulative;
    if (!(totalSpan > 0.0)) {
        return minimumDiameterMeters;
    }
    const double lowerProbability = std::clamp(lowerSpan / totalSpan, 0.0, 1.0);
    if (safeUniform <= lowerProbability && lowerProbability > 0.0) {
        return samplePowerLawCraterDiameterMeters(safeUniform / lowerProbability, minimumDiameterMeters,
                                                  bolideSizeFrequencyBreakDiameterMeters,
                                                  bolideDiameterDifferentialSlope);
    }
    const double upperProbability = std::max(1.0 - lowerProbability, 1.0e-12);
    return samplePowerLawCraterDiameterMeters((safeUniform - lowerProbability) / upperProbability,
                                              bolideSizeFrequencyBreakDiameterMeters, maximumDiameterMeters,
                                              largeBolideDiameterDifferentialSlope);
}

} // namespace derivean::simulation::crustalImpacts
