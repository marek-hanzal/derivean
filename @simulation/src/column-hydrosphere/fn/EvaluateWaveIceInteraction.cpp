#include "column-hydrosphere/fn/EvaluateWaveIceInteraction.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateJonswapSeaStateLaws.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::columnHydrosphere {

double evaluateMeylanIceEnergyAttenuationRatePerMeter(double frequencyHertz, double seaIceConcentrationFraction,
                                                      double seaIceThicknessMeters) noexcept {
    if (!std::isfinite(frequencyHertz) || !(frequencyHertz > 0.0) || !std::isfinite(seaIceConcentrationFraction) ||
        !(seaIceConcentrationFraction > 0.0) || !std::isfinite(seaIceThicknessMeters) ||
        !(seaIceThicknessMeters > 0.0)) {
        return 0.0;
    }
    const double concentration = std::clamp(seaIceConcentrationFraction, 0.0, 1.0);
    const double frequencySquared = frequencyHertz * frequencyHertz;
    const double baseEnergyRatePerMeter =
        concentration *
        (meylanIceAttenuationQuadraticCoefficientSecondsSquaredPerMeter * frequencySquared +
         meylanIceAttenuationQuarticCoefficientSecondsFourthPerMeter * frequencySquared * frequencySquared);
    // Continuous DeRivean thickness extension around the nominal 1.0 m SIPEX-II Antarctic MIZ reference thickness.
    const double thicknessScale = std::min(std::sqrt(seaIceThicknessMeters / meylanReferenceIceThicknessMeters), 2.0);
    return baseEnergyRatePerMeter * thicknessScale;
}

double evaluateMeylanIceAmplitudeTransmission(double angularFrequencyRadiansPerSecond,
                                              double seaIceConcentrationFraction, double seaIceThicknessMeters,
                                              double penetrationDistanceMeters) noexcept {
    if (!std::isfinite(penetrationDistanceMeters) || !(penetrationDistanceMeters > 0.0) ||
        !std::isfinite(seaIceConcentrationFraction) || !(seaIceConcentrationFraction > 0.0) ||
        !std::isfinite(angularFrequencyRadiansPerSecond) || !(angularFrequencyRadiansPerSecond > 0.0)) {
        return 1.0;
    }
    const double frequencyHertz = angularFrequencyRadiansPerSecond / (2.0 * std::numbers::pi);
    const double energyAttenuationRate = evaluateMeylanIceEnergyAttenuationRatePerMeter(
        frequencyHertz, seaIceConcentrationFraction, seaIceThicknessMeters);
    const double amplitudeOpticalDepth = 0.5 * energyAttenuationRate * penetrationDistanceMeters;
    if (amplitudeOpticalDepth >= 40.0) {
        return 0.0;
    }
    return std::exp(-amplitudeOpticalDepth);
}

double evaluateSquireRigidFloeHeaveTransfer(double localWavenumberRadiansPerMeter, double floeDiameterMeters) noexcept {
    if (!std::isfinite(localWavenumberRadiansPerMeter) || !(localWavenumberRadiansPerMeter > 0.0) ||
        !std::isfinite(floeDiameterMeters) || !(floeDiameterMeters > 0.0)) {
        return 1.0;
    }
    const double halfPhaseSpan = 0.5 * localWavenumberRadiansPerMeter * floeDiameterMeters;
    if (halfPhaseSpan < 1.0e-4) {
        return 1.0 - (halfPhaseSpan * halfPhaseSpan) / 6.0;
    }
    // Positive RMS heave magnitude |sinc(k * D / 2)| (bounded above by 1 / (k * D / 2)) avoids unphysical sign
    // inversions across multi-scale Voronoi floe blends.
    return std::abs(std::sin(halfPhaseSpan) / halfPhaseSpan);
}

double evaluateTimcoWeeksFlexuralStrain(double seaIceThicknessMeters, double dominantWavenumberRadiansPerMeter,
                                        double effectiveSignificantWaveHeightMeters) noexcept {
    if (!std::isfinite(seaIceThicknessMeters) || !(seaIceThicknessMeters > 0.0) ||
        !std::isfinite(dominantWavenumberRadiansPerMeter) || !(dominantWavenumberRadiansPerMeter > 0.0) ||
        !std::isfinite(effectiveSignificantWaveHeightMeters) || !(effectiveSignificantWaveHeightMeters > 0.0)) {
        return 0.0;
    }
    return 0.25 * seaIceThicknessMeters * dominantWavenumberRadiansPerMeter * dominantWavenumberRadiansPerMeter *
           effectiveSignificantWaveHeightMeters;
}

double evaluateSeaIceFlexuralBreakupFraction(double seaIceThicknessMeters, double dominantWavenumberRadiansPerMeter,
                                             double effectiveSignificantWaveHeightMeters) noexcept {
    const double bendingStrain = evaluateTimcoWeeksFlexuralStrain(
        seaIceThicknessMeters, dominantWavenumberRadiansPerMeter, effectiveSignificantWaveHeightMeters);
    if (!(bendingStrain > 0.0)) {
        return 0.0;
    }
    return math::evaluateSmoothStep(0.6 * seaIceCriticalFlexuralStrain, 1.8 * seaIceCriticalFlexuralStrain,
                                    bendingStrain);
}

double evaluateFiniteDepthSeaIceFlexuralBreakupFraction(double waterDepthMeters, double inFloeIceThicknessMeters,
                                                        double deepWaveHeightMeters, double peakPeriodSeconds,
                                                        double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!std::isfinite(deepWaveHeightMeters) || !(deepWaveHeightMeters > 1.0e-3) || !std::isfinite(peakPeriodSeconds) ||
        !(peakPeriodSeconds > 0.1) || !std::isfinite(waterDepthMeters) ||
        !(waterDepthMeters > minimumOceanWaveWaterDepthMeters) || !std::isfinite(inFloeIceThicknessMeters) ||
        !(inFloeIceThicknessMeters > 0.0) || !std::isfinite(surfaceGravityMetersPerSecondSquared) ||
        !(surfaceGravityMetersPerSecondSquared > 0.0)) {
        return 0.0;
    }
    const double maximumFloatingThicknessMeters =
        waterDepthMeters /
        (seaIceDensityKilogramsPerCubicMeter / planetColumns::referenceWaterDensityKilogramsPerCubicMeter);
    const double clampedIceThicknessMeters = std::min(inFloeIceThicknessMeters, maximumFloatingThicknessMeters);
    const double peakAngularFrequency = (2.0 * std::numbers::pi) / peakPeriodSeconds;
    const double localPeakWavenumber = solveFentonMcKeeWavenumberRadiansPerMeter(peakAngularFrequency, waterDepthMeters,
                                                                                 surfaceGravityMetersPerSecondSquared);
    const double shoalingGain = evaluateAiryLinearShoalingCoefficient(
        localPeakWavenumber, waterDepthMeters, peakAngularFrequency, surfaceGravityMetersPerSecondSquared);
    const double breakingLimitMeters = evaluateMcCowanMicheBreakingHeightMeters(localPeakWavenumber, waterDepthMeters);
    const double localWaveHeightMeters = std::min(deepWaveHeightMeters * shoalingGain, breakingLimitMeters);
    return evaluateSeaIceFlexuralBreakupFraction(clampedIceThicknessMeters, localPeakWavenumber, localWaveHeightMeters);
}

} // namespace derivean::simulation::columnHydrosphere
