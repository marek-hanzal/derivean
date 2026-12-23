#include "column-hydrosphere/fn/EvaluateJonswapSeaStateLaws.hpp"

#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::columnHydrosphere {

double evaluateLargePondOpenOceanDragCoefficient(double windSpeedTenMetersPerSecond) noexcept {
    if (!std::isfinite(windSpeedTenMetersPerSecond) ||
        windSpeedTenMetersPerSecond <= largePondTransitionWindSpeedMetersPerSecond) {
        return largePondLowWindDragCoefficient;
    }
    return std::min(largePondHighWindDragIntercept +
                        largePondHighWindDragSlopeSecondsPerMeter * windSpeedTenMetersPerSecond,
                    largePondMaximumDragCoefficient);
}

double solveLargePondOpenOceanWindSpeedMetersPerSecond(double landFrictionVelocityMetersPerSecond) noexcept {
    if (!std::isfinite(landFrictionVelocityMetersPerSecond) || !(landFrictionVelocityMetersPerSecond > 0.0)) {
        return 0.0;
    }
    const double cubedFriction =
        landFrictionVelocityMetersPerSecond * landFrictionVelocityMetersPerSecond * landFrictionVelocityMetersPerSecond;
    const double mechanicalPowerPerAirDensity =
        cubedFriction / std::sqrt(columnAeolian::surfaceAerodynamicDragCoefficient);

    // Piecewise-exact monotonic inversion of C_d(U) * U^3 = A across Large & Pond (1981) regimes.
    constexpr double transitionCubed = largePondTransitionWindSpeedMetersPerSecond *
                                       largePondTransitionWindSpeedMetersPerSecond *
                                       largePondTransitionWindSpeedMetersPerSecond;
    constexpr double lowerBranchMaximumPower = largePondLowWindDragCoefficient * transitionCubed;
    constexpr double upperTransitionDrag =
        largePondHighWindDragIntercept +
        largePondHighWindDragSlopeSecondsPerMeter * largePondTransitionWindSpeedMetersPerSecond;
    constexpr double linearBranchMinimumPower = upperTransitionDrag * transitionCubed;
    constexpr double saturationWindSpeed =
        (largePondMaximumDragCoefficient - largePondHighWindDragIntercept) / largePondHighWindDragSlopeSecondsPerMeter;
    constexpr double saturationPower =
        largePondMaximumDragCoefficient * saturationWindSpeed * saturationWindSpeed * saturationWindSpeed;

    if (mechanicalPowerPerAirDensity <= lowerBranchMaximumPower) {
        return std::cbrt(mechanicalPowerPerAirDensity / largePondLowWindDragCoefficient);
    }
    if (mechanicalPowerPerAirDensity <= linearBranchMinimumPower) {
        return largePondTransitionWindSpeedMetersPerSecond;
    }
    if (mechanicalPowerPerAirDensity >= saturationPower) {
        return std::min(std::cbrt(mechanicalPowerPerAirDensity / largePondMaximumDragCoefficient),
                        maximumOceanWindSpeedMetersPerSecond);
    }

    double windSpeed = std::clamp(std::cbrt(mechanicalPowerPerAirDensity / upperTransitionDrag),
                                  largePondTransitionWindSpeedMetersPerSecond, saturationWindSpeed);
    for (int iteration = 0; iteration < 5; ++iteration) {
        const double windSquared = windSpeed * windSpeed;
        const double residual =
            (largePondHighWindDragIntercept + largePondHighWindDragSlopeSecondsPerMeter * windSpeed) * windSquared *
                windSpeed -
            mechanicalPowerPerAirDensity;
        const double derivative =
            (3.0 * largePondHighWindDragIntercept + 4.0 * largePondHighWindDragSlopeSecondsPerMeter * windSpeed) *
            windSquared;
        if (!(derivative > 1.0e-15)) {
            break;
        }
        windSpeed = std::clamp(windSpeed - residual / derivative, largePondTransitionWindSpeedMetersPerSecond,
                               saturationWindSpeed);
    }
    return std::clamp(windSpeed, 0.0, maximumOceanWindSpeedMetersPerSecond);
}

double computeLorenzHayesEquivalentWindSpeedMetersPerSecond(double windSpeedTenMetersPerSecond,
                                                            double airDensityKilogramsPerCubicMeter,
                                                            double waterDensityKilogramsPerCubicMeter) noexcept {
    if (!std::isfinite(windSpeedTenMetersPerSecond) || !(windSpeedTenMetersPerSecond > 0.0) ||
        !std::isfinite(airDensityKilogramsPerCubicMeter) || !(airDensityKilogramsPerCubicMeter > 0.0) ||
        !std::isfinite(waterDensityKilogramsPerCubicMeter) || !(waterDensityKilogramsPerCubicMeter > 0.0)) {
        return 0.0;
    }
    const double densityRatioScale =
        (airDensityKilogramsPerCubicMeter / waterDensityKilogramsPerCubicMeter) / earthReferenceAirToWaterDensityRatio;
    return windSpeedTenMetersPerSecond * std::sqrt(std::max(densityRatioScale, 0.0));
}

void evaluateJonswapSeaState(double equivalentWindSpeedMetersPerSecond, double fetchMeters,
                             double surfaceGravityMetersPerSecondSquared, double& significantWaveHeightMetersOut,
                             double& peakWavePeriodSecondsOut, double& peakWavelengthMetersOut) noexcept {
    significantWaveHeightMetersOut = 0.0;
    peakWavePeriodSecondsOut = 0.0;
    peakWavelengthMetersOut = 0.0;
    if (!std::isfinite(equivalentWindSpeedMetersPerSecond) || !(equivalentWindSpeedMetersPerSecond > 1.0e-4) ||
        !std::isfinite(fetchMeters) || !(fetchMeters > 0.0) || !std::isfinite(surfaceGravityMetersPerSecondSquared) ||
        !(surfaceGravityMetersPerSecondSquared > 0.0)) {
        return;
    }
    const double windSquared = equivalentWindSpeedMetersPerSecond * equivalentWindSpeedMetersPerSecond;
    const double dimensionlessFetch = (surfaceGravityMetersPerSecondSquared * fetchMeters) / windSquared;
    const double dimensionlessHeight = std::min(piersonMoskowitzDimensionlessSignificantHeight,
                                                jonswapFetchHeightCoefficient * std::sqrt(dimensionlessFetch));
    const double dimensionlessPeakFrequency = std::max(
        piersonMoskowitzDimensionlessPeakFrequency,
        jonswapFetchPeakFrequencyCoefficient * std::pow(dimensionlessFetch, jonswapFetchPeakFrequencyExponent));

    significantWaveHeightMetersOut = (dimensionlessHeight * windSquared) / surfaceGravityMetersPerSecondSquared;
    const double peakFrequencyHertz =
        (dimensionlessPeakFrequency * surfaceGravityMetersPerSecondSquared) / equivalentWindSpeedMetersPerSecond;
    peakWavePeriodSecondsOut = peakFrequencyHertz > 1.0e-9 ? (1.0 / peakFrequencyHertz) : 0.0;
    peakWavelengthMetersOut =
        (surfaceGravityMetersPerSecondSquared * peakWavePeriodSecondsOut * peakWavePeriodSecondsOut) /
        (2.0 * std::numbers::pi);
}

double solveFentonMcKeeWavenumberRadiansPerMeter(double angularFrequencyRadiansPerSecond, double waterDepthMeters,
                                                 double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!std::isfinite(angularFrequencyRadiansPerSecond) || !(angularFrequencyRadiansPerSecond > 0.0) ||
        !std::isfinite(waterDepthMeters) || !(waterDepthMeters > 0.0) ||
        !std::isfinite(surfaceGravityMetersPerSecondSquared) || !(surfaceGravityMetersPerSecondSquared > 0.0)) {
        return 0.0;
    }
    const double deepWavenumber =
        (angularFrequencyRadiansPerSecond * angularFrequencyRadiansPerSecond) / surfaceGravityMetersPerSecondSquared;
    const double dimensionlessTarget = deepWavenumber * waterDepthMeters;
    if (dimensionlessTarget >= 18.0) {
        return deepWavenumber;
    }

    double dimensionlessWavenumber = 0.0;
    if (dimensionlessTarget < 1.0e-6) {
        dimensionlessWavenumber = std::sqrt(dimensionlessTarget) * (1.0 + dimensionlessTarget / 6.0);
    } else {
        // Fenton & McKee (1990) Eq. 20 explicit approximation (< 1.7% error across all depths).
        const double shallowParameter = std::sqrt(dimensionlessTarget);
        const double argument = shallowParameter * std::sqrt(shallowParameter);
        const double hyperbolicCotangent = 1.0 / std::tanh(argument);
        dimensionlessWavenumber = dimensionlessTarget * std::cbrt(hyperbolicCotangent * hyperbolicCotangent);
    }

    for (int iteration = 0; iteration < 3; ++iteration) {
        const double hyperbolicTangent = std::tanh(dimensionlessWavenumber);
        const double hyperbolicSecantSquared = std::max(1.0 - hyperbolicTangent * hyperbolicTangent, 0.0);
        const double residual = dimensionlessWavenumber * hyperbolicTangent - dimensionlessTarget;
        if (std::abs(residual) <= 1.0e-13 * dimensionlessTarget) {
            break;
        }
        const double derivative = hyperbolicTangent + dimensionlessWavenumber * hyperbolicSecantSquared;
        if (!(derivative > 1.0e-12)) {
            break;
        }
        dimensionlessWavenumber = std::max(dimensionlessWavenumber - residual / derivative, 1.0e-12);
    }
    return dimensionlessWavenumber / waterDepthMeters;
}

double evaluateAiryLinearShoalingCoefficient(double wavenumberRadiansPerMeter, double waterDepthMeters,
                                             double angularFrequencyRadiansPerSecond,
                                             double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!(wavenumberRadiansPerMeter > 0.0) || !(waterDepthMeters > 0.0) || !(angularFrequencyRadiansPerSecond > 0.0) ||
        !(surfaceGravityMetersPerSecondSquared > 0.0)) {
        return 1.0;
    }
    const double dimensionlessDepth = wavenumberRadiansPerMeter * waterDepthMeters;
    if (dimensionlessDepth >= 12.0) {
        return 1.0;
    }
    // Exact identity from omega^2 = g * k * tanh(k * d): c_{g,0} / c_g = 1 / (tanh(k * d) + k * d * sech^2(k * d)).
    const double hyperbolicTangent = std::tanh(dimensionlessDepth);
    const double hyperbolicSecantSquared = std::max(1.0 - hyperbolicTangent * hyperbolicTangent, 0.0);
    const double shoalingDenominator = hyperbolicTangent + dimensionlessDepth * hyperbolicSecantSquared;
    if (!(shoalingDenominator > 1.0e-9)) {
        return maximumAiryLinearShoalingGain;
    }
    return std::clamp(1.0 / std::sqrt(shoalingDenominator), 0.85, maximumAiryLinearShoalingGain);
}

double evaluateMcCowanMicheBreakingHeightMeters(double wavenumberRadiansPerMeter, double waterDepthMeters) noexcept {
    if (!(wavenumberRadiansPerMeter > 0.0) || !(waterDepthMeters > 0.0)) {
        return 0.0;
    }
    const double wavelengthMeters = (2.0 * std::numbers::pi) / wavenumberRadiansPerMeter;
    const double depthLimitMeters = mccowanDepthBreakingRatio * waterDepthMeters;
    const double steepnessLimitMeters =
        micheSteepnessBreakingCoefficient * wavelengthMeters * std::tanh(wavenumberRadiansPerMeter * waterDepthMeters);
    return std::max(0.0, std::min(depthLimitMeters, steepnessLimitMeters));
}

double evaluateJonswapSpectralShape(double angularFrequencyRadiansPerSecond,
                                    double peakAngularFrequencyRadiansPerSecond, double peakEnhancementGamma) noexcept {
    if (!(angularFrequencyRadiansPerSecond > 0.0) || !(peakAngularFrequencyRadiansPerSecond > 0.0)) {
        return 0.0;
    }
    const double frequencyRatio = angularFrequencyRadiansPerSecond / peakAngularFrequencyRadiansPerSecond;
    const double inverseRatio = 1.0 / frequencyRatio;
    const double inverseFourth = inverseRatio * inverseRatio * inverseRatio * inverseRatio;
    const double inverseFifth = inverseFourth * inverseRatio;
    const double piersonMoskowitzCore = inverseFifth * std::exp(-1.25 * inverseFourth);
    const double spectralWidth = frequencyRatio <= 1.0 ? jonswapSpectralWidthBelowPeak : jonswapSpectralWidthAbovePeak;
    const double normalizedOffset = (frequencyRatio - 1.0) / spectralWidth;
    const double peakExponent = std::exp(-0.5 * normalizedOffset * normalizedOffset);
    const double clampedGamma = std::max(peakEnhancementGamma, 1.0);
    // Avoid std::pow for the canonical JONSWAP gamma = 3.3 peak enhancement.
    constexpr double naturalLogarithmDefaultGamma = 1.1939224684724346;
    const double naturalLogarithmGamma =
        clampedGamma == jonswapPeakEnhancementGamma ? naturalLogarithmDefaultGamma : std::log(clampedGamma);
    return piersonMoskowitzCore * std::exp(naturalLogarithmGamma * peakExponent);
}

double evaluateStokesSecondOrderFactor(double dimensionlessDepth) noexcept {
    if (dimensionlessDepth >= 12.0) {
        return 1.0;
    }
    // Exact hyperbolic identity: cosh(kd) * (2 + cosh(2kd)) / (2 * sinh^3(kd)) == (3 - tanh^2(kd)) / (2 * tanh^3(kd)).
    const double hyperbolicTangent = std::tanh(std::max(dimensionlessDepth, 0.25));
    const double tangentSquared = hyperbolicTangent * hyperbolicTangent;
    return std::min((3.0 - tangentSquared) / std::max(2.0 * tangentSquared * hyperbolicTangent, 1.0e-9), 12.0);
}

void evaluateShallowBandShoalingAndStokes(double localWavenumberRadiansPerMeter, double waterDepthMeters,
                                          double& shoalingGainOut, double& stokesFactorOut) noexcept {
    const double dimensionlessDepth = localWavenumberRadiansPerMeter * waterDepthMeters;
    const double hyperbolicTangent = std::tanh(dimensionlessDepth);
    const double hyperbolicSecantSquared = std::max(1.0 - hyperbolicTangent * hyperbolicTangent, 0.0);
    const double shoalingDenominator = hyperbolicTangent + dimensionlessDepth * hyperbolicSecantSquared;
    shoalingGainOut = shoalingDenominator > 1.0e-9
                          ? std::clamp(1.0 / std::sqrt(shoalingDenominator), 0.85, maximumAiryLinearShoalingGain)
                          : maximumAiryLinearShoalingGain;
    constexpr double minimumStokesTangent = 0.24491866240370913; // tanh(0.25)
    const double stokesTangent = dimensionlessDepth >= 0.25 ? hyperbolicTangent : minimumStokesTangent;
    const double stokesTangentSquared = stokesTangent * stokesTangent;
    stokesFactorOut =
        std::min((3.0 - stokesTangentSquared) / std::max(2.0 * stokesTangentSquared * stokesTangent, 1.0e-9), 12.0);
}

} // namespace derivean::simulation::columnHydrosphere
