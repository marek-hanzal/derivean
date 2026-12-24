#include "SimulationTestSupport.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateDispersiveOceanWaveSurface.hpp"
#include "column-hydrosphere/fn/EvaluateJonswapSeaStateLaws.hpp"
#include "column-hydrosphere/fn/EvaluateOceanWindAndFetch.hpp"
#include "column-hydrosphere/fn/EvaluateWaveIceInteraction.hpp"
#include "column-hydrosphere/fn/ExportOceanWaveGpuField.hpp"
#include "column-hydrosphere/fn/OceanWaveFourierTransform.hpp"
#include "column-hydrosphere/fn/OceanWaveSharedPatchCache.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectralSynthesis.hpp"
#include "column-hydrosphere/fn/PrepareDispersiveOceanWaveEvaluation.hpp"
#include "column-hydrosphere/fn/PropagateMarginalIceZoneSwell.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {
namespace {

using namespace columnHydrosphere;

bool checkOceanWindWaveCoreLaws() {
    bool passed = true;

    // 1. Large & Pond (1981) drag law and heat-engine open-ocean wind inversion.
    passed &= std::abs(evaluateLargePondOpenOceanDragCoefficient(5.0) - 1.2e-3) < 1.0e-12;
    passed &= std::abs(evaluateLargePondOpenOceanDragCoefficient(15.0) - 1.465e-3) < 1.0e-12;
    passed &= std::abs(evaluateLargePondOpenOceanDragCoefficient(40.0) - 2.115e-3) < 1.0e-12;
    passed &= (solveLargePondOpenOceanWindSpeedMetersPerSecond(0.0) == 0.0);
    const double testFrictionVelocity = 0.42;
    const double solvedWind = solveLargePondOpenOceanWindSpeedMetersPerSecond(testFrictionVelocity);
    const double leftPower =
        evaluateLargePondOpenOceanDragCoefficient(solvedWind) * solvedWind * solvedWind * solvedWind;
    const double rightPower = (testFrictionVelocity * testFrictionVelocity * testFrictionVelocity) / std::sqrt(2.5e-3);
    passed &= (solvedWind > 8.0 && solvedWind < 15.0 && std::abs(leftPower - rightPower) < 1.0e-12);

    // High-wind Newton-Raphson branch (11..25 m/s) and strict monotonicity across the 11 m/s drag transition.
    for (double highFriction : {0.70, 0.90}) {
        const double highWind = solveLargePondOpenOceanWindSpeedMetersPerSecond(highFriction);
        const double highLeftPower =
            evaluateLargePondOpenOceanDragCoefficient(highWind) * highWind * highWind * highWind;
        const double highRightPower = (highFriction * highFriction * highFriction) / std::sqrt(2.5e-3);
        passed &= (highWind > 14.0 && highWind < 25.0 && std::abs(highLeftPower - highRightPower) < 1.0e-11);
    }
    double previousTransitionWind = 0.0;
    for (int stepIndex = 0; stepIndex <= 20; ++stepIndex) {
        const double friction = 0.428 + 0.0005 * static_cast<double>(stepIndex);
        const double currentWind = solveLargePondOpenOceanWindSpeedMetersPerSecond(friction);
        passed &= (currentWind >= previousTransitionWind);
        previousTransitionWind = currentWind;
    }

    // 2. Lorenz & Hayes (2012) planetary air/water density scaling + exact vacuum zero.
    passed &= (computeLorenzHayesEquivalentWindSpeedMetersPerSecond(12.0, 0.0, 1025.0) == 0.0);
    const double earthEquivalent = computeLorenzHayesEquivalentWindSpeedMetersPerSecond(12.0, 1.225, 1025.0);
    const double thinEquivalent = computeLorenzHayesEquivalentWindSpeedMetersPerSecond(12.0, 0.02, 1025.0);
    const double denseEquivalent = computeLorenzHayesEquivalentWindSpeedMetersPerSecond(12.0, 6.125, 1025.0);
    passed &= std::abs(earthEquivalent - 12.0) < 1.0e-12;
    passed &= (thinEquivalent > 0.0 && thinEquivalent < 0.2 * earthEquivalent);
    passed &= std::abs(denseEquivalent - 12.0 * std::sqrt(5.0)) < 1.0e-10;

    // 3. Hasselmann et al. (1973) JONSWAP fetch growth & Pierson-Moskowitz (1964) full-development cap.
    constexpr double earthGravity = 9.80665;
    double bayHeight = 0.0;
    double bayPeriod = 0.0;
    double bayWavelength = 0.0;
    double openHeight = 0.0;
    double openPeriod = 0.0;
    double openWavelength = 0.0;
    double saturatedHeight = 0.0;
    double saturatedPeriod = 0.0;
    double saturatedWavelength = 0.0;
    evaluateJonswapSeaState(12.0, 10'000.0, earthGravity, bayHeight, bayPeriod, bayWavelength);
    evaluateJonswapSeaState(12.0, 300'000.0, earthGravity, openHeight, openPeriod, openWavelength);
    evaluateJonswapSeaState(12.0, 2'000'000.0, earthGravity, saturatedHeight, saturatedPeriod, saturatedWavelength);
    const double expectedPiersonMoskowitzHeight = 0.21 * 144.0 / earthGravity;
    const double expectedPiersonMoskowitzPeriod = 12.0 / (0.13 * earthGravity);
    passed &= (bayHeight > 0.4 && bayHeight < openHeight);
    passed &= (bayPeriod > 2.0 && bayPeriod < openPeriod);
    passed &= std::abs(openHeight - expectedPiersonMoskowitzHeight) < 1.0e-9;
    passed &= std::abs(saturatedHeight - expectedPiersonMoskowitzHeight) < 1.0e-9;
    passed &= std::abs(saturatedPeriod - expectedPiersonMoskowitzPeriod) < 1.0e-9;

    // Gravity scaling: higher gravity reduces H_s and shortens T_p at fixed wind speed.
    double highGravityHeight = 0.0;
    double highGravityPeriod = 0.0;
    double highGravityWavelength = 0.0;
    evaluateJonswapSeaState(12.0, 2'000'000.0, 2.0 * earthGravity, highGravityHeight, highGravityPeriod,
                            highGravityWavelength);
    passed &= (highGravityHeight < 0.55 * saturatedHeight && highGravityPeriod < 0.55 * saturatedPeriod);

    // 4. Fenton & McKee (1990) dispersion inversion residual < 1e-12 across 5 decades of water depth.
    for (double periodSeconds : {2.5, 5.0, 9.0, 14.0, 20.0}) {
        const double omega = (2.0 * std::numbers::pi) / periodSeconds;
        for (double depthMeters : {0.05, 0.4, 2.0, 10.0, 50.0, 500.0, 4000.0}) {
            const double wavenumber = solveFentonMcKeeWavenumberRadiansPerMeter(omega, depthMeters, earthGravity);
            const double dispersionRightHandSide = earthGravity * wavenumber * std::tanh(wavenumber * depthMeters);
            const double relativeResidual = std::abs(dispersionRightHandSide - omega * omega) / (omega * omega);
            if (!(wavenumber > 0.0) || !(relativeResidual < 1.0e-12)) {
                std::fprintf(stderr, "[FAIL] OceanWindWaveTests: Fenton-McKee residual=%.3e at T=%.1f s d=%.2f m\n",
                             relativeResidual, periodSeconds, depthMeters);
                passed = false;
            }
        }
    }

    // 5. Airy linear shoaling & McCowan (1894) / Miche (1944) breaking ceiling.
    const double swellOmega = (2.0 * std::numbers::pi) / 10.0;
    const double deepWavenumber = solveFentonMcKeeWavenumberRadiansPerMeter(swellOmega, 4000.0, earthGravity);
    const double shallowWavenumber = solveFentonMcKeeWavenumberRadiansPerMeter(swellOmega, 1.5, earthGravity);
    const double deepShoaling = evaluateAiryLinearShoalingCoefficient(deepWavenumber, 4000.0, swellOmega, earthGravity);
    const double shallowShoaling =
        evaluateAiryLinearShoalingCoefficient(shallowWavenumber, 1.5, swellOmega, earthGravity);
    passed &= (std::abs(deepShoaling - 1.0) < 1.0e-9 && shallowShoaling > 1.35);

    const double shallowBreakingLimit = evaluateMcCowanMicheBreakingHeightMeters(shallowWavenumber, 1.5);
    passed &= (shallowBreakingLimit > 0.0 && shallowBreakingLimit <= 0.78 * 1.5 + 1.0e-9);

    DispersiveOceanWaveQuery breakerQuery{};
    breakerQuery.surfaceDirectionUnit = {1.0, 0.0, 0.0};
    breakerQuery.planetRadiusMeters = 6.371e6;
    breakerQuery.surfaceGravityMetersPerSecondSquared = earthGravity;
    breakerQuery.localWaterDepthMeters = 1.0;
    breakerQuery.significantWaveHeightMeters = 3.5;
    breakerQuery.peakWavePeriodSeconds = 9.5;
    breakerQuery.dominantWaveDirectionUnit = {0.0, 0.0, 1.0};
    breakerQuery.planetSeed = 42U;
    double peakBreakingFraction = 0.0;
    for (int sampleIndex = 0; sampleIndex < 160; ++sampleIndex) {
        breakerQuery.elapsedSeconds = static_cast<double>(sampleIndex) * 0.25;
        const auto sample = evaluateDispersiveOceanWaveSurface(breakerQuery);
        passed &= (sample.effectiveSignificantHeightMeters <= 0.78 * breakerQuery.localWaterDepthMeters + 1.0e-9);
        passed &= (sample.elevationDeltaMeters >= -0.45 * breakerQuery.localWaterDepthMeters - 1.0e-9);
        peakBreakingFraction = std::max(peakBreakingFraction, sample.breakingFraction);
    }
    passed &= (peakBreakingFraction > 0.45);

    // 6. Deep-ocean Stokes 2nd-order crest sharpening (positive skewness), zero-mean conservation, and polar
    // continuity.
    DispersiveOceanWaveQuery deepQuery = breakerQuery;
    deepQuery.localWaterDepthMeters = 4000.0;
    deepQuery.significantWaveHeightMeters = 3.2;
    deepQuery.peakWavePeriodSeconds = 8.5;
    double elevationSum = 0.0;
    double elevationSquaredSum = 0.0;
    double elevationCubedSum = 0.0;
    constexpr int timeSampleCount = 1200;
    for (int sampleIndex = 0; sampleIndex < timeSampleCount; ++sampleIndex) {
        deepQuery.elapsedSeconds = static_cast<double>(sampleIndex) * 0.37;
        const auto sample = evaluateDispersiveOceanWaveSurface(deepQuery);
        elevationSum += sample.elevationDeltaMeters;
        elevationSquaredSum += sample.elevationDeltaMeters * sample.elevationDeltaMeters;
        elevationCubedSum += sample.elevationDeltaMeters * sample.elevationDeltaMeters * sample.elevationDeltaMeters;
    }
    const double meanElevation = elevationSum / static_cast<double>(timeSampleCount);
    const double rootMeanSquareElevation = std::sqrt(elevationSquaredSum / static_cast<double>(timeSampleCount));
    const double skewness =
        (elevationCubedSum / static_cast<double>(timeSampleCount)) /
        std::max(rootMeanSquareElevation * rootMeanSquareElevation * rootMeanSquareElevation, 1.0e-9);
    const double expectedRootMeanSquare = deepQuery.significantWaveHeightMeters / 4.0;
    passed &= (std::abs(meanElevation) < 0.06);
    passed &= (rootMeanSquareElevation > 0.55 * expectedRootMeanSquare &&
               rootMeanSquareElevation < 1.35 * expectedRootMeanSquare);
    passed &= (skewness > 0.02); // Stokes 2nd-order sharpening produces strictly sharper crests than troughs.

    // Polar-singularity-free continuity across the North Pole (0, 1, 0).
    DispersiveOceanWaveQuery poleQuery = deepQuery;
    poleQuery.surfaceDirectionUnit = {0.0, 1.0, 0.0};
    poleQuery.dominantWaveDirectionUnit = {1.0, 0.0, 0.0};
    poleQuery.elapsedSeconds = 12.5;
    const auto poleSampleA = evaluateDispersiveOceanWaveSurface(poleQuery);
    poleQuery.surfaceDirectionUnit = core::normalizeVector({0.25 / poleQuery.planetRadiusMeters, 1.0, 0.0});
    const auto poleSampleB = evaluateDispersiveOceanWaveSurface(poleQuery);
    passed &= std::isfinite(poleSampleA.elevationDeltaMeters) && std::isfinite(poleSampleB.elevationDeltaMeters) &&
              std::abs(poleSampleB.elevationDeltaMeters - poleSampleA.elevationDeltaMeters) < 0.35;

    // Coarse Nyquist filterWidthMeters must attenuate unresolved short bands rather than inflating long bands.
    DispersiveOceanWaveQuery filteredFineQuery = deepQuery;
    filteredFineQuery.peakWavePeriodSeconds = 6.0;
    filteredFineQuery.filterWidthMeters = 0.25;
    DispersiveOceanWaveQuery filteredCoarseQuery = filteredFineQuery;
    filteredCoarseQuery.filterWidthMeters = 80.0;
    const auto fineFilterSample = evaluateDispersiveOceanWaveSurface(filteredFineQuery);
    const auto coarseFilterSample = evaluateDispersiveOceanWaveSurface(filteredCoarseQuery);
    passed &= (fineFilterSample.effectiveSignificantHeightMeters > 2.5 &&
               coarseFilterSample.effectiveSignificantHeightMeters <
                   0.15 * fineFilterSample.effectiveSignificantHeightMeters);

    // Exact zero on dry ground or zero wave height.
    DispersiveOceanWaveQuery vacuumQuery = deepQuery;
    vacuumQuery.significantWaveHeightMeters = 0.0;
    const auto vacuumSample = evaluateDispersiveOceanWaveSurface(vacuumQuery);
    passed &= (vacuumSample.elevationDeltaMeters == 0.0 && vacuumSample.breakingFraction == 0.0);

    // 7. Meylan, Bennetts & Kohout (2014) IC4M2 frequency-dependent wave attenuation in sea ice.
    const double expectedRateTenSeconds = 2.12e-3 * 0.01 + 4.59e-2 * 1.0e-4;
    const double evaluatedRateTenSeconds = evaluateMeylanIceEnergyAttenuationRatePerMeter(0.10, 1.0, 1.0);
    passed &= (std::abs(evaluatedRateTenSeconds - expectedRateTenSeconds) < 1.0e-12);
    passed &= (std::abs(evaluateMeylanIceEnergyAttenuationRatePerMeter(0.10, 1.0, 4.0) - 2.0 * expectedRateTenSeconds) <
               1.0e-12);
    passed &= (std::abs(evaluateMeylanIceEnergyAttenuationRatePerMeter(0.10, 1.0, 0.25) -
                        0.5 * expectedRateTenSeconds) < 1.0e-12);
    // Continuous zero-thickness behavior: h = 0 m gives zero attenuation with monotonic increase across thin ice.
    const double zeroThicknessRate = evaluateMeylanIceEnergyAttenuationRatePerMeter(0.10, 1.0, 0.0);
    const double thinIceRate = evaluateMeylanIceEnergyAttenuationRatePerMeter(0.10, 1.0, 0.04);
    passed &= (zeroThicknessRate == 0.0 && thinIceRate > 0.0 && thinIceRate < 0.25 * expectedRateTenSeconds);
    const double swellAngularFrequencyTenSeconds = (2.0 * std::numbers::pi) / 10.0;
    const double expectedTransmissionOneHundredKilometers = std::exp(-0.5 * expectedRateTenSeconds * 1.0e5);
    passed &= (std::abs(evaluateMeylanIceAmplitudeTransmission(swellAngularFrequencyTenSeconds, 1.0, 1.0, 1.0e5) -
                        expectedTransmissionOneHundredKilometers) < 1.0e-12);
    passed &= (evaluateMeylanIceAmplitudeTransmission(swellAngularFrequencyTenSeconds, 0.0, 1.0, 1.0e5) == 1.0);
    passed &= (evaluateMeylanIceAmplitudeTransmission(swellAngularFrequencyTenSeconds, 0.9, 1.0, 0.0) == 1.0);
    // Short wind chop (T = 4 s) decays dramatically faster than long ocean swell (T = 12 s) across 30 km of pack ice.
    const double chopTransmissionThirtyKilometers =
        evaluateMeylanIceAmplitudeTransmission((2.0 * std::numbers::pi) / 4.0, 0.9, 1.0, 3.0e4);
    const double swellTransmissionThirtyKilometers =
        evaluateMeylanIceAmplitudeTransmission((2.0 * std::numbers::pi) / 12.0, 0.9, 1.0, 3.0e4);
    passed &= (chopTransmissionThirtyKilometers < 0.05 && swellTransmissionThirtyKilometers > 0.70);

    // 8. Squire et al. (1995) Archimedean rigid floating-floe heave transfer |sinc(k * D / 2)|.
    passed &= (evaluateSquireRigidFloeHeaveTransfer(0.001, 420.0) > 0.99);
    const double chopWavenumber = std::numbers::pi / 10.0; // lambda = 20 m
    const double brashFloeHeave = evaluateSquireRigidFloeHeaveTransfer(chopWavenumber, 16.0);
    const double tabularFloeHeave = evaluateSquireRigidFloeHeaveTransfer(chopWavenumber, 420.0);
    passed &= (brashFloeHeave > 0.20 && tabularFloeHeave < 0.03);

    DispersiveOceanWaveQuery marginalIceOpenLeadQuery = deepQuery;
    marginalIceOpenLeadQuery.peakWavePeriodSeconds = 6.5;
    marginalIceOpenLeadQuery.significantWaveHeightMeters = 3.5;
    marginalIceOpenLeadQuery.seaIceConcentrationFraction = 0.85;
    marginalIceOpenLeadQuery.seaIceThicknessMeters = 1.2;
    marginalIceOpenLeadQuery.marginalIcePenetrationMeters = 5.0e3;
    marginalIceOpenLeadQuery.floatingFloeDiameterMeters = 0.0;
    DispersiveOceanWaveQuery marginalIceBrashFloeQuery = marginalIceOpenLeadQuery;
    marginalIceBrashFloeQuery.floatingFloeDiameterMeters = 16.0;
    DispersiveOceanWaveQuery marginalIceTabularFloeQuery = marginalIceOpenLeadQuery;
    marginalIceTabularFloeQuery.floatingFloeDiameterMeters = 420.0;
    DispersiveOceanWaveQuery marginalIceDeepPackQuery = marginalIceOpenLeadQuery;
    marginalIceDeepPackQuery.marginalIcePenetrationMeters = 2.5e5;
    const auto openLeadSample = evaluateDispersiveOceanWaveSurface(marginalIceOpenLeadQuery);
    const auto brashFloeSample = evaluateDispersiveOceanWaveSurface(marginalIceBrashFloeQuery);
    const auto tabularFloeSample = evaluateDispersiveOceanWaveSurface(marginalIceTabularFloeQuery);
    const auto deepPackSample = evaluateDispersiveOceanWaveSurface(marginalIceDeepPackQuery);
    passed &= (openLeadSample.effectiveSignificantHeightMeters > 1.0);
    passed &=
        (brashFloeSample.effectiveSignificantHeightMeters < openLeadSample.effectiveSignificantHeightMeters &&
         tabularFloeSample.effectiveSignificantHeightMeters < 0.35 * brashFloeSample.effectiveSignificantHeightMeters);
    passed &=
        (deepPackSample.effectiveSignificantHeightMeters < 0.15 * openLeadSample.effectiveSignificantHeightMeters);
    passed &= (brashFloeSample.breakingFraction == 0.0 && tabularFloeSample.breakingFraction == 0.0);

    // Non-finite floatingFloeDiameterMeters must never leak NaN into breakingFraction.
    DispersiveOceanWaveQuery nonFiniteFloeQuery = breakerQuery;
    nonFiniteFloeQuery.floatingFloeDiameterMeters = std::numeric_limits<double>::quiet_NaN();
    const auto nonFiniteFloeSample = evaluateDispersiveOceanWaveSurface(nonFiniteFloeQuery);
    passed &=
        std::isfinite(nonFiniteFloeSample.elevationDeltaMeters) && std::isfinite(nonFiniteFloeSample.breakingFraction);

    // 9. Timco & Weeks (2010) thin-plate flexural wave-bending strain and storm breakup transition.
    const double swellWavenumber = ((2.0 * std::numbers::pi) / 10.0) * ((2.0 * std::numbers::pi) / 10.0) / earthGravity;
    const double calmStrain = evaluateTimcoWeeksFlexuralStrain(1.0, swellWavenumber, 0.08);
    const double stormStrain = evaluateTimcoWeeksFlexuralStrain(1.0, swellWavenumber, 4.0);
    passed &= (calmStrain < 0.6 * seaIceCriticalFlexuralStrain &&
               evaluateSeaIceFlexuralBreakupFraction(1.0, swellWavenumber, 0.08) == 0.0);
    passed &= (stormStrain > 1.8 * seaIceCriticalFlexuralStrain &&
               evaluateSeaIceFlexuralBreakupFraction(1.0, swellWavenumber, 4.0) == 1.0);

    // 10. Two-dimensional radix-2 IFFT closed-form plane-wave check and Hasselmann (1980) directional spreading laws.
    {
        detail::OceanWaveComplexGrid planeWaveGrid{};
        constexpr std::size_t modeHorizontal = 3U;
        constexpr std::size_t modeVertical = 2U;
        planeWaveGrid[modeHorizontal * detail::oceanWaveGridResolution + modeVertical] =
            detail::OceanWaveComplexSample{1.0f, 0.0f};
        detail::computeInverseFastFourierTransformTwoDimensional64(planeWaveGrid);
        double maximumTransformError = 0.0;
        for (std::size_t verticalIndex = 0U; verticalIndex < detail::oceanWaveGridResolution; ++verticalIndex) {
            for (std::size_t horizontalIndex = 0U; horizontalIndex < detail::oceanWaveGridResolution;
                 ++horizontalIndex) {
                const double expectedAngle =
                    (2.0 * std::numbers::pi / static_cast<double>(detail::oceanWaveGridResolution)) *
                    static_cast<double>(modeHorizontal * horizontalIndex + modeVertical * verticalIndex);
                const auto sample = planeWaveGrid[verticalIndex * detail::oceanWaveGridResolution + horizontalIndex];
                maximumTransformError = std::max(
                    maximumTransformError, std::abs(static_cast<double>(sample.realPart) - std::cos(expectedAngle)));
                maximumTransformError =
                    std::max(maximumTransformError,
                             std::abs(static_cast<double>(sample.imaginaryPart) - std::sin(expectedAngle)));
            }
        }
        passed &= (maximumTransformError < 1.0e-5);

        const double peakSpreading = detail::evaluateHasselmannDirectionalSpreadingExponent(1.05);
        const double chopSpreading = detail::evaluateHasselmannDirectionalSpreadingExponent(2.2);
        passed &= (peakSpreading > 8.5 && peakSpreading < 9.0 && chopSpreading < 2.0 && chopSpreading >= 1.5);

        // Verify analytical cosine-spreading normalization integrates to 1.0 over [-pi, pi].
        const double normalization = detail::evaluateCosineSpreadingNormalization(peakSpreading);
        double integral = 0.0;
        constexpr int angleSampleCount = 720;
        constexpr double angleStep = (2.0 * std::numbers::pi) / static_cast<double>(angleSampleCount);
        for (int angleIndex = 0; angleIndex < angleSampleCount; ++angleIndex) {
            const double angle = -std::numbers::pi + (static_cast<double>(angleIndex) + 0.5) * angleStep;
            integral += normalization * std::pow(0.5 * (1.0 + std::cos(angle)), peakSpreading) * angleStep;
        }
        passed &= (std::abs(integral - 1.0) < 1.0e-6);
    }

    // 11. Two-scale 2D directional JONSWAP spatial field: exact bitwise determinism, variance parity, zero mean,
    // Stokes positive skewness, directional crest anisotropy (eliminating isotropic circular bullseyes), unidirectional
    // downwind traveling propagation, intermediate-depth Airy shoaling, and global cube-face/pole/antipode continuity.
    {
        constexpr std::size_t patchResolution = 128U;
        constexpr double patchSpacingMeters = 2.0;
        constexpr double halfPatchResolution = 0.5 * static_cast<double>(patchResolution);
        DispersiveOceanWaveQuery spatialQuery = deepQuery;
        spatialQuery.elapsedSeconds = 12.5;
        spatialQuery.significantWaveHeightMeters = 3.2;
        spatialQuery.peakWavePeriodSeconds = 8.5;
        spatialQuery.dominantWaveDirectionUnit = {0.0, 0.0, 1.0};

        std::vector<double> elevationNow(patchResolution * patchResolution, 0.0);
        std::vector<double> elevationLater(patchResolution * patchResolution, 0.0);
        std::vector<double> primarySwellElevation(patchResolution * patchResolution, 0.0);
        double spatialSum = 0.0;
        double spatialSquaredSum = 0.0;
        double spatialCubedSum = 0.0;
        constexpr double propagationDeltaSeconds = 1.5;

        for (std::size_t alongIndex = 0U; alongIndex < patchResolution; ++alongIndex) {
            const double alongMeters = (static_cast<double>(alongIndex) - halfPatchResolution) * patchSpacingMeters;
            for (std::size_t crossIndex = 0U; crossIndex < patchResolution; ++crossIndex) {
                const double crossMeters = (static_cast<double>(crossIndex) - halfPatchResolution) * patchSpacingMeters;
                const core::Vector3Double directionUnit =
                    core::normalizeVector({spatialQuery.planetRadiusMeters, crossMeters, alongMeters});
                spatialQuery.surfaceDirectionUnit = directionUnit;
                spatialQuery.elapsedSeconds = 12.5;
                spatialQuery.filterWidthMeters = 0.25;
                const auto sampleNow = evaluateDispersiveOceanWaveSurface(spatialQuery);
                const auto sampleReplay = evaluateDispersiveOceanWaveSurface(spatialQuery);
                passed &= (sampleNow.elevationDeltaMeters == sampleReplay.elevationDeltaMeters &&
                           sampleNow.breakingFraction == sampleReplay.breakingFraction);

                const std::size_t flatIndex = alongIndex * patchResolution + crossIndex;
                const double elevation = sampleNow.elevationDeltaMeters;
                elevationNow[flatIndex] = elevation;
                spatialSum += elevation;
                spatialSquaredSum += elevation * elevation;
                spatialCubedSum += elevation * elevation * elevation;

                spatialQuery.elapsedSeconds = 12.5 + propagationDeltaSeconds;
                elevationLater[flatIndex] = evaluateDispersiveOceanWaveSurface(spatialQuery).elevationDeltaMeters;

                spatialQuery.elapsedSeconds = 12.5;
                spatialQuery.filterWidthMeters = 15.0;
                primarySwellElevation[flatIndex] =
                    evaluateDispersiveOceanWaveSurface(spatialQuery).elevationDeltaMeters;
            }
        }

        const double totalCellCount = static_cast<double>(patchResolution * patchResolution);
        const double spatialMean = spatialSum / totalCellCount;
        const double spatialVariance = (spatialSquaredSum / totalCellCount) - spatialMean * spatialMean;
        const double spatialRootMeanSquare = std::sqrt(std::max(spatialVariance, 0.0));
        const double measuredSignificantHeight = 4.0 * spatialRootMeanSquare;
        const double spatialSkewness =
            (spatialCubedSum / totalCellCount - 3.0 * spatialMean * spatialVariance -
             spatialMean * spatialMean * spatialMean) /
            std::max(spatialRootMeanSquare * spatialRootMeanSquare * spatialRootMeanSquare, 1.0e-12);
        passed &= (std::abs(spatialMean) < 0.05 * spatialQuery.significantWaveHeightMeters);
        passed &= (std::abs(measuredSignificantHeight - spatialQuery.significantWaveHeightMeters) <
                   0.10 * spatialQuery.significantWaveHeightMeters);
        passed &= (spatialSkewness > 0.08);

        const auto computeSlopeAnisotropy = [](const std::vector<double>& field) noexcept {
            double alongSlopeSquared = 0.0;
            double crossSlopeSquared = 0.0;
            for (std::size_t alongIndex = 1U; alongIndex + 1U < patchResolution; ++alongIndex) {
                for (std::size_t crossIndex = 1U; crossIndex + 1U < patchResolution; ++crossIndex) {
                    const double alongDifference = field[(alongIndex + 1U) * patchResolution + crossIndex] -
                                                   field[(alongIndex - 1U) * patchResolution + crossIndex];
                    const double crossDifference = field[alongIndex * patchResolution + (crossIndex + 1U)] -
                                                   field[alongIndex * patchResolution + (crossIndex - 1U)];
                    alongSlopeSquared += alongDifference * alongDifference;
                    crossSlopeSquared += crossDifference * crossDifference;
                }
            }
            return std::sqrt(alongSlopeSquared / std::max(crossSlopeSquared, 1.0e-18));
        };
        const double fullSpectrumAnisotropy = computeSlopeAnisotropy(elevationNow);
        const double primarySwellAnisotropy = computeSlopeAnisotropy(primarySwellElevation);
        passed &= (fullSpectrumAnisotropy > 1.30 && primarySwellAnisotropy > 1.55);

        // Downwind traveling wave propagation check: correlation must peak near positive c_p * dt (~20 m), not at 0.
        std::ptrdiff_t bestDownwindShiftCells = 0;
        double bestCorrelation = -2.0;
        double zeroShiftCorrelation = 0.0;
        double upwindCorrelation = 0.0;
        constexpr std::size_t shiftMarginCells = 16U;
        for (std::ptrdiff_t shiftCells = -16; shiftCells <= 16; ++shiftCells) {
            double dotProduct = 0.0;
            double normNow = 0.0;
            double normLater = 0.0;
            for (std::size_t alongIndex = shiftMarginCells; alongIndex + shiftMarginCells < patchResolution;
                 ++alongIndex) {
                const std::size_t shiftedAlongIndex =
                    static_cast<std::size_t>(static_cast<std::ptrdiff_t>(alongIndex) + shiftCells);
                for (std::size_t crossIndex = 0U; crossIndex < patchResolution; ++crossIndex) {
                    const double heightNow = elevationNow[alongIndex * patchResolution + crossIndex];
                    const double heightLater = elevationLater[shiftedAlongIndex * patchResolution + crossIndex];
                    dotProduct += heightNow * heightLater;
                    normNow += heightNow * heightNow;
                    normLater += heightLater * heightLater;
                }
            }
            const double correlation = dotProduct / std::sqrt(std::max(normNow * normLater, 1.0e-18));
            if (shiftCells == 0) {
                zeroShiftCorrelation = correlation;
            }
            if (shiftCells == -10) {
                upwindCorrelation = correlation;
            }
            if (correlation > bestCorrelation) {
                bestCorrelation = correlation;
                bestDownwindShiftCells = shiftCells;
            }
        }
        const double bestDownwindShiftMeters = static_cast<double>(bestDownwindShiftCells) * patchSpacingMeters;
        passed &= (bestDownwindShiftMeters >= 14.0 && bestDownwindShiftMeters <= 24.0 && bestCorrelation > 0.75 &&
                   bestCorrelation > zeroShiftCorrelation + 0.30 && bestCorrelation > upwindCorrelation + 0.50);

        // Depth-independent Eulerian IFFT phase contract:
        // (1) Sloping beach d(x) in [0.5, 10] m over 50 m at t = 600 s has bounded local slope (zero contour aliasing).
        // (2) Deep (2000 m) vs shallow (0.5 m) retain exact period & scaledElapsedTimeRootMeters conservation.
        // (3) Depth shift 10.0 -> 10.5 m produces zero GPU tile phase jump (bit-identical normalized IFFT grids).
        // (4) suppressResolvedSwellScale = true zeroes swell while preserving sub-grid chop variance.
        {
            DispersiveOceanWaveQuery beachQuery = deepQuery;
            beachQuery.significantWaveHeightMeters = 1.8;
            beachQuery.peakWavePeriodSeconds = 8.0;
            beachQuery.elapsedSeconds = 600.0;
            beachQuery.dominantWaveDirectionUnit = {0.0, 0.0, 1.0};
            constexpr std::size_t beachSampleCount = 101U;
            constexpr double beachSpacingMeters = 0.5;
            double previousBeachElevationMeters = 0.0;
            double maximumBeachSlope = 0.0;
            for (std::size_t sampleIndex = 0U; sampleIndex < beachSampleCount; ++sampleIndex) {
                const double alongMeters = static_cast<double>(sampleIndex) * beachSpacingMeters;
                beachQuery.localWaterDepthMeters = 0.5 + (9.5 * alongMeters) / 50.0;
                beachQuery.surfaceDirectionUnit =
                    core::normalizeVector({beachQuery.planetRadiusMeters, 0.0, alongMeters});
                const double currentElevationMeters =
                    evaluateDispersiveOceanWaveSurface(beachQuery).elevationDeltaMeters;
                if (sampleIndex > 0U) {
                    const double localSlope =
                        std::abs(currentElevationMeters - previousBeachElevationMeters) / beachSpacingMeters;
                    maximumBeachSlope = std::max(maximumBeachSlope, localSlope);
                }
                previousBeachElevationMeters = currentElevationMeters;
            }
            if (!(maximumBeachSlope < 0.75)) {
                std::fprintf(stderr,
                             "[FAIL] OceanWindWaveTests: sloping-beach contour phase aliasing detected "
                             "(maxSlope=%.4f at t=600 s)\n",
                             maximumBeachSlope);
                passed = false;
            }

            DispersiveOceanWaveQuery deepSpeedQuery = deepQuery;
            deepSpeedQuery.localWaterDepthMeters = 2000.0;
            deepSpeedQuery.significantWaveHeightMeters = 0.25;
            deepSpeedQuery.peakWavePeriodSeconds = 8.0;
            deepSpeedQuery.elapsedSeconds = 600.0;
            deepSpeedQuery.dominantWaveDirectionUnit = {0.0, 0.0, 1.0};
            DispersiveOceanWaveQuery shallowSpeedQuery = deepSpeedQuery;
            shallowSpeedQuery.localWaterDepthMeters = 0.5;

            const auto preparedDeep = detail::prepareDispersiveOceanWaveState(deepSpeedQuery);
            const auto preparedShallow = detail::prepareDispersiveOceanWaveState(shallowSpeedQuery);
            const double deepTimeExact = preparedDeep.transfer.rootSurfaceGravity * deepSpeedQuery.elapsedSeconds;
            passed &= preparedDeep.valid && preparedShallow.valid &&
                      (preparedDeep.scaledElapsedTimeRootMeters == deepTimeExact) &&
                      (preparedShallow.scaledElapsedTimeRootMeters == preparedDeep.scaledElapsedTimeRootMeters);

            const auto measureDownwindShiftMeters = [](DispersiveOceanWaveQuery query,
                                                       double deltaSeconds) noexcept -> double {
                constexpr std::size_t alongSampleCount = 160U;
                constexpr std::size_t crossSampleCount = 16U;
                constexpr double sampleSpacingMeters = 0.5;
                constexpr std::ptrdiff_t maximumShiftSamples = 64;
                std::vector<double> nowField(alongSampleCount * crossSampleCount, 0.0);
                std::vector<double> laterField(alongSampleCount * crossSampleCount, 0.0);
                for (std::size_t alongIndex = 0U; alongIndex < alongSampleCount; ++alongIndex) {
                    const double alongMeters = (static_cast<double>(alongIndex) - 80.0) * sampleSpacingMeters;
                    for (std::size_t crossIndex = 0U; crossIndex < crossSampleCount; ++crossIndex) {
                        const double crossMeters = (static_cast<double>(crossIndex) - 8.0) * 2.0;
                        query.surfaceDirectionUnit =
                            core::normalizeVector({query.planetRadiusMeters, crossMeters, alongMeters});
                        const std::size_t flatIndex = alongIndex * crossSampleCount + crossIndex;
                        query.elapsedSeconds = 600.0;
                        nowField[flatIndex] = evaluateDispersiveOceanWaveSurface(query).elevationDeltaMeters;
                        query.elapsedSeconds = 600.0 + deltaSeconds;
                        laterField[flatIndex] = evaluateDispersiveOceanWaveSurface(query).elevationDeltaMeters;
                    }
                }
                std::ptrdiff_t bestShift = 0;
                double bestScore = -2.0;
                for (std::ptrdiff_t shift = -8; shift <= maximumShiftSamples; ++shift) {
                    double dotProduct = 0.0;
                    double normFirst = 0.0;
                    double normSecond = 0.0;
                    for (std::size_t alongIndex = 8U; alongIndex + 64U < alongSampleCount; ++alongIndex) {
                        const std::size_t shiftedIndex =
                            static_cast<std::size_t>(static_cast<std::ptrdiff_t>(alongIndex) + shift);
                        for (std::size_t crossIndex = 0U; crossIndex < crossSampleCount; ++crossIndex) {
                            const double valueNow = nowField[alongIndex * crossSampleCount + crossIndex];
                            const double valueLater = laterField[shiftedIndex * crossSampleCount + crossIndex];
                            dotProduct += valueNow * valueLater;
                            normFirst += valueNow * valueNow;
                            normSecond += valueLater * valueLater;
                        }
                    }
                    const double score = dotProduct / std::sqrt(std::max(normFirst * normSecond, 1.0e-18));
                    if (score > bestScore) {
                        bestScore = score;
                        bestShift = shift;
                    }
                }
                return static_cast<double>(bestShift) * sampleSpacingMeters;
            };

            const double deepShiftMeters = measureDownwindShiftMeters(deepSpeedQuery, 2.0);
            const double shallowShiftMeters = measureDownwindShiftMeters(shallowSpeedQuery, 2.0);
            if (!(deepShiftMeters >= 16.0 && deepShiftMeters <= 30.0 &&
                  std::abs(shallowShiftMeters - deepShiftMeters) <= 2.0)) {
                std::fprintf(stderr,
                             "[FAIL] OceanWindWaveTests: deep-vs-shallow Eulerian period conservation failed "
                             "(deepShift=%.2f m shallowShift=%.2f m)\n",
                             deepShiftMeters, shallowShiftMeters);
                passed = false;
            }

            DispersiveOceanWaveQuery depthTenQuery = deepSpeedQuery;
            depthTenQuery.significantWaveHeightMeters = 2.4;
            depthTenQuery.localWaterDepthMeters = 10.0;
            DispersiveOceanWaveQuery depthTenHalfQuery = depthTenQuery;
            depthTenHalfQuery.localWaterDepthMeters = 10.5;
            const auto gpuSnapshotTen = exportOceanWaveGpuFieldSnapshot(depthTenQuery);
            const auto gpuSnapshotTenHalf = exportOceanWaveGpuFieldSnapshot(depthTenHalfQuery);
            if (!gpuSnapshotTen.active || !gpuSnapshotTenHalf.active ||
                gpuSnapshotTen.swellTileHalfFloatRgba != gpuSnapshotTenHalf.swellTileHalfFloatRgba ||
                gpuSnapshotTen.chopTileHalfFloatRgba != gpuSnapshotTenHalf.chopTileHalfFloatRgba) {
                std::fprintf(stderr,
                             "[FAIL] OceanWindWaveTests: GPU wave tile phase jumped across 10.0 -> 10.5 m depth\n");
                passed = false;
            }

            DispersiveOceanWaveQuery fullScaleQuery = deepQuery;
            fullScaleQuery.elapsedSeconds = 12.5;
            fullScaleQuery.suppressResolvedSwellScale = false;
            DispersiveOceanWaveQuery chopOnlyQuery = fullScaleQuery;
            chopOnlyQuery.suppressResolvedSwellScale = true;
            const auto preparedFullScale = detail::prepareDispersiveOceanWaveState(fullScaleQuery);
            const auto preparedChopOnly = detail::prepareDispersiveOceanWaveState(chopOnlyQuery);
            double fullSquaredSum = 0.0;
            double chopOnlySquaredSum = 0.0;
            constexpr std::size_t chopCheckSampleCount = 64U;
            for (std::size_t sampleIndex = 0U; sampleIndex < chopCheckSampleCount; ++sampleIndex) {
                const double alongMeters = static_cast<double>(sampleIndex) * 2.0;
                fullScaleQuery.surfaceDirectionUnit =
                    core::normalizeVector({fullScaleQuery.planetRadiusMeters, 0.0, alongMeters});
                chopOnlyQuery.surfaceDirectionUnit = fullScaleQuery.surfaceDirectionUnit;
                const double fullElevation = evaluateDispersiveOceanWaveSurface(fullScaleQuery).elevationDeltaMeters;
                const double chopElevation = evaluateDispersiveOceanWaveSurface(chopOnlyQuery).elevationDeltaMeters;
                fullSquaredSum += fullElevation * fullElevation;
                chopOnlySquaredSum += chopElevation * chopElevation;
            }
            const double fullRootMeanSquare = std::sqrt(fullSquaredSum / static_cast<double>(chopCheckSampleCount));
            const double chopOnlyRootMeanSquare =
                std::sqrt(chopOnlySquaredSum / static_cast<double>(chopCheckSampleCount));
            if (!(preparedFullScale.valid && preparedChopOnly.valid &&
                  preparedFullScale.swellRootVarianceMeters > 0.5 && preparedFullScale.chopRootVarianceMeters > 0.05 &&
                  preparedChopOnly.swellRootVarianceMeters == 0.0 &&
                  preparedChopOnly.chopRootVarianceMeters == preparedFullScale.chopRootVarianceMeters &&
                  chopOnlyRootMeanSquare > 0.03 && chopOnlyRootMeanSquare < 0.55 * fullRootMeanSquare)) {
                std::fprintf(stderr,
                             "[FAIL] OceanWindWaveTests: suppressResolvedSwellScale failed "
                             "(fullSwell=%.4f chopOnlySwell=%.4f fullRms=%.4f chopOnlyRms=%.4f)\n",
                             preparedFullScale.swellRootVarianceMeters, preparedChopOnly.swellRootVarianceMeters,
                             fullRootMeanSquare, chopOnlyRootMeanSquare);
                passed = false;
            }

            // (5) Coastal chop-only fast-path at depth = 40 m (above ~34.4 m threshold, below 489 m swell threshold)
            //     matches deep-water chop variance within < 1e-4 while skipping shallow tanh dispersion loops.
            DispersiveOceanWaveQuery coastalChopQuery = chopOnlyQuery;
            coastalChopQuery.localWaterDepthMeters = 40.0;
            const auto preparedCoastalChop = detail::prepareDispersiveOceanWaveState(coastalChopQuery);
            if (!preparedCoastalChop.valid || preparedCoastalChop.swellRootVarianceMeters != 0.0 ||
                std::abs(preparedCoastalChop.chopRootVarianceMeters - preparedChopOnly.chopRootVarianceMeters) >
                    1.0e-5) {
                std::fprintf(stderr,
                             "[FAIL] OceanWindWaveTests: coastal chop-only fast-path mismatch at 40 m depth "
                             "(coastalChop=%.6f deepChop=%.6f)\n",
                             preparedCoastalChop.chopRootVarianceMeters, preparedChopOnly.chopRootVarianceMeters);
                passed = false;
            }

            // (6) True 2D multi-directional wave propagation flux vector from cached 64x64 Hilbert conjugate:
            //     strong positive along-wind correlation with elevation, genuine non-zero cross-wind oblique flux
            //     from Hasselmann spreading, and matching total RMS magnitude.
            DispersiveOceanWaveQuery directionalFluxQuery = deepQuery;
            directionalFluxQuery.significantWaveHeightMeters = 2.4;
            directionalFluxQuery.peakWavePeriodSeconds = 7.5;
            directionalFluxQuery.elapsedSeconds = 18.0;
            directionalFluxQuery.dominantWaveDirectionUnit = {0.0, 0.0, 1.0};
            directionalFluxQuery.filterWidthMeters = 2.5;
            directionalFluxQuery.computeDirectionalWaveFlux = true;
            double elevationSquaredTotal = 0.0;
            double alongFluxSquaredTotal = 0.0;
            double crossFluxSquaredTotal = 0.0;
            double alongElevationCrossProduct = 0.0;
            constexpr std::size_t fluxGridSamples = 16U;
            for (std::size_t rowIndex = 0U; rowIndex < fluxGridSamples; ++rowIndex) {
                const double crossMeters = static_cast<double>(rowIndex) * 7.5;
                for (std::size_t columnIndex = 0U; columnIndex < fluxGridSamples; ++columnIndex) {
                    const double alongMeters = static_cast<double>(columnIndex) * 7.5;
                    directionalFluxQuery.surfaceDirectionUnit =
                        core::normalizeVector({directionalFluxQuery.planetRadiusMeters, crossMeters, alongMeters});
                    const auto fluxSample = evaluateDispersiveOceanWaveSurface(directionalFluxQuery);
                    const double alongFluxMeters = fluxSample.wavePropagationFluxWorldMeters.coordinateZ;
                    const double crossFluxMeters = fluxSample.wavePropagationFluxWorldMeters.coordinateY;
                    elevationSquaredTotal += fluxSample.elevationDeltaMeters * fluxSample.elevationDeltaMeters;
                    alongFluxSquaredTotal += alongFluxMeters * alongFluxMeters;
                    crossFluxSquaredTotal += crossFluxMeters * crossFluxMeters;
                    alongElevationCrossProduct += fluxSample.elevationDeltaMeters * alongFluxMeters;
                }
            }
            const double alongCorrelation = alongElevationCrossProduct /
                                            std::sqrt(std::max(elevationSquaredTotal * alongFluxSquaredTotal, 1.0e-18));
            const double crossToAlongRootMeanSquareRatio =
                std::sqrt(crossFluxSquaredTotal / std::max(alongFluxSquaredTotal, 1.0e-18));
            const double totalFluxToElevationRootMeanSquareRatio =
                std::sqrt((alongFluxSquaredTotal + crossFluxSquaredTotal) / std::max(elevationSquaredTotal, 1.0e-18));
            if (!(alongCorrelation > 0.80) || !(crossToAlongRootMeanSquareRatio > 0.20) ||
                !(totalFluxToElevationRootMeanSquareRatio > 0.75 && totalFluxToElevationRootMeanSquareRatio < 1.35)) {
                std::fprintf(stderr,
                             "[FAIL] OceanWindWaveTests: 2D multi-directional wave flux failed "
                             "(alongCorr=%.4f crossRatio=%.4f totalRatio=%.4f)\n",
                             alongCorrelation, crossToAlongRootMeanSquareRatio,
                             totalFluxToElevationRootMeanSquareRatio);
                passed = false;
            }
        }

        // Intermediate-depth Airy shoaling increase before breaking (depth = 4.5 m vs deep 4000 m, H_s = 1.2 m).
        DispersiveOceanWaveQuery deepShoalControl = deepQuery;
        deepShoalControl.significantWaveHeightMeters = 1.2;
        deepShoalControl.peakWavePeriodSeconds = 11.0;
        deepShoalControl.localWaterDepthMeters = 4000.0;
        DispersiveOceanWaveQuery intermediateShoalQuery = deepShoalControl;
        intermediateShoalQuery.localWaterDepthMeters = 4.5;
        const auto deepControlSample = evaluateDispersiveOceanWaveSurface(deepShoalControl);
        const auto intermediateShoalSample = evaluateDispersiveOceanWaveSurface(intermediateShoalQuery);
        passed &= (intermediateShoalSample.effectiveSignificantHeightMeters >
                   1.05 * deepControlSample.effectiveSignificantHeightMeters);

        // Global cube-face seam, corner, South Pole, antipode, and degenerate-wind safety & continuity checks.
        const std::array<core::Vector3Double, 7U> globalProbeDirections{{
            {0.0, 1.0, 0.0},
            {0.0, -1.0, 0.0},
            {-1.0, 0.0, 0.0},
            {0.0, 0.0, -1.0},
            core::normalizeVector({1.0, 1.0, 0.0}),
            core::normalizeVector({1.0, 1.0, 1.0}),
            core::normalizeVector({-1.0, -1.0, -1.0}),
        }};
        for (const auto& probeDirection : globalProbeDirections) {
            DispersiveOceanWaveQuery probeQuery = deepQuery;
            probeQuery.surfaceDirectionUnit = probeDirection;
            probeQuery.dominantWaveDirectionUnit = {0.0, 0.0, 0.0};
            const auto degenerateWindSample = evaluateDispersiveOceanWaveSurface(probeQuery);
            passed &= std::isfinite(degenerateWindSample.elevationDeltaMeters) &&
                      std::isfinite(degenerateWindSample.breakingFraction);

            probeQuery.dominantWaveDirectionUnit = {0.3, -0.7, 0.6};
            const auto sampleFirst = evaluateDispersiveOceanWaveSurface(probeQuery);
            const core::Vector3Double tangentOffset = core::normalizeVector(core::computeCrossProduct(
                probeDirection, std::abs(probeDirection.coordinateY) < 0.9 ? core::Vector3Double{0.0, 1.0, 0.0}
                                                                           : core::Vector3Double{1.0, 0.0, 0.0}));
            probeQuery.surfaceDirectionUnit = core::normalizeVector(core::addVectors(
                probeDirection, core::scaleVector(tangentOffset, 0.25 / probeQuery.planetRadiusMeters)));
            const auto sampleNeighbor = evaluateDispersiveOceanWaveSurface(probeQuery);
            passed &= std::isfinite(sampleFirst.elevationDeltaMeters) &&
                      std::isfinite(sampleNeighbor.elevationDeltaMeters) &&
                      std::abs(sampleNeighbor.elevationDeltaMeters - sampleFirst.elevationDeltaMeters) < 0.35;
        }

        // Multithreaded bit-exactness check across independent worker threads (each with its own thread-local cache).
        constexpr std::size_t threadedSampleCount = 256U;
        std::vector<double> serialElevations(threadedSampleCount, 0.0);
        std::vector<double> parallelElevations(threadedSampleCount, 0.0);
        const auto evaluateIndexedPoint = [&](std::size_t sampleIndex) noexcept {
            DispersiveOceanWaveQuery pointQuery = spatialQuery;
            pointQuery.elapsedSeconds = 12.5;
            pointQuery.filterWidthMeters = 0.25;
            const double angle = 0.024 * static_cast<double>(sampleIndex);
            pointQuery.surfaceDirectionUnit =
                core::normalizeVector({std::cos(angle), std::sin(angle) * 0.7, std::sin(angle) * 0.714});
            return evaluateDispersiveOceanWaveSurface(pointQuery).elevationDeltaMeters;
        };
        for (std::size_t sampleIndex = 0U; sampleIndex < threadedSampleCount; ++sampleIndex) {
            serialElevations[sampleIndex] = evaluateIndexedPoint(sampleIndex);
        }
        core::WorkQueue waveWorkerQueue(4U);
        waveWorkerQueue.runBatch(threadedSampleCount, [&](std::size_t sampleIndex) {
            parallelElevations[sampleIndex] = evaluateIndexedPoint(sampleIndex);
        });
        for (std::size_t sampleIndex = 0U; sampleIndex < threadedSampleCount; ++sampleIndex) {
            passed &= (serialElevations[sampleIndex] == parallelElevations[sampleIndex]);
        }

        // 12. Precomputed log-depth shoaling/Stokes transfer lookup table matches exact 16-band quadrature within
        //     < 5e-4 m across coastal depths [0.05 m, 488 m], explicitly including 19 m and 42 m continental shelf.
        {
            double maximumTransferHeightErrorMeters = 0.0;
            double maximumElevationErrorMeters = 0.0;
            detail::PreparedJonswapQuadratureCache lookupCache{};
            detail::PreparedJonswapQuadratureCache exactCache{};
            const std::array<double, 4U> testPeriodsSeconds{4.5, 8.5, 11.5, 15.0};
            const std::array<double, 3U> testSignificantHeightsMeters{0.8, 2.8, 4.5};
            const std::array<double, 2U> testGravitiesMetersPerSecondSquared{3.72, 9.80665};
            const std::array<double, 12U> keyDepthsMeters{0.06, 0.25, 0.75, 1.5,  4.5,   10.0,
                                                          19.0, 27.5, 42.0, 85.0, 200.0, 450.0};
            const detail::OceanWaveTwoScaleAnalyticSample referenceAnalytic{
                .swellElevationNormalized = 1.15,
                .swellHilbertNormalized = -0.35,
                .chopElevationNormalized = 0.72,
                .chopHilbertNormalized = 0.48,
            };
            for (const double gravity : testGravitiesMetersPerSecondSquared) {
                for (const double periodSeconds : testPeriodsSeconds) {
                    for (const double significantHeightMeters : testSignificantHeightsMeters) {
                        for (const double depthMeters : keyDepthsMeters) {
                            DispersiveOceanWaveQuery coastalQuery = deepQuery;
                            coastalQuery.surfaceGravityMetersPerSecondSquared = gravity;
                            coastalQuery.peakWavePeriodSeconds = periodSeconds;
                            coastalQuery.significantWaveHeightMeters = significantHeightMeters;
                            coastalQuery.localWaterDepthMeters = depthMeters;
                            coastalQuery.filterWidthMeters = 0.25;

                            const auto lookupTransfer = detail::evaluateOceanWaveSpectralTransfer(
                                lookupCache, coastalQuery, 0.25, false, false);
                            detail::ensurePreparedJonswapQuadratureCache(exactCache, periodSeconds, gravity, 0.25);
                            detail::OceanWaveSpectralTransferResult exactTransfer{};
                            exactTransfer.peakWavenumberRadiansPerMeter = exactCache.peakWavenumberRadiansPerMeter;
                            exactTransfer.rootSurfaceGravity = exactCache.rootSurfaceGravity;
                            const bool exactValid = detail::evaluateExactBandQuadratureSpectralTransfer(
                                exactCache, coastalQuery, false, false, exactTransfer);
                            exactTransfer.breakingAmplitudeScale =
                                (exactTransfer.breakingLimitMeters > 0.0 &&
                                 exactTransfer.rawShoaledSignificantHeightMeters > exactTransfer.breakingLimitMeters)
                                    ? (exactTransfer.breakingLimitMeters /
                                       exactTransfer.rawShoaledSignificantHeightMeters)
                                    : 1.0;

                            if (!lookupTransfer.valid || !exactValid) {
                                passed = false;
                                continue;
                            }
                            const auto evaluateEffectiveElevation =
                                [&](const detail::OceanWaveSpectralTransferResult& transfer) noexcept {
                                    const double shorelineTaper =
                                        depthMeters >= 0.35 ? 1.0
                                                            : math::evaluateSmoothStep(minimumOceanWaveWaterDepthMeters,
                                                                                       0.35, depthMeters);
                                    const double multiplier = transfer.breakingAmplitudeScale * shorelineTaper;
                                    const double effectiveHeight =
                                        transfer.rawShoaledSignificantHeightMeters * multiplier;
                                    const double swellRoot = multiplier * transfer.swellRootVarianceMeters;
                                    const double chopRoot = multiplier * transfer.chopRootVarianceMeters;
                                    const double linearMeters = swellRoot * referenceAnalytic.swellElevationNormalized +
                                                                chopRoot * referenceAnalytic.chopElevationNormalized;
                                    const double hilbertMeters = swellRoot * referenceAnalytic.swellHilbertNormalized +
                                                                 chopRoot * referenceAnalytic.chopHilbertNormalized;
                                    const double stokesCoefficient =
                                        std::min(0.5 * transfer.meanLocalWavenumber * transfer.meanStokesFactor,
                                                 maximumStokesSecondHarmonicAmplitudeRatio /
                                                     std::max(0.5 * effectiveHeight, 0.15));
                                    const double rawElevation =
                                        linearMeters + stokesCoefficient * (linearMeters * linearMeters -
                                                                            hilbertMeters * hilbertMeters);
                                    return std::clamp(rawElevation, -0.45 * depthMeters,
                                                      std::max(0.75 * transfer.breakingLimitMeters, 0.25));
                                };

                            const double lookupHeight = lookupTransfer.rawShoaledSignificantHeightMeters *
                                                        lookupTransfer.breakingAmplitudeScale;
                            const double exactHeight =
                                exactTransfer.rawShoaledSignificantHeightMeters * exactTransfer.breakingAmplitudeScale;
                            maximumTransferHeightErrorMeters =
                                std::max(maximumTransferHeightErrorMeters, std::abs(lookupHeight - exactHeight));
                            maximumElevationErrorMeters = std::max(maximumElevationErrorMeters,
                                                                   std::abs(evaluateEffectiveElevation(lookupTransfer) -
                                                                            evaluateEffectiveElevation(exactTransfer)));
                        }
                    }
                }
            }
            if (!(maximumTransferHeightErrorMeters < 5.0e-4) || !(maximumElevationErrorMeters < 5.0e-4)) {
                std::fprintf(stderr,
                             "[FAIL] OceanWindWaveTests: shallow transfer lookup accuracy exceeded 5e-4 m "
                             "(maxHeightError=%.6f m maxElevationError=%.6f m)\n",
                             maximumTransferHeightErrorMeters, maximumElevationErrorMeters);
                passed = false;
            }
        }

        // 13. Shared per-tick read-only wave-field synthesis cache deduplicates concurrent 12-thread misses on a fresh
        //     elapsedSeconds tick and reuses the exact synthesized tiles inside exportOceanWaveGpuFieldSnapshot.
        {
            DispersiveOceanWaveQuery freshTickQuery = deepQuery;
            freshTickQuery.elapsedSeconds = 912.345;
            freshTickQuery.localWaterDepthMeters = 19.0;
            freshTickQuery.significantWaveHeightMeters = 2.8;
            freshTickQuery.peakWavePeriodSeconds = 9.2;
            freshTickQuery.dominantWaveDirectionUnit = {0.0, 0.0, 1.0};
            freshTickQuery.surfaceDirectionUnit = {1.0, 0.0, 0.0};

            const std::uint64_t synthesisCountBefore = detail::readSharedOceanWavePatchSynthesisCount();
            constexpr std::size_t concurrentWorkerCount = 12U;
            std::vector<double> workerElevations(concurrentWorkerCount, 0.0);
            core::WorkQueue twelveThreadQueue(concurrentWorkerCount);
            twelveThreadQueue.runBatch(concurrentWorkerCount, [&](std::size_t workerIndex) {
                workerElevations[workerIndex] = evaluateDispersiveOceanWaveSurface(freshTickQuery).elevationDeltaMeters;
            });
            const std::uint64_t synthesisCountAfterWorkers = detail::readSharedOceanWavePatchSynthesisCount();
            const OceanWaveGpuFieldSnapshot gpuFieldAtSameTick = exportOceanWaveGpuFieldSnapshot(freshTickQuery);
            const std::uint64_t synthesisCountAfterGpuExport = detail::readSharedOceanWavePatchSynthesisCount();

            bool allWorkersBitExact = true;
            for (std::size_t workerIndex = 1U; workerIndex < concurrentWorkerCount; ++workerIndex) {
                allWorkersBitExact &= (workerElevations[workerIndex] == workerElevations[0U]);
            }
            const std::uint64_t synthesizedPatchesForTick = synthesisCountAfterWorkers - synthesisCountBefore;
            const std::uint64_t extraSynthesesForGpuExport = synthesisCountAfterGpuExport - synthesisCountAfterWorkers;
            if (!allWorkersBitExact || !gpuFieldAtSameTick.active || synthesizedPatchesForTick == 0U ||
                synthesizedPatchesForTick > 4U || extraSynthesesForGpuExport != 0U) {
                std::fprintf(stderr,
                             "[FAIL] OceanWindWaveTests: shared cache deduplication failed "
                             "(bitExact=%d workerSyntheses=%llu gpuExtraSyntheses=%llu)\n",
                             allWorkersBitExact ? 1 : 0, static_cast<unsigned long long>(synthesizedPatchesForTick),
                             static_cast<unsigned long long>(extraSynthesesForGpuExport));
                passed = false;
            }
        }
    }

    if (!passed) {
        std::fprintf(
            stderr,
            "[FAIL] OceanWindWaveTests core laws failed (mean=%.4f rms=%.4f expectedRms=%.4f skew=%.4f break=%.3f)\n",
            meanElevation, rootMeanSquareElevation, expectedRootMeanSquare, skewness, peakBreakingFraction);
    }
    return passed;
}

bool checkPlanetaryOceanWindAndFetchIntegration() {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 2U;
    parameters.enableAtmosphere = true;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    if (!initialized) {
        std::fprintf(stderr, "[FAIL] OceanWindWaveTests: initializePlanetColumns failed: %s\n",
                     initialized.error().c_str());
        return false;
    }
    auto columns = std::move(*initialized);
    const auto& grid = columns.grid;
    columns.atmosphere.surfacePressurePascals = 101'325.0;
    columns.atmosphere.meanMolarMassKilogramsPerMole = 0.02897;
    columns.atmosphere.effectiveBondAlbedo = 0.30;
    columns.atmosphere.infraredOpticalDepth = 1.0;

    // Construct a clean half-continent (x < 0 dry), half-ocean (x >= 0 wet, 2 km deep) planet with consolidated
    // polar pack ice (|y| > 0.85 -> 95% ice cover) and temperate mid-latitude open ocean.
    const std::uint32_t cellCount = columns.columnCount();
    std::uint32_t leewardBayCell = cellCount;
    std::uint32_t openOceanCell = cellCount;
    std::uint32_t polarPackIceCell = cellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        const double area = grid->cellAreasSquareMeters[cellIndex];
        const double absoluteY = std::abs(direction.coordinateY);
        columns.surfaceTemperatureKelvin[cellIndex] = 295.0 - 45.0 * absoluteY;
        if (direction.coordinateX >= 0.0) {
            columns.elevationMeters[cellIndex] = -2000.0;
            columns.waterMassKilograms[cellIndex] =
                2000.0 * area * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            if (absoluteY > 0.85) {
                columns.surfaceIceFraction[cellIndex] = 0.95;
                columns.surfaceIceMassKilograms[cellIndex] = 3.0 * area * 916.7;
                if (polarPackIceCell >= cellCount) {
                    polarPackIceCell = cellIndex;
                }
            } else {
                columns.surfaceIceFraction[cellIndex] = 0.0;
                columns.surfaceIceMassKilograms[cellIndex] = 0.0;
            }
        } else {
            columns.elevationMeters[cellIndex] = 800.0;
            columns.waterMassKilograms[cellIndex] = 0.0;
            columns.surfaceIceFraction[cellIndex] = 0.0;
            columns.surfaceIceMassKilograms[cellIndex] = 0.0;
        }
    }

    // 1T == NT bit-exact determinism.
    const auto serialField = evaluatePlanetaryOceanWindAndFetch(columns, 1.0e17, nullptr);
    core::WorkQueue workQueue(4U);
    const auto parallelField = evaluatePlanetaryOceanWindAndFetch(columns, 1.0e17, &workQueue);
    bool passed = serialField.hasAnyWindWaves && parallelField.hasAnyWindWaves &&
                  serialField.columnSamples.size() == cellCount && parallelField.columnSamples.size() == cellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount && passed; ++cellIndex) {
        const auto& firstSample = serialField.columnSamples[cellIndex];
        const auto& secondSample = parallelField.columnSamples[cellIndex];
        passed &= (firstSample.windSpeedTenMetersPerSecond == secondSample.windSpeedTenMetersPerSecond) &&
                  (firstSample.fetchMeters == secondSample.fetchMeters) &&
                  (firstSample.significantWaveHeightMeters == secondSample.significantWaveHeightMeters) &&
                  (firstSample.peakWavePeriodSeconds == secondSample.peakWavePeriodSeconds);
    }

    // Verify polar consolidated pack ice has exact zero fetch & wind-wave height, while mid-latitude open ocean has
    // strong storm-track swells and sheltered leeward coast has shorter fetch than downwind open ocean.
    if (polarPackIceCell < cellCount) {
        const auto& polarSample = serialField.columnSamples[polarPackIceCell];
        passed &= (polarSample.fetchMeters == 0.0f && polarSample.significantWaveHeightMeters == 0.0f);
    } else {
        passed = false;
    }

    double minimumCoastalFetch = 1.0e12;
    double maximumOpenOceanFetch = 0.0;
    double maximumOpenOceanHeight = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& sample = serialField.columnSamples[cellIndex];
        if (sample.significantWaveHeightMeters > 0.0f) {
            if (sample.fetchMeters < minimumCoastalFetch) {
                minimumCoastalFetch = sample.fetchMeters;
                leewardBayCell = cellIndex;
            }
            if (sample.fetchMeters > maximumOpenOceanFetch) {
                maximumOpenOceanFetch = sample.fetchMeters;
                openOceanCell = cellIndex;
            }
            maximumOpenOceanHeight =
                std::max(maximumOpenOceanHeight, static_cast<double>(sample.significantWaveHeightMeters));
        }
    }
    passed &=
        (leewardBayCell < cellCount && openOceanCell < cellCount && maximumOpenOceanFetch > 2.0 * minimumCoastalFetch &&
         maximumOpenOceanHeight > 1.0 && maximumOpenOceanHeight < 12.0);

    // Vacuum control must produce zero ocean wind waves everywhere.
    auto vacuumColumns = columns;
    vacuumColumns.parameters.enableAtmosphere = false;
    const auto vacuumField = evaluatePlanetaryOceanWindAndFetch(vacuumColumns, 1.0e17, nullptr);
    passed &= !vacuumField.hasAnyWindWaves;
    for (const auto& sample : vacuumField.columnSamples) {
        passed &= (sample.significantWaveHeightMeters == 0.0f && sample.windSpeedTenMetersPerSecond == 0.0f);
    }

    // Marginal Ice Zone propagation check on a compact L3 mesh whose neighbor spacing (~140 km, matching Earth
    // L6 ~111 km) resolves both active penetration (< 300 km) and deep interior pack-ice cutoff (> 300 km).
    planetColumns::PlanetParameters marginalIceParameters{};
    marginalIceParameters.seed = 42U;
    marginalIceParameters.subdivisionLevel = 3U;
    marginalIceParameters.enableAtmosphere = true;
    auto marginalIceInitialized = planetEvolution::initializePlanetColumns(marginalIceParameters);
    if (!marginalIceInitialized) {
        std::fprintf(stderr, "[FAIL] OceanWindWaveTests: marginal ice initializePlanetColumns failed\n");
        return false;
    }
    auto marginalIceColumns = std::move(*marginalIceInitialized);
    auto scaledGrid = std::make_shared<world::voronoiSphere::VoronoiSphereGrid>(*marginalIceColumns.grid);
    const double radiusScale = 1.0e6 / std::max(scaledGrid->planetRadiusMeters, 1.0);
    scaledGrid->planetRadiusMeters = 1.0e6;
    for (double& area : scaledGrid->cellAreasSquareMeters) {
        area *= radiusScale * radiusScale;
    }
    marginalIceColumns.grid = scaledGrid;
    const auto& marginalIceGrid = *marginalIceColumns.grid;
    marginalIceColumns.atmosphere.surfacePressurePascals = 101'325.0;
    marginalIceColumns.atmosphere.meanMolarMassKilogramsPerMole = 0.02897;
    marginalIceColumns.atmosphere.effectiveBondAlbedo = 0.30;
    marginalIceColumns.atmosphere.infraredOpticalDepth = 1.0;
    const std::uint32_t marginalIceCellCount = marginalIceColumns.columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < marginalIceCellCount; ++cellIndex) {
        const auto& direction = marginalIceGrid.cellDirections[cellIndex];
        const double area = marginalIceGrid.cellAreasSquareMeters[cellIndex];
        marginalIceColumns.elevationMeters[cellIndex] = -2000.0;
        marginalIceColumns.waterMassKilograms[cellIndex] =
            2000.0 * area * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        marginalIceColumns.surfaceTemperatureKelvin[cellIndex] = 290.0 - 45.0 * std::abs(direction.coordinateY);
        if (direction.coordinateY > 0.60) {
            marginalIceColumns.surfaceIceFraction[cellIndex] = 0.95;
            marginalIceColumns.surfaceIceMassKilograms[cellIndex] = 1.2 * area * seaIceDensityKilogramsPerCubicMeter;
        } else {
            marginalIceColumns.surfaceIceFraction[cellIndex] = 0.0;
            marginalIceColumns.surfaceIceMassKilograms[cellIndex] = 0.0;
        }
    }
    const auto marginalIceSerial = evaluatePlanetaryOceanWindAndFetch(marginalIceColumns, 1.0e17, nullptr);
    const auto marginalIceParallel = evaluatePlanetaryOceanWindAndFetch(marginalIceColumns, 1.0e17, &workQueue);
    passed &= marginalIceSerial.hasAnyWindWaves && marginalIceParallel.hasAnyWindWaves;
    std::size_t activeMarginalIcePackCells = 0U;
    std::size_t fracturedMarginalIceCells = 0U;
    std::size_t deepInteriorPackCells = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < marginalIceCellCount; ++cellIndex) {
        const auto& first = marginalIceSerial.columnSamples[cellIndex];
        const auto& second = marginalIceParallel.columnSamples[cellIndex];
        passed &= (first.significantWaveHeightMeters == second.significantWaveHeightMeters &&
                   first.peakWavePeriodSeconds == second.peakWavePeriodSeconds &&
                   first.dominantWaveDirectionX == second.dominantWaveDirectionX &&
                   first.dominantWaveDirectionY == second.dominantWaveDirectionY &&
                   first.dominantWaveDirectionZ == second.dominantWaveDirectionZ &&
                   first.marginalIcePenetrationMeters == second.marginalIcePenetrationMeters &&
                   first.seaIceFlexuralBreakupFraction == second.seaIceFlexuralBreakupFraction);
        if (marginalIceColumns.surfaceIceFraction[cellIndex] >= 0.90) {
            if (first.marginalIcePenetrationMeters > 0.0f &&
                first.marginalIcePenetrationMeters < static_cast<float>(maximumMarginalIceZonePropagationMeters) &&
                first.significantWaveHeightMeters > 0.4f) {
                ++activeMarginalIcePackCells;
                if (first.seaIceFlexuralBreakupFraction > 0.20f) {
                    ++fracturedMarginalIceCells;
                }
            } else if (first.marginalIcePenetrationMeters ==
                           static_cast<float>(maximumMarginalIceZonePropagationMeters) &&
                       first.significantWaveHeightMeters == 0.0f && first.seaIceFlexuralBreakupFraction == 0.0f) {
                ++deepInteriorPackCells;
            }
        } else {
            passed &= (first.marginalIcePenetrationMeters == 0.0f);
        }
    }
    passed &= (activeMarginalIcePackCells >= 4U && fracturedMarginalIceCells >= 2U && deepInteriorPackCells >= 2U);

    // Shallow coastal shelf check: finite-depth wavenumber k^2 amplification increases flexural breakup over a 6 m
    // shelf relative to a 2000 m deep ocean under moderate incident swell.
    auto shallowShelfColumns = marginalIceColumns;
    for (std::uint32_t cellIndex = 0U; cellIndex < marginalIceCellCount; ++cellIndex) {
        if (shallowShelfColumns.surfaceIceFraction[cellIndex] >= 0.90) {
            const double area = marginalIceGrid.cellAreasSquareMeters[cellIndex];
            shallowShelfColumns.elevationMeters[cellIndex] = -6.0;
            shallowShelfColumns.waterMassKilograms[cellIndex] =
                6.0 * area * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            shallowShelfColumns.surfaceIceMassKilograms[cellIndex] = 0.8 * area * seaIceDensityKilogramsPerCubicMeter;
        }
    }
    auto deepShelfControlColumns = shallowShelfColumns;
    for (std::uint32_t cellIndex = 0U; cellIndex < marginalIceCellCount; ++cellIndex) {
        if (deepShelfControlColumns.surfaceIceFraction[cellIndex] >= 0.90) {
            const double area = marginalIceGrid.cellAreasSquareMeters[cellIndex];
            deepShelfControlColumns.elevationMeters[cellIndex] = -2000.0;
            deepShelfControlColumns.waterMassKilograms[cellIndex] =
                2000.0 * area * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        }
    }
    const auto shallowShelfField = evaluatePlanetaryOceanWindAndFetch(shallowShelfColumns, 1.0e17, nullptr);
    const auto deepShelfControlField = evaluatePlanetaryOceanWindAndFetch(deepShelfControlColumns, 1.0e17, nullptr);
    double shallowBreakupSum = 0.0;
    double deepBreakupSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < marginalIceCellCount; ++cellIndex) {
        if (shallowShelfColumns.surfaceIceFraction[cellIndex] >= 0.90) {
            shallowBreakupSum +=
                static_cast<double>(shallowShelfField.columnSamples[cellIndex].seaIceFlexuralBreakupFraction);
            deepBreakupSum +=
                static_cast<double>(deepShelfControlField.columnSamples[cellIndex].seaIceFlexuralBreakupFraction);
        }
    }
    passed &= (shallowBreakupSum > deepBreakupSum + 0.25);

    // Calm-cove anti-shadowing check: a sheltered 0.02 m coastal cove directly adjacent to pack ice must not block a
    // neighboring 4.0 m open-ocean storm cell from propagating swell into the ice pack.
    {
        PlanetaryOceanWindWaveField coveField = marginalIceSerial;
        std::vector<std::uint8_t> coveOpenWaterMask(marginalIceCellCount, 0U);
        std::uint32_t testedPackCell = marginalIceCellCount;
        for (std::uint32_t cellIndex = 0U; cellIndex < marginalIceCellCount; ++cellIndex) {
            if (marginalIceColumns.surfaceIceFraction[cellIndex] < 0.15) {
                coveOpenWaterMask[cellIndex] = 1U;
            }
            coveField.columnSamples[cellIndex] = ColumnOceanWindWaveSample{};
        }
        for (std::uint32_t cellIndex = 0U; cellIndex < marginalIceCellCount && testedPackCell >= marginalIceCellCount;
             ++cellIndex) {
            if (marginalIceColumns.surfaceIceFraction[cellIndex] < 0.90) {
                continue;
            }
            std::vector<std::uint32_t> adjacentOpenCells;
            const std::uint8_t neighborCount = marginalIceGrid.cellPolygonVertexCounts[cellIndex];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighborIndex = marginalIceGrid.cellNeighborIndices[cellIndex][slot];
                if (neighborIndex < marginalIceCellCount && coveOpenWaterMask[neighborIndex] != 0U) {
                    adjacentOpenCells.push_back(neighborIndex);
                }
            }
            if (adjacentOpenCells.size() >= 2U) {
                testedPackCell = cellIndex;
                coveField.columnSamples[adjacentOpenCells[0U]].significantWaveHeightMeters = 0.02f;
                coveField.columnSamples[adjacentOpenCells[0U]].peakWavePeriodSeconds = 4.0f;
                coveField.columnSamples[adjacentOpenCells[0U]].dominantWaveDirectionY = 1.0f;
                coveField.columnSamples[adjacentOpenCells[1U]].significantWaveHeightMeters = 4.0f;
                coveField.columnSamples[adjacentOpenCells[1U]].peakWavePeriodSeconds = 10.0f;
                coveField.columnSamples[adjacentOpenCells[1U]].dominantWaveDirectionY = 1.0f;
            }
        }
        propagateMarginalIceZoneSwell(marginalIceGrid, marginalIceColumns, coveOpenWaterMask, coveField);
        passed &= (testedPackCell < marginalIceCellCount &&
                   coveField.columnSamples[testedPackCell].significantWaveHeightMeters > 2.0f);
    }

    if (!passed) {
        std::fprintf(stderr,
                     "[FAIL] OceanWindWaveTests integration failed (minFetch=%.0f maxFetch=%.0f maxHs=%.3f "
                     "activePack=%zu fractured=%zu deepPack=%zu shallowBreakup=%.3f deepBreakup=%.3f)\n",
                     minimumCoastalFetch, maximumOpenOceanFetch, maximumOpenOceanHeight, activeMarginalIcePackCells,
                     fracturedMarginalIceCells, deepInteriorPackCells, shallowBreakupSum, deepBreakupSum);
    }
    return passed;
}

} // namespace

int runOceanWindWaveCoreTests() {
    return checkOceanWindWaveCoreLaws() ? 0 : 1;
}

int runOceanWindWaveIntegrationTests() {
    return checkPlanetaryOceanWindAndFetchIntegration() ? 0 : 1;
}

} // namespace derivean::simulation::test
