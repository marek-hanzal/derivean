#include "SimulationTestSupport.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateDispersiveOceanWaveSurface.hpp"
#include "column-hydrosphere/fn/EvaluateJonswapSeaStateLaws.hpp"
#include "column-hydrosphere/fn/EvaluateOceanWindAndFetch.hpp"
#include "column-hydrosphere/fn/EvaluateWaveIceInteraction.hpp"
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
