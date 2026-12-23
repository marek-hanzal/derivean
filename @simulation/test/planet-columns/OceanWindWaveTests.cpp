#include "SimulationTestSupport.hpp"

#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateDispersiveOceanWaveSurface.hpp"
#include "column-hydrosphere/fn/EvaluateJonswapSeaStateLaws.hpp"
#include "column-hydrosphere/fn/EvaluateOceanWindAndFetch.hpp"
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

    if (!passed) {
        std::fprintf(stderr, "[FAIL] OceanWindWaveTests integration failed (minFetch=%.0f maxFetch=%.0f maxHs=%.3f)\n",
                     minimumCoastalFetch, maximumOpenOceanFetch, maximumOpenOceanHeight);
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
