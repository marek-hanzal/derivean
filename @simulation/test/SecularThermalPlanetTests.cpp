// 412 lines. Cohesive planetary integration, canonical path-independence, ablation,
// and 0->4.5 Gyr conservation verification suite for Krok 1.1-1.2 secular mantle convection.
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>
#include <stop_token>

namespace derivean::simulation::test {
namespace {

void requireCondition(int& failureCount, bool condition, const char* description) {
    if (!condition) {
        std::fprintf(stderr, "[FAIL] %s\n", description);
        ++failureCount;
    } else {
        std::printf("[PASS] %s\n", description);
    }
}

void verifyInitializationPathIndependenceAndGuards(int& failureCount) {
    using namespace secularThermal;
    const double secondsPerYear = chronology::secondsPerJulianYear;

    // 1. Berger (1978) obliquity insolation & bidirectional Year-0 CMB conduction (hot magma ocean heats cooler core).
    const auto standardInitial = initializeSecularThermalPlanet(
        {.subdivisionLevel = sphere::standardPlanetarySubdivisionLevel});
    const auto orbitConfiguration = astronomy::makePostImpactOrbitConfiguration();
    const double exactPolarWeight = std::sin(orbitConfiguration.axialObliquityRadians) / std::numbers::pi;
    double weightedSum = 0.0;
    double northernSum = 0.0;
    double southernSum = 0.0;
    double equatorialSum = 0.0;
    double polarSum = 0.0;
    std::size_t northernCount = 0U;
    std::size_t southernCount = 0U;
    std::size_t equatorialCount = 0U;
    std::size_t polarCount = 0U;
    for (std::size_t cellIndex = 0U; cellIndex < standardInitial.grid->totalCellCount; ++cellIndex) {
        const double weight = standardInitial.cellInsolationWeightFactors[cellIndex];
        const double sineLatitude = standardInitial.grid->cellDirections[cellIndex].coordinateY;
        weightedSum += weight * standardInitial.grid->cellAreasSquareMeters[cellIndex];
        if (sineLatitude > 0.0) { northernSum += weight; ++northernCount; }
        else if (sineLatitude < 0.0) { southernSum += weight; ++southernCount; }
        if (std::abs(sineLatitude) < 0.12) { equatorialSum += weight; ++equatorialCount; }
        if (std::abs(sineLatitude) > 0.96) { polarSum += weight; ++polarCount; }
    }
    const double meanWeight = weightedSum / standardInitial.grid->totalSurfaceAreaSquareMeters;
    const double equatorialMean = equatorialSum / static_cast<double>(equatorialCount);
    const double polarMean = polarSum / static_cast<double>(polarCount);
    const bool insolationAndYearZeroCoreValid =
        standardInitial.lastAdvanceSucceeded &&
        std::abs(meanWeight - 0.25) < 1.0e-12 &&
        std::abs(northernSum / static_cast<double>(northernCount) -
                 southernSum / static_cast<double>(southernCount)) < 2.0e-3 &&
        equatorialMean > 0.29 && equatorialMean < 0.33 &&
        std::abs(polarMean - exactPolarWeight) < 0.02 &&
        // Year-0 magma ocean base (3600 * 1.62 = 5832 K) exceeds initial 5350 K core -> conductive core heating (< 0).
        standardInitial.core.coreMantleBoundaryTotalPowerWatts < -1.0e12;
    requireCondition(failureCount, insolationAndYearZeroCoreValid,
        "Year-0 initialization satisfies Berger (1978) insolation normalization and conducts magma-ocean heat into cooler core");

    // 2. Canonical path-independence (direct, split, and cancelled/resumed runs) in early and convective eras.
    const SecularThermalConfiguration coarseConfiguration{.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel};
    const double earlyHorizonSeconds = 4'000.0 * secondsPerYear;
    const auto directEarly = evaluateSecularThermalPlanetAtAge(coarseConfiguration, earlyHorizonSeconds);

    auto splitSession = initializeSecularThermalPlanet(coarseConfiguration);
    SecularThermalPlanetState earlySample{};
    const bool splitSucceeded =
        advanceSecularThermalCanonicalSteps(splitSession, 1'500.0 * secondsPerYear) &&
        sampleSecularThermalPlanetAtTarget(splitSession, 1'500.0 * secondsPerYear, earlySample) &&
        advanceSecularThermalCanonicalSteps(splitSession, 2'750.0 * secondsPerYear) &&
        sampleSecularThermalPlanetAtTarget(splitSession, 2'750.0 * secondsPerYear, earlySample) &&
        advanceSecularThermalCanonicalSteps(splitSession, earlyHorizonSeconds) &&
        sampleSecularThermalPlanetAtTarget(splitSession, earlyHorizonSeconds, earlySample);

    auto cancelledSession = initializeSecularThermalPlanet(coarseConfiguration);
    std::stop_source stopSource;
    stopSource.request_stop();
    const bool stopRespected =
        !advanceSecularThermalCanonicalSteps(cancelledSession, earlyHorizonSeconds, stopSource.get_token());
    SecularThermalPlanetState resumedSample{};
    const bool resumedSucceeded =
        advanceSecularThermalCanonicalSteps(cancelledSession, earlyHorizonSeconds) &&
        sampleSecularThermalPlanetAtTarget(cancelledSession, earlyHorizonSeconds, resumedSample);

    bool earlyBitIdentical = directEarly.lastAdvanceSucceeded && splitSucceeded && stopRespected && resumedSucceeded &&
        earlySample.elapsedSeconds == earlyHorizonSeconds &&
        resumedSample.elapsedSeconds == earlyHorizonSeconds &&
        earlySample.completedSubstepCount == directEarly.completedSubstepCount &&
        resumedSample.completedSubstepCount == directEarly.completedSubstepCount &&
        earlySample.core.coreEnthalpyJoules == directEarly.core.coreEnthalpyJoules &&
        resumedSample.core.coreEnthalpyJoules == directEarly.core.coreEnthalpyJoules;
    for (std::size_t cellIndex = 0U; earlyBitIdentical && cellIndex < directEarly.cells.size(); ++cellIndex) {
        earlyBitIdentical =
            earlySample.cells[cellIndex].surfaceTemperatureKelvin == directEarly.cells[cellIndex].surfaceTemperatureKelvin &&
            earlySample.cells[cellIndex].mantlePotentialTemperatureKelvin == directEarly.cells[cellIndex].mantlePotentialTemperatureKelvin &&
            earlySample.cells[cellIndex].mantleConvectionPotentialPascals == directEarly.cells[cellIndex].mantleConvectionPotentialPascals &&
            resumedSample.cells[cellIndex].surfaceTemperatureKelvin == directEarly.cells[cellIndex].surfaceTemperatureKelvin &&
            resumedSample.cells[cellIndex].mantlePotentialTemperatureKelvin == directEarly.cells[cellIndex].mantlePotentialTemperatureKelvin;
    }

    const double convectiveHorizonSeconds = 500.0e6 * secondsPerYear;
    const auto directConvective = evaluateSecularThermalPlanetAtAge(coarseConfiguration, convectiveHorizonSeconds);
    auto splitConvectiveSession = initializeSecularThermalPlanet(coarseConfiguration);
    SecularThermalPlanetState convectiveSample{};
    const bool convectiveSplitSucceeded =
        advanceSecularThermalCanonicalSteps(splitConvectiveSession, 100.0e6 * secondsPerYear) &&
        sampleSecularThermalPlanetAtTarget(splitConvectiveSession, 100.0e6 * secondsPerYear, convectiveSample) &&
        advanceSecularThermalCanonicalSteps(splitConvectiveSession, 275.0e6 * secondsPerYear) &&
        sampleSecularThermalPlanetAtTarget(splitConvectiveSession, 275.0e6 * secondsPerYear, convectiveSample) &&
        advanceSecularThermalCanonicalSteps(splitConvectiveSession, convectiveHorizonSeconds) &&
        sampleSecularThermalPlanetAtTarget(splitConvectiveSession, convectiveHorizonSeconds, convectiveSample);
    bool convectiveBitIdentical = directConvective.lastAdvanceSucceeded && convectiveSplitSucceeded &&
        convectiveSample.elapsedSeconds == convectiveHorizonSeconds &&
        convectiveSample.completedSubstepCount == directConvective.completedSubstepCount &&
        convectiveSample.rootMeanSquareMantleSpeedMetersPerSecond ==
            directConvective.rootMeanSquareMantleSpeedMetersPerSecond &&
        convectiveSample.core.coreMantleBoundaryTemperatureKelvin ==
            directConvective.core.coreMantleBoundaryTemperatureKelvin;
    for (std::size_t cellIndex = 0U; convectiveBitIdentical && cellIndex < directConvective.cells.size(); ++cellIndex) {
        convectiveBitIdentical =
            convectiveSample.cells[cellIndex].mantlePotentialTemperatureKelvin ==
                directConvective.cells[cellIndex].mantlePotentialTemperatureKelvin &&
            convectiveSample.cells[cellIndex].lowerMantlePotentialTemperatureKelvin ==
                directConvective.cells[cellIndex].lowerMantlePotentialTemperatureKelvin &&
            convectiveSample.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond ==
                directConvective.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond;
    }
    requireCondition(failureCount, earlyBitIdentical && convectiveBitIdentical,
        "Canonical stepping is bit-identical across direct jumps, intermediate stops, and cancellations in early and convective eras");

    // 3. Invalid planet radii (< 6,371 km Earth PREM shell), grid-radius mismatch, invalid targets, and radius-invariant core power.
    bool invalidGeometriesRejected = true;
    for (const double invalidRadiusMeters : {3'000'000.0, 3'500'000.0, 4'151'000.0, 6'000'000.0}) {
        SecularThermalConfiguration invalidRadiusConfiguration = coarseConfiguration;
        invalidRadiusConfiguration.planetRadiusMeters = invalidRadiusMeters;
        auto invalidRadiusState = initializeSecularThermalPlanet(invalidRadiusConfiguration);
        if (invalidRadiusState.lastAdvanceSucceeded || !invalidRadiusState.cells.empty() ||
            advanceSecularThermalPlanet(invalidRadiusState, 1'000.0 * secondsPerYear)) {
            invalidGeometriesRejected = false;
        }
    }
    const auto mismatchedGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, 2.0 * planetReferenceRadiusMeters);
    const auto mismatchedRadiusState = initializeSecularThermalPlanet(coarseConfiguration, mismatchedGrid);
    if (mismatchedRadiusState.lastAdvanceSucceeded || !mismatchedRadiusState.cells.empty()) {
        invalidGeometriesRejected = false;
    }

    SecularThermalConfiguration fineStepConfiguration = coarseConfiguration;
    fineStepConfiguration.maximumSecularStepYears = 1.0;
    auto fineStepState = initializeSecularThermalPlanet(fineStepConfiguration);
    const bool fineStepSucceeded = advanceSecularThermalPlanet(fineStepState, 5.0 * secondsPerYear);

    auto tinyStepState = initializeSecularThermalPlanet(coarseConfiguration);
    const bool tinyStepSucceeded = advanceSecularThermalPlanet(tinyStepState, 5.0e-10) &&
        tinyStepState.elapsedSeconds == 5.0e-10 && tinyStepState.ledger.energyBalanceWithinTolerance;
    const bool invalidTargetsRejected =
        !advanceSecularThermalPlanet(tinyStepState, 0.0) &&
        !advanceSecularThermalPlanet(tinyStepState, std::numeric_limits<double>::quiet_NaN());

    SecularThermalConfiguration doubleRadiusConfiguration = coarseConfiguration;
    doubleRadiusConfiguration.planetRadiusMeters = 2.0 * planetReferenceRadiusMeters;
    const auto singleRadiusPlanet = initializeSecularThermalPlanet(coarseConfiguration);
    const auto doubleRadiusPlanet = initializeSecularThermalPlanet(doubleRadiusConfiguration);
    const double corePowerRatio = doubleRadiusPlanet.core.coreMantleBoundaryTotalPowerWatts /
        singleRadiusPlanet.core.coreMantleBoundaryTotalPowerWatts;
    const bool guardsAndScalingValid = invalidGeometriesRejected &&
        fineStepSucceeded && fineStepState.completedSubstepCount >= 5U &&
        tinyStepSucceeded && invalidTargetsRejected &&
        std::abs(corePowerRatio - 1.0) < 1.0e-9;
    requireCondition(failureCount, guardsAndScalingValid,
        "Unsupported radii (<6371 km), grid mismatches, invalid targets, sub-nanosecond steps, and radius-invariant core power hold");
}

void verifyFullTimelineEvolutionAndConservation(int& failureCount) {
    using namespace secularThermal;
    const double secondsPerYear = chronology::secondsPerJulianYear;
    const double fullAgeSeconds = chronology::planetGenerationYears * secondsPerYear;

    // 1. L=4 (2,562 cells) full 0 -> 4.5 Gyr coupled evolution.
    const SecularThermalConfiguration standardConfiguration{
        .subdivisionLevel = sphere::standardPlanetarySubdivisionLevel};
    auto state = initializeSecularThermalPlanet(standardConfiguration);
    const auto startWall = std::chrono::steady_clock::now();
    const bool reachedTenMillionYears = advanceSecularThermalPlanet(state, 10.0e6 * secondsPerYear);
    const double tenMillionYearTemperature = state.meanMantlePotentialTemperatureKelvin;
    const double tenMillionYearMeltFraction = state.meanMantleMeltFraction;
    const bool reachedOneBillionYears = reachedTenMillionYears &&
        advanceSecularThermalPlanet(state, 1.0e9 * secondsPerYear);
    const double oneBillionYearPotential0 = state.cells[0U].mantleConvectionPotentialPascals;
    const bool reachedFullAge = reachedOneBillionYears && advanceSecularThermalPlanet(state, fullAgeSeconds);
    const double totalWallMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startWall).count();

    constexpr double metersPerSecondToCentimetersPerYear = 100.0 * chronology::secondsPerJulianYear;
    const double finalGeothermalMilliwatts = state.meanGeothermalHeatFluxWattsPerSquareMeter * 1.0e3;
    const double finalGeothermalTerawatts = state.totalGeothermalPowerWatts * 1.0e-12;
    const double initialRadiogenicTerawatts = mantleTotalMassKilograms *
        interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(
            standardConfiguration.interiorConfiguration, 0.0) * 1.0e-12;
    const double finalRadiogenicTerawatts = state.radiogenicPowerWatts * 1.0e-12;
    const double finalCorePowerTerawatts = state.core.coreMantleBoundaryTotalPowerWatts * 1.0e-12;
    const double finalInnerCoreKilometers = state.core.innerCoreRadiusMeters * 1.0e-3;
    const double rootMeanSquareCentimetersPerYear =
        state.rootMeanSquareMantleSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear;
    const double peakSpeedCentimetersPerYear =
        state.maximumMantleSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear;
    const double peakUpwellingCentimetersPerYear =
        state.maximumMantleUpwellingVelocityMetersPerSecond * metersPerSecondToCentimetersPerYear;
    const double peakDownwellingCentimetersPerYear =
        state.maximumMantleDownwellingVelocityMetersPerSecond * metersPerSecondToCentimetersPerYear;

    std::printf(
        "[secular-thermal] L=4 (2562 cells) 0->4.5 Gyr in %.1f ms (%llu steps): "
        "lockup=%.2f Myr, T_u(10Myr)=%.1f K -> T_u(4.5Gyr)=%.1f K (T_l=%.1f K, dT=%.1f K), "
        "q_geo=%.1f mW/m2 (%.1f TW), H=%.1f->%.1f TW, Q_cmb=%.1f TW, T_cmb=%.1f K, "
        "R_ic=%.1f km (onset=%.2f Gyr), S=%.1f->%.1f W/m2, drift=%.3e\n",
        totalWallMilliseconds,
        static_cast<unsigned long long>(state.completedSubstepCount),
        state.magmaOceanLockupAgeYears.value_or(-1.0) * 1.0e-6,
        tenMillionYearTemperature,
        state.meanMantlePotentialTemperatureKelvin,
        state.meanLowerMantlePotentialTemperatureKelvin,
        state.mantlePotentialTemperatureContrastKelvin,
        finalGeothermalMilliwatts,
        finalGeothermalTerawatts,
        initialRadiogenicTerawatts,
        finalRadiogenicTerawatts,
        finalCorePowerTerawatts,
        state.core.coreMantleBoundaryTemperatureKelvin,
        finalInnerCoreKilometers,
        state.innerCoreNucleationAgeYears.value_or(-1.0) * 1.0e-9,
        astronomy::evaluatePlanetaryAstronomy(astronomy::makePostImpactOrbitConfiguration(), 0.0)
            .solarConstantWattsPerSquareMeter,
        state.solarConstantWattsPerSquareMeter,
        state.ledger.relativeEnergyBalanceResidual
    );
    std::printf(
        "[secular-convection] L=4 @4.5Gyr: u_rms=%.2f cm/yr, u_max=%.2f cm/yr, "
        "w_up=%.2f cm/yr, w_down=%.2f cm/yr, plumes=%u, upwelling=%.1f%%\n",
        rootMeanSquareCentimetersPerYear,
        peakSpeedCentimetersPerYear,
        peakUpwellingCentimetersPerYear,
        peakDownwellingCentimetersPerYear,
        state.activePlumeCount,
        state.upwellingAreaFraction * 100.0
    );

    const bool lockupPhysical = reachedFullAge && state.lastAdvanceSucceeded &&
        state.elapsedSeconds == fullAgeSeconds &&
        state.magmaOceanLockupAgeYears.has_value() &&
        *state.magmaOceanLockupAgeYears >= 2.0e5 && *state.magmaOceanLockupAgeYears <= 1.0e7 &&
        tenMillionYearMeltFraction <= magmaOceanRheologicalLockupMeltFraction;
    const bool modernEarthPhysical =
        state.meanMantlePotentialTemperatureKelvin >= 1450.0 && state.meanMantlePotentialTemperatureKelvin <= 1750.0 &&
        state.meanLowerMantlePotentialTemperatureKelvin > state.meanMantlePotentialTemperatureKelvin &&
        finalGeothermalMilliwatts >= 60.0 && finalGeothermalMilliwatts <= 110.0 &&
        initialRadiogenicTerawatts >= 95.0 && initialRadiogenicTerawatts <= 115.0 &&
        finalRadiogenicTerawatts >= 19.0 && finalRadiogenicTerawatts <= 23.0 &&
        state.solarConstantWattsPerSquareMeter >= 1345.0 && state.solarConstantWattsPerSquareMeter <= 1365.0 &&
        state.core.coreMantleBoundaryTemperatureKelvin >= 3600.0 && state.core.coreMantleBoundaryTemperatureKelvin <= 4250.0 &&
        finalCorePowerTerawatts >= 5.0 && finalCorePowerTerawatts <= 18.0 &&
        finalInnerCoreKilometers >= 500.0 && finalInnerCoreKilometers <= 1350.0 &&
        state.ledger.energyBalanceWithinTolerance &&
        std::abs(state.ledger.relativeEnergyBalanceResidual) < 1.0e-11;

    double netDivergenceIntegral = 0.0;
    double absoluteDivergenceIntegral = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < state.cells.size(); ++cellIndex) {
        const double flux = state.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond *
            state.grid->cellAreasSquareMeters[cellIndex];
        netDivergenceIntegral += flux;
        absoluteDivergenceIntegral += std::abs(flux);
    }
    const double relativeDivergenceError =
        absoluteDivergenceIntegral > 0.0 ? std::abs(netDivergenceIntegral) / absoluteDivergenceIntegral : 1.0;
    const bool convectionPhysical =
        relativeDivergenceError < 1.0e-12 &&
        rootMeanSquareCentimetersPerYear >= 0.3 && rootMeanSquareCentimetersPerYear <= 15.0 &&
        peakUpwellingCentimetersPerYear > 0.2 && peakDownwellingCentimetersPerYear > 0.2 &&
        state.mantlePotentialTemperatureContrastKelvin >= 50.0 &&
        state.activePlumeCount >= 4U && state.activePlumeCount <= 40U &&
        state.upwellingAreaFraction >= 0.10 && state.upwellingAreaFraction <= 0.70 &&
        std::abs(state.cells[0U].mantleConvectionPotentialPascals - oneBillionYearPotential0) > 1.0e4;
    requireCondition(failureCount, lockupPhysical && modernEarthPhysical && convectionPhysical,
        "4.5 Gyr L=4 evolution hits Earth lockup, mantle/core/inner-core benchmarks, <1e-11 energy drift, and <1e-12 divergence");

    // 2. Causal ablations (zero gravity, disabled convection, no radiogenics, no core) & 5x step refinement.
    const SecularThermalConfiguration baselineCoarseConfiguration{.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel};
    SecularThermalConfiguration zeroGravityConfiguration = baselineCoarseConfiguration;
    zeroGravityConfiguration.surfaceGravityMetersPerSecondSquared = 0.0;
    SecularThermalConfiguration disabledConvectionConfiguration = baselineCoarseConfiguration;
    disabledConvectionConfiguration.enableMantleConvection = false;
    SecularThermalConfiguration noRadiogenicConfiguration = baselineCoarseConfiguration;
    noRadiogenicConfiguration.enableRadiogenicHeating = false;
    SecularThermalConfiguration noCoreConfiguration = baselineCoarseConfiguration;
    noCoreConfiguration.enableCoreHeatFlux = false;
    SecularThermalConfiguration refinedConvectiveConfiguration = baselineCoarseConfiguration;
    refinedConvectiveConfiguration.maximumSecularStepYears = 1.0e6;
    SecularThermalConfiguration refinedNonConvectiveConfiguration = disabledConvectionConfiguration;
    refinedNonConvectiveConfiguration.maximumSecularStepYears = 1.0e6;

    const auto baselineCoarse = evaluateSecularThermalPlanetAtAge(baselineCoarseConfiguration, fullAgeSeconds);
    const auto repeatedBaseline = evaluateSecularThermalPlanetAtAge(baselineCoarseConfiguration, fullAgeSeconds);
    const auto zeroGravityState = evaluateSecularThermalPlanetAtAge(zeroGravityConfiguration, fullAgeSeconds);
    const auto disabledConvectionState = evaluateSecularThermalPlanetAtAge(disabledConvectionConfiguration, fullAgeSeconds);
    const auto noRadiogenicState = evaluateSecularThermalPlanetAtAge(noRadiogenicConfiguration, fullAgeSeconds);
    const auto noCoreState = evaluateSecularThermalPlanetAtAge(noCoreConfiguration, fullAgeSeconds);
    const auto refinedConvectiveState = evaluateSecularThermalPlanetAtAge(refinedConvectiveConfiguration, fullAgeSeconds);
    const auto refinedNonConvectiveState = evaluateSecularThermalPlanetAtAge(refinedNonConvectiveConfiguration, fullAgeSeconds);

    const bool ablationsValid =
        baselineCoarse.lastAdvanceSucceeded && baselineCoarse.elapsedSeconds == fullAgeSeconds &&
        zeroGravityState.lastAdvanceSucceeded && zeroGravityState.elapsedSeconds == fullAgeSeconds &&
        zeroGravityState.rootMeanSquareMantleSpeedMetersPerSecond == 0.0 && zeroGravityState.activePlumeCount == 0U &&
        zeroGravityState.ledger.energyBalanceWithinTolerance &&
        disabledConvectionState.lastAdvanceSucceeded && disabledConvectionState.rootMeanSquareMantleSpeedMetersPerSecond == 0.0 &&
        disabledConvectionState.activePlumeCount == 0U && disabledConvectionState.ledger.energyBalanceWithinTolerance &&
        noRadiogenicState.lastAdvanceSucceeded && noRadiogenicState.ledger.cumulativeRadiogenicEnergyJoules == 0.0 &&
        baselineCoarse.meanMantlePotentialTemperatureKelvin - noRadiogenicState.meanMantlePotentialTemperatureKelvin > 100.0 &&
        noRadiogenicState.ledger.energyBalanceWithinTolerance &&
        noCoreState.lastAdvanceSucceeded && noCoreState.ledger.cumulativeCoreToMantleEnergyJoules == 0.0 &&
        noCoreState.core.coreMantleBoundaryTemperatureKelvin == initialCoreMantleBoundaryTemperatureKelvin &&
        noCoreState.core.innerCoreRadiusMeters == 0.0 && noCoreState.ledger.energyBalanceWithinTolerance;
    requireCondition(failureCount, ablationsValid,
        "Zero-gravity, disabled-convection, no-radiogenic, and no-core 4.5 Gyr ablations reach full age and conserve energy");

    const auto computeBulkMantleTemperature = [](const SecularThermalPlanetState& planet) {
        return upperMantleMassFraction * planet.meanMantlePotentialTemperatureKelvin +
            lowerMantleMassFraction * planet.meanLowerMantlePotentialTemperatureKelvin;
    };
    const double nonConvectiveDifference = std::abs(
        disabledConvectionState.meanMantlePotentialTemperatureKelvin -
        refinedNonConvectiveState.meanMantlePotentialTemperatureKelvin);
    const double convectiveBulkDifference = std::abs(
        computeBulkMantleTemperature(baselineCoarse) - computeBulkMantleTemperature(refinedConvectiveState));
    const double convectiveCoreDifference = std::abs(
        baselineCoarse.core.coreMantleBoundaryTemperatureKelvin -
        refinedConvectiveState.core.coreMantleBoundaryTemperatureKelvin);
    const bool convergedAndDeterministic =
        refinedConvectiveState.lastAdvanceSucceeded && refinedNonConvectiveState.lastAdvanceSucceeded &&
        nonConvectiveDifference < 1.5 && convectiveBulkDifference < 6.0 && convectiveCoreDifference < 5.0 &&
        baselineCoarse.meanMantlePotentialTemperatureKelvin == repeatedBaseline.meanMantlePotentialTemperatureKelvin &&
        baselineCoarse.ledger.energyBalanceResidualJoules == repeatedBaseline.ledger.energyBalanceResidualJoules;
    std::printf("[secular-convergence] 1D dT=%.3f K, convective bulk dT=%.3f K (dT_cmb=%.3f K)\n",
        nonConvectiveDifference, convectiveBulkDifference, convectiveCoreDifference);
    requireCondition(failureCount, convergedAndDeterministic,
        "4.5 Gyr integration is bit-deterministic and converges under 5x step refinement");

    // 3. L=5 (10,242 cells) mesh agreement, conservation, and timing.
    SecularThermalConfiguration highDetailConfiguration = standardConfiguration;
    highDetailConfiguration.subdivisionLevel = sphere::highDetailPlanetarySubdivisionLevel;
    const auto highDetailStart = std::chrono::steady_clock::now();
    const auto highDetailState = evaluateSecularThermalPlanetAtAge(highDetailConfiguration, fullAgeSeconds);
    const double highDetailWallMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - highDetailStart).count();
    const double highDetailBulkDifference =
        std::abs(computeBulkMantleTemperature(highDetailState) - computeBulkMantleTemperature(state));
    const bool highDetailValid =
        highDetailState.lastAdvanceSucceeded && highDetailState.elapsedSeconds == fullAgeSeconds &&
        highDetailState.cells.size() == 10242U &&
        highDetailState.ledger.energyBalanceWithinTolerance &&
        std::abs(highDetailState.ledger.relativeEnergyBalanceResidual) < 1.0e-11 &&
        highDetailBulkDifference < 3.0 &&
        std::abs(highDetailState.meanMantlePotentialTemperatureKelvin - state.meanMantlePotentialTemperatureKelvin) < 6.0 &&
        std::abs(highDetailState.meanLowerMantlePotentialTemperatureKelvin - state.meanLowerMantlePotentialTemperatureKelvin) < 6.0 &&
        highDetailState.activePlumeCount >= 4U;
    std::printf(
        "[secular-thermal] L=5 (10242 cells) 0->4.5 Gyr in %.1f ms (%llu steps), "
        "T_u=%.1f K (T_l=%.1f K, dT=%.1f K), u_rms=%.2f cm/yr, plumes=%u, drift=%.3e (%s)\n",
        highDetailWallMilliseconds,
        static_cast<unsigned long long>(highDetailState.completedSubstepCount),
        highDetailState.meanMantlePotentialTemperatureKelvin,
        highDetailState.meanLowerMantlePotentialTemperatureKelvin,
        highDetailState.mantlePotentialTemperatureContrastKelvin,
        highDetailState.rootMeanSquareMantleSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear,
        highDetailState.activePlumeCount,
        highDetailState.ledger.relativeEnergyBalanceResidual,
        highDetailValid ? "PASS" : "FAIL"
    );
    if (!highDetailValid) ++failureCount;
}

} // namespace

int runSecularThermalPlanetTests() {
    int failureCount = 0;
    verifyInitializationPathIndependenceAndGuards(failureCount);
    verifyFullTimelineEvolutionAndConservation(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
