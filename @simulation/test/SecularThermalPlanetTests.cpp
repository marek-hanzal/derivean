// 413 lines. Cohesive CPU physics verification suite for Krok 1.1 secular thermal evolution:
// enthalpy inversions, 4.5 Gyr Earth conservation, canonical path-independence, implicit skin solver
// edge cases, per-contact 2nd-law core coupling, Berger (1978) obliquity insolation, and step bounds.
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/SolveCoupledCoreMantleTransfer.hpp"
#include "secular-thermal/fn/SolveImplicitSurfaceSkin.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"

#include <algorithm>
#include <array>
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

void verifyEnthalpyInversionsAndInsolation(int& failureCount) {
    using namespace secularThermal;
    constexpr double columnMass = 7.86e9;
    bool mantleExact = true;
    for (const double temperature : {300.0, 1500.0, 1650.0, 1800.0, 1955.0, 2100.0, 2350.0, 3600.0}) {
        const double enthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(temperature, columnMass);
        const double recovered = invertMantleTemperatureFromEnthalpyKelvin(enthalpy, columnMass);
        if (std::abs(recovered - temperature) > 1.0e-9) {
            mantleExact = false;
        }
    }
    requireCondition(failureCount, mantleExact,
        "Secular mantle column enthalpy forward/inverse round-trip closes within 1e-9 K across solidus-liquidus");

    bool coreExact = true;
    for (const double temperature : {3000.0, 3880.0, 3950.0, 4050.0, 4179.0, 4180.0, 4600.0, 5200.0}) {
        const double enthalpy = computeCoreEnthalpyJoules(temperature);
        const double recovered = invertCoreTemperatureFromEnthalpyKelvin(enthalpy);
        if (std::abs(recovered - temperature) > 1.0e-9) {
            coreExact = false;
        }
    }
    requireCondition(failureCount, coreExact,
        "Secular iron-core enthalpy forward/inverse round-trip closes within 1e-9 K across inner-core nucleation");

    // Verify Berger (1978) annual-mean obliquity insolation normalization, north-south symmetry, and polar weight.
    const auto state = initializeSecularThermalPlanet({.subdivisionLevel = sphere::standardPlanetarySubdivisionLevel});
    const auto& grid = *state.grid;
    double weightedMean = 0.0;
    double polarMinimum = 1.0;
    double equatorialMaximum = 0.0;
    double northSum = 0.0;
    double northArea = 0.0;
    double southSum = 0.0;
    double southArea = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const double weight = state.cellInsolationWeightFactors[cellIndex];
        weightedMean += weight * area;
        polarMinimum = std::min(polarMinimum, weight);
        equatorialMaximum = std::max(equatorialMaximum, weight);
        if (grid.cellDirections[cellIndex].coordinateY > 1.0e-6) {
            northSum += weight * area;
            northArea += area;
        } else if (grid.cellDirections[cellIndex].coordinateY < -1.0e-6) {
            southSum += weight * area;
            southArea += area;
        }
    }
    weightedMean /= grid.totalSurfaceAreaSquareMeters;
    const double northMean = northSum / std::max(northArea, 1.0);
    const double southMean = southSum / std::max(southArea, 1.0);
    const double obliquityRadians = astronomy::makePostImpactOrbitConfiguration().axialObliquityRadians;
    const double analyticPolarWeight = std::sin(obliquityRadians) / std::numbers::pi;
    const bool insolationValid =
        std::abs(weightedMean - 0.25) < 1.0e-12 &&
        std::abs(northMean - southMean) < 1.0e-6 &&
        std::abs(polarMinimum - analyticPolarWeight) / analyticPolarWeight < 0.02 &&
        equatorialMaximum > 0.28 && equatorialMaximum < 0.34;
    requireCondition(failureCount, insolationValid,
        "Berger (1978) obliquity annual-mean insolation normalizes to exact 1/4 with symmetric hemispheres and physical polar flux");
}

void verifyImplicitSkinAndCoupledCoreEdgeCases(int& failureCount) {
    using namespace secularThermal;

    // 1. Short-step microsecond radiative skin accuracy: must cool and report genuine Stefan-Boltzmann flux.
    const auto shortStep = solveImplicitSurfaceSkinTemperatureKelvin(
        300.0, 1600.0, 0.0, 250.0, 1.0e6, 1.0e-6);
    const double physicalOutgoing = computeSurfaceOutgoingLongwaveFluxWattsPerSquareMeter(
        shortStep.surfaceTemperatureKelvin, 0.0);
    const double shortResidual =
        (surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin / 1.0e-6) * shortStep.surfaceTemperatureDeltaKelvin +
        shortStep.outgoingLongwaveFluxWattsPerSquareMeter -
        shortStep.geothermalHeatFluxWattsPerSquareMeter - 250.0;
    const bool shortStepExact = shortStep.converged &&
        shortStep.surfaceTemperatureDeltaKelvin < 0.0 &&
        shortStep.surfaceTemperatureKelvin < 300.0 &&
        std::abs(shortStep.outgoingLongwaveFluxWattsPerSquareMeter - physicalOutgoing) < 1.0e-11 &&
        shortStep.outgoingLongwaveFluxWattsPerSquareMeter > 420.0 &&
        std::abs(shortResidual) < 1.0e-9;
    requireCondition(failureCount, shortStepExact,
        "Implicit skin solver cools accurately at dt=1 us and reports genuine Stefan-Boltzmann outgoing flux");

    // 2. Analytic bare-silicate radiative equilibrium and invalid/extreme inputs.
    constexpr double solarFlux = 300.0;
    const double analyticEquilibrium = std::pow(
        solarFlux / (bareSilicateEmissivity * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth) +
        std::pow(minimumPhysicalTemperatureKelvin, 4.0),
        0.25
    );
    const auto equilibriumSolution = solveImplicitSurfaceSkinTemperatureKelvin(
        300.0, minimumPhysicalTemperatureKelvin, 0.0, solarFlux, 0.0, 1.0e18);
    const auto zeroStepRejected = solveImplicitSurfaceSkinTemperatureKelvin(300.0, 1600.0, 0.0, 250.0, 10.0, 0.0);
    const auto nanStepRejected = solveImplicitSurfaceSkinTemperatureKelvin(
        300.0, 1600.0, 0.0, 250.0, 10.0, std::numeric_limits<double>::quiet_NaN());
    const auto extremeCooling = solveImplicitSurfaceSkinTemperatureKelvin(4000.0, 0.0, 0.0, 0.0, 0.0, 1.0e12);
    const double extremeResidual =
        (surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin / 1.0e12) * extremeCooling.surfaceTemperatureDeltaKelvin +
        extremeCooling.outgoingLongwaveFluxWattsPerSquareMeter;
    const bool skinGuardsValid =
        equilibriumSolution.converged &&
        std::abs(equilibriumSolution.surfaceTemperatureKelvin - analyticEquilibrium) < 1.0e-8 &&
        !zeroStepRejected.converged && !nanStepRejected.converged &&
        extremeCooling.converged && std::abs(extremeResidual) < 1.0e-9;
    requireCondition(failureCount, skinGuardsValid,
        "Implicit skin solver hits analytic equilibrium, rejects invalid dt, and converges under extreme cooling");

    // 3. Per-contact 2nd-law coupled core-mantle transfer on asymmetric 2-column adversarial step.
    // Column 0 base = 900 * 1.62 = 1458 K (much cooler); Column 1 base = 1358 * 1.62 = 2199.96 K (just below 2200 K).
    // Over 1 Myr, Column 0 cools the core below 2199.96 K so Column 1 MUST receive zero heat rather than violate the 2nd law.
    constexpr double stepSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    constexpr double halfPlanetArea = 2.0 * std::numbers::pi * planetReferenceRadiusMeters * planetReferenceRadiusMeters;
    constexpr double columnMass = mantleTotalMassKilograms / (2.0 * halfPlanetArea);
    constexpr double initialCoreTemperature = 2200.0;
    const double initialCoreEnthalpy = computeCoreEnthalpyJoules(initialCoreTemperature);
    const std::array<double, 2> preEnthalpies{
        computeMantleColumnEnthalpyJoulesPerSquareMeter(900.0, columnMass),
        computeMantleColumnEnthalpyJoulesPerSquareMeter(1358.0, columnMass),
    };
    const std::array<double, 2> meltFractions{0.0, 0.0};
    const std::array<double, 2> cellAreas{halfPlanetArea, halfPlanetArea};
    std::array<double, 2> scratchTemperatures{};
    std::array<double, 2> coreFluxes{};
    const double extractedEnergy = solveCoupledCoreMantleTransferJoules(
        initialCoreTemperature, initialCoreEnthalpy,
        preEnthalpies, meltFractions, cellAreas,
        columnMass, computeCoreToSurfaceAreaRatio(2.0 * halfPlanetArea), stepSeconds,
        scratchTemperatures, coreFluxes
    );
    const double finalCoreTemperature = invertCoreTemperatureFromEnthalpyKelvin(initialCoreEnthalpy - extractedEnergy);
    double summedTransfer = 0.0;
    bool secondLawHeldPerContact = true;
    for (std::size_t cellIndex = 0U; cellIndex < 2U; ++cellIndex) {
        const double finalMantleTemperature = invertMantleTemperatureFromEnthalpyKelvin(
            preEnthalpies[cellIndex] + coreFluxes[cellIndex] * stepSeconds, columnMass);
        const double finalBaseTemperature = finalMantleTemperature * mantleAdiabaticBaseTemperatureRatio;
        summedTransfer += coreFluxes[cellIndex] * cellAreas[cellIndex] * stepSeconds;
        if (coreFluxes[cellIndex] > 0.0 && finalBaseTemperature >= finalCoreTemperature) {
            secondLawHeldPerContact = false;
        }
    }
    const bool coupledCoreValid = secondLawHeldPerContact &&
        coreFluxes[0] > 0.0 &&
        coreFluxes[1] == 0.0 &&
        std::abs(extractedEnergy - summedTransfer) <= 1.0e-12 * std::max(extractedEnergy, 1.0);
    requireCondition(failureCount, coupledCoreValid,
        "Implicit coupled core-mantle transfer strictly enforces per-contact 2nd law and exact energy conservation");
}

void verifyPathIndependenceStepBoundsAndRadiusScaling(int& failureCount) {
    using namespace secularThermal;
    constexpr double secondsPerYear = chronology::secondsPerJulianYear;
    const SecularThermalConfiguration coarseConfig{.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel};

    // 1. Path independence: direct 0->4000 yr vs split 0->2000->4000 yr vs cancelled mid-flight continuation.
    const auto directTarget = evaluateSecularThermalPlanetAtAge(coarseConfig, 4000.0 * secondsPerYear);

    auto canonicalSession = initializeSecularThermalPlanet(coarseConfig);
    SecularThermalPlanetState midSample{};
    SecularThermalPlanetState finalSample{};
    const bool splitOk =
        advanceSecularThermalCanonicalSteps(canonicalSession, 2000.0 * secondsPerYear) &&
        sampleSecularThermalPlanetAtTarget(canonicalSession, 2000.0 * secondsPerYear, midSample) &&
        advanceSecularThermalCanonicalSteps(canonicalSession, 4000.0 * secondsPerYear) &&
        sampleSecularThermalPlanetAtTarget(canonicalSession, 4000.0 * secondsPerYear, finalSample);

    auto cancelledSession = initializeSecularThermalPlanet(coarseConfig);
    std::stop_source stopSource;
    stopSource.request_stop();
    const bool stoppedImmediately = !advanceSecularThermalCanonicalSteps(
        cancelledSession, 4000.0 * secondsPerYear, stopSource.get_token());
    SecularThermalPlanetState resumedSample{};
    const bool resumedOk = stoppedImmediately &&
        advanceSecularThermalCanonicalSteps(cancelledSession, 4000.0 * secondsPerYear) &&
        sampleSecularThermalPlanetAtTarget(cancelledSession, 4000.0 * secondsPerYear, resumedSample);

    bool bitIdentical = splitOk && resumedOk &&
        finalSample.elapsedSeconds == directTarget.elapsedSeconds &&
        resumedSample.elapsedSeconds == directTarget.elapsedSeconds &&
        finalSample.core.coreMantleBoundaryTemperatureKelvin == directTarget.core.coreMantleBoundaryTemperatureKelvin &&
        resumedSample.core.coreMantleBoundaryTemperatureKelvin == directTarget.core.coreMantleBoundaryTemperatureKelvin;
    for (std::size_t cellIndex = 0U; bitIdentical && cellIndex < directTarget.cells.size(); ++cellIndex) {
        bitIdentical =
            finalSample.cells[cellIndex].surfaceTemperatureKelvin == directTarget.cells[cellIndex].surfaceTemperatureKelvin &&
            finalSample.cells[cellIndex].mantlePotentialTemperatureKelvin == directTarget.cells[cellIndex].mantlePotentialTemperatureKelvin &&
            resumedSample.cells[cellIndex].surfaceTemperatureKelvin == directTarget.cells[cellIndex].surfaceTemperatureKelvin &&
            resumedSample.cells[cellIndex].mantlePotentialTemperatureKelvin == directTarget.cells[cellIndex].mantlePotentialTemperatureKelvin;
    }
    requireCondition(failureCount, bitIdentical,
        "Canonical stepping makes direct jumps, intermediate stops, and cancelled/resumed runs bit-identical");

    // 2. Step-size cap, sub-nanosecond target completion, backward/NaN rejection, and radius-invariant core power.
    SecularThermalConfiguration fineStepConfig = coarseConfig;
    fineStepConfig.maximumSecularStepYears = 1.0;
    auto fineStepState = initializeSecularThermalPlanet(fineStepConfig);
    const bool fineStepOk = advanceSecularThermalPlanet(fineStepState, 5.0 * secondsPerYear);

    auto tinyStepState = initializeSecularThermalPlanet(coarseConfig);
    const bool tinyStepOk = advanceSecularThermalPlanet(tinyStepState, 5.0e-10) &&
        tinyStepState.elapsedSeconds == 5.0e-10 &&
        tinyStepState.completedSubstepCount == 1U;
    const bool backwardRejected = !advanceSecularThermalPlanet(tinyStepState, 0.0) &&
        !advanceSecularThermalPlanet(tinyStepState, std::numeric_limits<double>::quiet_NaN());

    SecularThermalConfiguration doubleRadiusConfig = coarseConfig;
    doubleRadiusConfig.planetRadiusMeters = 2.0 * planetReferenceRadiusMeters;
    auto normalRadiusState = initializeSecularThermalPlanet(coarseConfig);
    auto doubleRadiusState = initializeSecularThermalPlanet(doubleRadiusConfig);
    // Cool both states into solid mantle where core flux is active, then compare CMB total power at identical T_m/T_cmb.
    for (std::size_t cellIndex = 0U; cellIndex < normalRadiusState.cells.size(); ++cellIndex) {
        normalRadiusState.cells[cellIndex].mantlePotentialTemperatureKelvin = 1600.0;
        doubleRadiusState.cells[cellIndex].mantlePotentialTemperatureKelvin = 1600.0;
    }
    const double ratioNormal = computeCoreToSurfaceAreaRatio(normalRadiusState.grid->totalSurfaceAreaSquareMeters);
    const double ratioDouble = computeCoreToSurfaceAreaRatio(doubleRadiusState.grid->totalSurfaceAreaSquareMeters);
    const double powerNormal = computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
        4000.0, 1600.0, 0.0, ratioNormal) * normalRadiusState.grid->totalSurfaceAreaSquareMeters;
    const double powerDouble = computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
        4000.0, 1600.0, 0.0, ratioDouble) * doubleRadiusState.grid->totalSurfaceAreaSquareMeters;
    const bool boundsAndRadiusValid =
        fineStepOk && fineStepState.completedSubstepCount >= 5U &&
        tinyStepOk && backwardRejected &&
        std::abs(powerNormal - powerDouble) <= 1.0e-12 * std::max(powerNormal, 1.0);
    requireCondition(failureCount, boundsAndRadiusValid,
        "Step-size limits, 5e-10 s targets, invalid-target guards, and radius-invariant core power hold");
}

void verifyFullTimelineEvolutionAndConservation(int& failureCount) {
    using namespace secularThermal;
    constexpr double secondsPerYear = chronology::secondsPerJulianYear;
    constexpr double fullAgeSeconds = chronology::planetGenerationEnd.epochSeconds;

    SecularThermalConfiguration standardConfiguration{};
    standardConfiguration.subdivisionLevel = sphere::standardPlanetarySubdivisionLevel;

    const auto started = std::chrono::steady_clock::now();
    SecularThermalPlanetState canonicalState = initializeSecularThermalPlanet(standardConfiguration);
    const double initialRadiogenicTerawatts = canonicalState.radiogenicPowerWatts * 1.0e-12;
    const double initialSolarConstant = canonicalState.solarConstantWattsPerSquareMeter;

    SecularThermalPlanetState tenMillionYearState{};
    const bool reachedTenMillionYears =
        advanceSecularThermalCanonicalSteps(canonicalState, 10.0e6 * secondsPerYear) &&
        sampleSecularThermalPlanetAtTarget(canonicalState, 10.0e6 * secondsPerYear, tenMillionYearState);

    SecularThermalPlanetState state{};
    const bool reachedFullAge =
        advanceSecularThermalCanonicalSteps(canonicalState, fullAgeSeconds) &&
        sampleSecularThermalPlanetAtTarget(canonicalState, fullAgeSeconds, state);
    const double wallMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();

    std::printf(
        "[secular-thermal] L=4 (2562 cells) 0->4.5 Gyr in %.1f ms (%llu steps): "
        "lockup=%.2f Myr, T_m(10Myr)=%.1f K -> T_m(4.5Gyr)=%.1f K, "
        "q_geo=%.1f mW/m2 (%.1f TW), H=%.1f->%.1f TW, Q_cmb=%.1f TW, "
        "T_cmb=%.1f K, R_ic=%.1f km (onset=%.2f Gyr), S=%.1f->%.1f W/m2, drift=%.3e\n",
        wallMilliseconds,
        static_cast<unsigned long long>(state.completedSubstepCount),
        state.magmaOceanLockupAgeYears.value_or(-1.0) * 1.0e-6,
        tenMillionYearState.meanMantlePotentialTemperatureKelvin,
        state.meanMantlePotentialTemperatureKelvin,
        state.meanGeothermalHeatFluxWattsPerSquareMeter * 1.0e3,
        state.totalGeothermalPowerWatts * 1.0e-12,
        initialRadiogenicTerawatts,
        state.radiogenicPowerWatts * 1.0e-12,
        state.core.coreMantleBoundaryTotalPowerWatts * 1.0e-12,
        state.core.coreMantleBoundaryTemperatureKelvin,
        state.core.innerCoreRadiusMeters * 1.0e-3,
        state.innerCoreNucleationAgeYears.value_or(-1.0) * 1.0e-9,
        initialSolarConstant,
        state.solarConstantWattsPerSquareMeter,
        state.ledger.relativeEnergyBalanceResidual
    );

    const bool lockupPhysical = reachedTenMillionYears && state.isMagmaOceanLockedUp &&
        state.magmaOceanLockupAgeYears.has_value() &&
        *state.magmaOceanLockupAgeYears >= 0.2e6 && *state.magmaOceanLockupAgeYears <= 10.0e6 &&
        tenMillionYearState.meanMantleMeltFraction < magmaOceanRheologicalLockupMeltFraction;
    requireCondition(failureCount, lockupPhysical,
        "Magma ocean cools from 3600 K past rheological lockup (phi < 0.40) within 0.2-10 Myr");

    const bool modernMantlePhysical = reachedFullAge &&
        state.meanMantlePotentialTemperatureKelvin >= 1450.0 &&
        state.meanMantlePotentialTemperatureKelvin <= 1750.0 &&
        state.meanGeothermalHeatFluxWattsPerSquareMeter >= 0.060 &&
        state.meanGeothermalHeatFluxWattsPerSquareMeter <= 0.110 &&
        initialRadiogenicTerawatts > 95.0 && state.radiogenicPowerWatts * 1.0e-12 < 24.0 &&
        state.radiogenicPowerWatts * 1.0e-12 > 18.0 &&
        initialSolarConstant > 950.0 && initialSolarConstant < 1000.0 &&
        state.solarConstantWattsPerSquareMeter > 1340.0 && state.solarConstantWattsPerSquareMeter < 1380.0;
    requireCondition(failureCount, modernMantlePhysical,
        "4.5 Gyr secular mantle stays hot (1450-1750 K), geothermal flux 60-110 mW/m2, radiogenic 105->21 TW, Sun 972->1361 W/m2");

    const bool corePhysical =
        state.core.coreMantleBoundaryTemperatureKelvin >= 3600.0 &&
        state.core.coreMantleBoundaryTemperatureKelvin <= 4250.0 &&
        state.core.coreMantleBoundaryTotalPowerWatts * 1.0e-12 >= 5.0 &&
        state.core.coreMantleBoundaryTotalPowerWatts * 1.0e-12 <= 18.0 &&
        state.core.innerCoreRadiusMeters >= 500'000.0 &&
        state.core.innerCoreRadiusMeters <= 1'350'000.0;
    requireCondition(failureCount, corePhysical,
        "4.5 Gyr iron core cools to realistic CMB temperature (3600-4250 K), 5-18 TW CMB power, and nucleates inner core (500-1350 km)");

    requireCondition(failureCount,
        state.ledger.energyBalanceWithinTolerance &&
            std::abs(state.ledger.relativeEnergyBalanceResidual) < 1.0e-11,
        "4.5 Gyr L=4 (2,562-cell) coupled core-mantle-skin energy ledger closes to < 1e-11");

    // Causal ablations & step-refinement convergence.
    const SecularThermalConfiguration baselineCoarseConfiguration{.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel};
    SecularThermalConfiguration noRadiogenicConfiguration = baselineCoarseConfiguration;
    noRadiogenicConfiguration.enableRadiogenicHeating = false;
    SecularThermalConfiguration noCoreConfiguration = baselineCoarseConfiguration;
    noCoreConfiguration.enableCoreHeatFlux = false;
    SecularThermalConfiguration refinedStepConfiguration = baselineCoarseConfiguration;
    refinedStepConfiguration.maximumSecularStepYears = 1.0e6;

    const auto baselineCoarse = evaluateSecularThermalPlanetAtAge(baselineCoarseConfiguration, fullAgeSeconds);
    const auto noRadiogenic = evaluateSecularThermalPlanetAtAge(noRadiogenicConfiguration, fullAgeSeconds);
    const auto noCore = evaluateSecularThermalPlanetAtAge(noCoreConfiguration, fullAgeSeconds);
    const auto refinedStep = evaluateSecularThermalPlanetAtAge(refinedStepConfiguration, fullAgeSeconds);
    const auto repeatedBaseline = evaluateSecularThermalPlanetAtAge(baselineCoarseConfiguration, fullAgeSeconds);

    const bool ablationsCausal =
        baselineCoarse.meanMantlePotentialTemperatureKelvin - noRadiogenic.meanMantlePotentialTemperatureKelvin > 100.0 &&
        noRadiogenic.ledger.cumulativeRadiogenicEnergyJoules == 0.0 &&
        noRadiogenic.ledger.energyBalanceWithinTolerance &&
        noCore.ledger.cumulativeCoreToMantleEnergyJoules == 0.0 &&
        noCore.core.coreMantleBoundaryTemperatureKelvin == initialCoreMantleBoundaryTemperatureKelvin &&
        noCore.core.innerCoreRadiusMeters == 0.0 &&
        noCore.ledger.energyBalanceWithinTolerance;
    requireCondition(failureCount, ablationsCausal,
        "Radiogenic and core heat-flux ablations produce causal cooling shifts while preserving exact energy conservation");

    const bool convergedAndDeterministic =
        std::abs(baselineCoarse.meanMantlePotentialTemperatureKelvin - refinedStep.meanMantlePotentialTemperatureKelvin) < 2.0 &&
        std::abs(baselineCoarse.core.coreMantleBoundaryTemperatureKelvin - refinedStep.core.coreMantleBoundaryTemperatureKelvin) < 2.0 &&
        baselineCoarse.meanMantlePotentialTemperatureKelvin == repeatedBaseline.meanMantlePotentialTemperatureKelvin &&
        baselineCoarse.ledger.energyBalanceResidualJoules == repeatedBaseline.ledger.energyBalanceResidualJoules;
    requireCondition(failureCount, convergedAndDeterministic,
        "Secular thermal integration is bit-deterministic and converges (< 2 K) under 5x step refinement");

    // Verify 10,242-cell (L=5) conservation and timing.
    SecularThermalConfiguration highDetailConfiguration = standardConfiguration;
    highDetailConfiguration.subdivisionLevel = sphere::highDetailPlanetarySubdivisionLevel;
    const auto highDetailStart = std::chrono::steady_clock::now();
    const auto highDetailState = evaluateSecularThermalPlanetAtAge(highDetailConfiguration, fullAgeSeconds);
    const double highDetailWallMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - highDetailStart).count();
    const bool highDetailValid =
        highDetailState.cells.size() == 10242U &&
        highDetailState.ledger.energyBalanceWithinTolerance &&
        std::abs(highDetailState.ledger.relativeEnergyBalanceResidual) < 1.0e-11 &&
        std::abs(highDetailState.meanMantlePotentialTemperatureKelvin - state.meanMantlePotentialTemperatureKelvin) < 1.0;
    std::printf("[secular-thermal] L=5 (10242 cells) 0->4.5 Gyr in %.1f ms, T_m=%.1f K, drift=%.3e (%s)\n",
        highDetailWallMilliseconds,
        highDetailState.meanMantlePotentialTemperatureKelvin,
        highDetailState.ledger.relativeEnergyBalanceResidual,
        highDetailValid ? "PASS" : "FAIL");
    if (!highDetailValid) ++failureCount;
}

} // namespace

int runSecularThermalPlanetTests() {
    int failureCount = 0;
    verifyEnthalpyInversionsAndInsolation(failureCount);
    verifyImplicitSkinAndCoupledCoreEdgeCases(failureCount);
    verifyPathIndependenceStepBoundsAndRadiusScaling(failureCount);
    verifyFullTimelineEvolutionAndConservation(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
