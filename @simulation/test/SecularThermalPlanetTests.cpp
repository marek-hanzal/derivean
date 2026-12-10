// 798 lines. Cohesive CPU physics verification suite for Krok 1.1-1.2 secular thermal and spherical mantle convection:
// enthalpy inversions, 4.5 Gyr Earth conservation, canonical path-independence, implicit skin solver
// edge cases, per-contact 2nd-law core coupling, Berger (1978) obliquity insolation, and step bounds.
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleConvectiveTransport.hpp"
#include "secular-thermal/fn/ApplyMantleLateralDiffusion.hpp"
#include "secular-thermal/fn/ApplyMantleVerticalMixing.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/SolveBrinkmanConvectionPotential.hpp"
#include "secular-thermal/fn/SolveCoupledCoreMantleTransfer.hpp"
#include "secular-thermal/fn/SolveImplicitSurfaceSkin.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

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
            finalSample.cells[cellIndex].lowerMantlePotentialTemperatureKelvin == directTarget.cells[cellIndex].lowerMantlePotentialTemperatureKelvin &&
            finalSample.cells[cellIndex].mantleConvectionPotentialPascals == directTarget.cells[cellIndex].mantleConvectionPotentialPascals &&
            finalSample.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond == directTarget.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond &&
            resumedSample.cells[cellIndex].surfaceTemperatureKelvin == directTarget.cells[cellIndex].surfaceTemperatureKelvin &&
            resumedSample.cells[cellIndex].mantlePotentialTemperatureKelvin == directTarget.cells[cellIndex].mantlePotentialTemperatureKelvin &&
            resumedSample.cells[cellIndex].lowerMantlePotentialTemperatureKelvin == directTarget.cells[cellIndex].lowerMantlePotentialTemperatureKelvin &&
            resumedSample.cells[cellIndex].mantleConvectionPotentialPascals == directTarget.cells[cellIndex].mantleConvectionPotentialPascals &&
            resumedSample.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond == directTarget.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond;
    }
    requireCondition(failureCount, bitIdentical,
        "Canonical stepping makes direct jumps, intermediate stops, and cancelled/resumed runs bit-identical");

    // 1b. Convective-era canonical path independence across multiple intermediate stops (where RMS speed limits steps).
    const double convectiveHorizonSeconds = 500.0e6 * secondsPerYear;
    const auto directConvective = evaluateSecularThermalPlanetAtAge(coarseConfig, convectiveHorizonSeconds);
    auto splitConvectiveSession = initializeSecularThermalPlanet(coarseConfig);
    SecularThermalPlanetState convectiveSample{};
    const bool convectiveSplitSucceeded =
        advanceSecularThermalCanonicalSteps(splitConvectiveSession, 100.0e6 * secondsPerYear) &&
        sampleSecularThermalPlanetAtTarget(splitConvectiveSession, 100.0e6 * secondsPerYear, convectiveSample) &&
        advanceSecularThermalCanonicalSteps(splitConvectiveSession, 275.0e6 * secondsPerYear) &&
        sampleSecularThermalPlanetAtTarget(splitConvectiveSession, 275.0e6 * secondsPerYear, convectiveSample) &&
        advanceSecularThermalCanonicalSteps(splitConvectiveSession, convectiveHorizonSeconds) &&
        sampleSecularThermalPlanetAtTarget(splitConvectiveSession, convectiveHorizonSeconds, convectiveSample);
    bool convectiveBitIdentical = convectiveSplitSucceeded &&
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
            convectiveSample.cells[cellIndex].mantleConvectionPotentialPascals ==
                directConvective.cells[cellIndex].mantleConvectionPotentialPascals &&
            convectiveSample.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond ==
                directConvective.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond;
    }
    requireCondition(failureCount, convectiveBitIdentical,
        "Convective-era canonical stepping (0->500 Myr) stays bit-identical across intermediate stops and summaries");

    // 1c. Invalid planet radius <= minimumSupportedPlanetRadiusMeters (core + upper mantle = 4,150 km) rejected cleanly.
    bool invalidRadiiRejected = true;
    for (const double invalidRadiusMeters : {3'000'000.0, 3'500'000.0, minimumSupportedPlanetRadiusMeters}) {
        SecularThermalConfiguration invalidRadiusConfiguration = coarseConfig;
        invalidRadiusConfiguration.planetRadiusMeters = invalidRadiusMeters;
        auto invalidRadiusState = initializeSecularThermalPlanet(invalidRadiusConfiguration);
        if (!invalidRadiusState.cells.empty() ||
            advanceSecularThermalPlanet(invalidRadiusState, 1000.0 * secondsPerYear)) {
            invalidRadiiRejected = false;
        }
    }
    requireCondition(failureCount, invalidRadiiRejected,
        "Unsupported planet radii (3000 km, 3500 km, 4150 km <= core + upper mantle) are cleanly rejected");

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

    const double metersPerSecondToCentimetersPerYear = 100.0 * chronology::secondsPerJulianYear;
    std::printf(
        "[secular-thermal] L=4 (2562 cells) 0->4.5 Gyr in %.1f ms (%llu steps): "
        "lockup=%.2f Myr, T_u(10Myr)=%.1f K -> T_u(4.5Gyr)=%.1f K (T_l=%.1f K, dT=%.1f K), "
        "q_geo=%.1f mW/m2 (%.1f TW), H=%.1f->%.1f TW, Q_cmb=%.1f TW, "
        "T_cmb=%.1f K, R_ic=%.1f km (onset=%.2f Gyr), S=%.1f->%.1f W/m2, drift=%.3e\n"
        "[secular-convection] L=4 @4.5Gyr: u_rms=%.2f cm/yr, u_max=%.2f cm/yr, "
        "w_up=%.2f cm/yr, w_down=%.2f cm/yr, plumes=%u, upwelling=%.1f%%\n",
        wallMilliseconds,
        static_cast<unsigned long long>(state.completedSubstepCount),
        state.magmaOceanLockupAgeYears.value_or(-1.0) * 1.0e-6,
        tenMillionYearState.meanMantlePotentialTemperatureKelvin,
        state.meanMantlePotentialTemperatureKelvin,
        state.meanLowerMantlePotentialTemperatureKelvin,
        state.mantlePotentialTemperatureContrastKelvin,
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
        state.ledger.relativeEnergyBalanceResidual,
        state.rootMeanSquareMantleSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear,
        state.maximumMantleSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear,
        state.maximumMantleUpwellingVelocityMetersPerSecond * metersPerSecondToCentimetersPerYear,
        state.maximumMantleDownwellingVelocityMetersPerSecond * metersPerSecondToCentimetersPerYear,
        state.activePlumeCount,
        state.upwellingAreaFraction * 100.0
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

    // Verify Krok 1.2 spherical mantle convection invariants: Boussinesq continuity, thermal-upwelling correlation,
    // realistic speeds, focused plumes, and genuine deep-time convective evolution beyond Year-0 / 10 Myr.
    double upwellingAreaIntegral = 0.0;
    double upwellingAbsoluteAreaIntegral = 0.0;
    double thermalUpwellingCorrelation = 0.0;
    double anomalyShiftNorm = 0.0;
    const auto& standardSubdivisionGrid = *state.grid;
    for (std::size_t cellIndex = 0U; cellIndex < state.cells.size(); ++cellIndex) {
        const double area = standardSubdivisionGrid.cellAreasSquareMeters[cellIndex];
        const auto& cell = state.cells[cellIndex];
        const auto& earlyCell = tenMillionYearState.cells[cellIndex];
        const double temperatureAnomaly =
            cell.mantlePotentialTemperatureKelvin - state.meanMantlePotentialTemperatureKelvin;
        const double earlyAnomaly =
            earlyCell.mantlePotentialTemperatureKelvin - tenMillionYearState.meanMantlePotentialTemperatureKelvin;
        upwellingAreaIntegral += cell.mantleUpwellingVelocityMetersPerSecond * area;
        upwellingAbsoluteAreaIntegral += std::abs(cell.mantleUpwellingVelocityMetersPerSecond) * area;
        thermalUpwellingCorrelation += temperatureAnomaly * cell.mantleUpwellingVelocityMetersPerSecond * area;
        anomalyShiftNorm += std::abs(temperatureAnomaly - earlyAnomaly) * area;
    }
    const double relativeContinuityError =
        upwellingAbsoluteAreaIntegral > 0.0 ? std::abs(upwellingAreaIntegral) / upwellingAbsoluteAreaIntegral : 1.0;
    const double meanAnomalyEvolutionKelvin =
        anomalyShiftNorm / standardSubdivisionGrid.totalSurfaceAreaSquareMeters;
    const double rootMeanSquareCentimetersPerYear =
        state.rootMeanSquareMantleSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear;
    const bool convectionPhysical =
        relativeContinuityError < 1.0e-12 &&
        thermalUpwellingCorrelation > 0.0 &&
        rootMeanSquareCentimetersPerYear >= 0.5 && rootMeanSquareCentimetersPerYear <= 15.0 &&
        state.mantlePotentialTemperatureContrastKelvin >= 80.0 &&
        state.mantlePotentialTemperatureContrastKelvin <= 450.0 &&
        state.activePlumeCount >= 4U &&
        state.upwellingAreaFraction >= 0.15 && state.upwellingAreaFraction <= 0.65 &&
        meanAnomalyEvolutionKelvin >= 20.0;
    requireCondition(failureCount, convectionPhysical,
        "4.5 Gyr spherical mantle convection conserves global divergence (< 1e-12), forms discrete warm plumes, and evolves dynamically");

    // Verify Arrhenius viscosity, isothermal resting equilibrium, and zero-gravity / disabled-convection ablations.
    const double viscosityHot = computeMantleDynamicViscosityPascalSeconds(1750.0);
    const double viscosityReference = computeMantleDynamicViscosityPascalSeconds(solidMantleReferencePotentialTemperatureKelvin);
    const double viscosityCold = computeMantleDynamicViscosityPascalSeconds(1450.0);
    const bool viscosityLawValid =
        std::abs(viscosityReference - mantleReferenceDynamicViscosityPascalSeconds) <= 1.0e-9 * viscosityReference &&
        viscosityHot < viscosityReference && viscosityReference < viscosityCold &&
        (viscosityCold / viscosityHot) > 10.0;

    auto isothermalState = initializeSecularThermalPlanet({.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel});
    for (auto& cell : isothermalState.cells) {
        cell.mantlePotentialTemperatureKelvin = 1600.0;
        cell.lowerMantlePotentialTemperatureKelvin = 1600.0;
    }
    MantleConvectionWorkspace equilibriumWorkspace{};
    solveMantleConvectionVelocityField(isothermalState, equilibriumWorkspace);
    const bool isothermalResting =
        isothermalState.rootMeanSquareMantleSpeedMetersPerSecond == 0.0 &&
        isothermalState.maximumMantleSpeedMetersPerSecond == 0.0 &&
        isothermalState.activePlumeCount == 0U;

    SecularThermalConfiguration zeroGravityConfiguration{.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel};
    zeroGravityConfiguration.surfaceGravityMetersPerSecondSquared = 0.0;
    const auto zeroGravityState = evaluateSecularThermalPlanetAtAge(zeroGravityConfiguration, fullAgeSeconds);
    SecularThermalConfiguration disabledConvectionConfiguration{
        .subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel};
    disabledConvectionConfiguration.enableMantleConvection = false;
    const auto disabledConvectionState =
        evaluateSecularThermalPlanetAtAge(disabledConvectionConfiguration, fullAgeSeconds);
    const bool zeroGravityAndDisabledValid =
        zeroGravityState.rootMeanSquareMantleSpeedMetersPerSecond == 0.0 &&
        zeroGravityState.maximumMantleUpwellingVelocityMetersPerSecond == 0.0 &&
        zeroGravityState.activePlumeCount == 0U &&
        zeroGravityState.ledger.energyBalanceWithinTolerance &&
        disabledConvectionState.rootMeanSquareMantleSpeedMetersPerSecond == 0.0 &&
        disabledConvectionState.activePlumeCount == 0U &&
        disabledConvectionState.ledger.energyBalanceWithinTolerance;
    requireCondition(failureCount, viscosityLawValid && isothermalResting && zeroGravityAndDisabledValid,
        "Arrhenius viscosity contrast, isothermal resting equilibrium, and zero-gravity/disabled-convection ablations hold");

    // Causal ablations & step-refinement convergence.
    const SecularThermalConfiguration baselineCoarseConfiguration{.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel};
    SecularThermalConfiguration noRadiogenicConfiguration = baselineCoarseConfiguration;
    noRadiogenicConfiguration.enableRadiogenicHeating = false;
    SecularThermalConfiguration noCoreConfiguration = baselineCoarseConfiguration;
    noCoreConfiguration.enableCoreHeatFlux = false;
    SecularThermalConfiguration refinedStepConfiguration = baselineCoarseConfiguration;
    refinedStepConfiguration.maximumSecularStepYears = 1.0e6;
    SecularThermalConfiguration nonConvectiveCoarse = baselineCoarseConfiguration;
    nonConvectiveCoarse.enableMantleConvection = false;
    SecularThermalConfiguration nonConvectiveRefined = nonConvectiveCoarse;
    nonConvectiveRefined.maximumSecularStepYears = 1.0e6;

    const auto baselineCoarse = evaluateSecularThermalPlanetAtAge(baselineCoarseConfiguration, fullAgeSeconds);
    const auto noRadiogenic = evaluateSecularThermalPlanetAtAge(noRadiogenicConfiguration, fullAgeSeconds);
    const auto noCore = evaluateSecularThermalPlanetAtAge(noCoreConfiguration, fullAgeSeconds);
    const auto refinedStep = evaluateSecularThermalPlanetAtAge(refinedStepConfiguration, fullAgeSeconds);
    const auto repeatedBaseline = evaluateSecularThermalPlanetAtAge(baselineCoarseConfiguration, fullAgeSeconds);
    const auto nonConvectiveFiveMillionYear = evaluateSecularThermalPlanetAtAge(nonConvectiveCoarse, fullAgeSeconds);
    const auto nonConvectiveOneMillionYear = evaluateSecularThermalPlanetAtAge(nonConvectiveRefined, fullAgeSeconds);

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

    const auto computeBulkMantleTemperature = [](const SecularThermalPlanetState& planet) {
        return upperMantleMassFraction * planet.meanMantlePotentialTemperatureKelvin +
            lowerMantleMassFraction * planet.meanLowerMantlePotentialTemperatureKelvin;
    };
    const double convectiveBulkDifferenceKelvin =
        std::abs(computeBulkMantleTemperature(baselineCoarse) - computeBulkMantleTemperature(refinedStep));
    const double convectiveCoreDifferenceKelvin =
        std::abs(baselineCoarse.core.coreMantleBoundaryTemperatureKelvin - refinedStep.core.coreMantleBoundaryTemperatureKelvin);
    const double nonConvectiveDifferenceKelvin = std::abs(
        nonConvectiveFiveMillionYear.meanMantlePotentialTemperatureKelvin -
        nonConvectiveOneMillionYear.meanMantlePotentialTemperatureKelvin
    );
    const double nonConvectiveCoreDifferenceKelvin = std::abs(
        nonConvectiveFiveMillionYear.core.coreMantleBoundaryTemperatureKelvin -
        nonConvectiveOneMillionYear.core.coreMantleBoundaryTemperatureKelvin
    );
    const double convectiveUpperDifferenceKelvin =
        std::abs(baselineCoarse.meanMantlePotentialTemperatureKelvin - refinedStep.meanMantlePotentialTemperatureKelvin);
    const bool convergedAndDeterministic =
        nonConvectiveDifferenceKelvin < 1.5 &&
        nonConvectiveCoreDifferenceKelvin < 1.5 &&
        convectiveBulkDifferenceKelvin < 6.0 &&
        convectiveCoreDifferenceKelvin < 3.0 &&
        convectiveUpperDifferenceKelvin < 8.0 &&
        baselineCoarse.meanMantlePotentialTemperatureKelvin == repeatedBaseline.meanMantlePotentialTemperatureKelvin &&
        baselineCoarse.meanLowerMantlePotentialTemperatureKelvin == repeatedBaseline.meanLowerMantlePotentialTemperatureKelvin &&
        baselineCoarse.activePlumeCount == repeatedBaseline.activePlumeCount &&
        baselineCoarse.ledger.energyBalanceResidualJoules == repeatedBaseline.ledger.energyBalanceResidualJoules;
    std::printf(
        "[secular-convergence] 1D dT=%.3f K (dT_cmb=%.3f K), convective bulk dT=%.3f K (dT_u=%.3f K, dT_cmb=%.3f K)\n",
        nonConvectiveDifferenceKelvin,
        nonConvectiveCoreDifferenceKelvin,
        convectiveBulkDifferenceKelvin,
        convectiveUpperDifferenceKelvin,
        convectiveCoreDifferenceKelvin
    );
    requireCondition(failureCount, convergedAndDeterministic,
        "Secular thermal integration is bit-deterministic and converges (< 1.5 K 1D, < 6 K bulk convective) under 5x step refinement");

    // Verify 10,242-cell (L=5) conservation and timing.
    SecularThermalConfiguration highDetailConfiguration = standardConfiguration;
    highDetailConfiguration.subdivisionLevel = sphere::highDetailPlanetarySubdivisionLevel;
    const auto highDetailStart = std::chrono::steady_clock::now();
    const auto highDetailState = evaluateSecularThermalPlanetAtAge(highDetailConfiguration, fullAgeSeconds);
    const double highDetailWallMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - highDetailStart).count();
    const double highDetailBulkDifferenceKelvin =
        std::abs(computeBulkMantleTemperature(highDetailState) - computeBulkMantleTemperature(state));
    const bool highDetailValid =
        highDetailState.cells.size() == 10242U &&
        highDetailState.ledger.energyBalanceWithinTolerance &&
        std::abs(highDetailState.ledger.relativeEnergyBalanceResidual) < 1.0e-11 &&
        highDetailBulkDifferenceKelvin < 3.0 &&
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

void verifyConvectionDiffusionMonotonicityMushAndGuards(int& failureCount) {
    using namespace secularThermal;
    const auto grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::standardPlanetarySubdivisionLevel, planetReferenceRadiusMeters);
    MantleConvectionWorkspace workspace{};
    prepareMantleConvectionWorkspace(*grid, workspace);

    // 1. Implicit lateral diffusion strict discrete maximum principle, conservation, and true PDE profile at Fo = 8 & 1e12.
    bool diffusionMonotoneAndAccurate = true;
    for (const double targetFourier : {8.0, 1.0e12}) {
        std::vector<double> upperSpike(grid->totalCellCount, 0.0);
        std::vector<double> lowerSpike(grid->totalCellCount, 0.0);
        upperSpike[0U] = 1.0;
        lowerSpike[0U] = 1.0;
        const double initialIntegral = grid->cellAreasSquareMeters[0U];
        const double lengthSquared = targetFourier / workspace.maximumDiffusionGeometryFactorPerSquareMeter;
        const bool diffusionSucceeded = applyConservativeMantleLateralDiffusion(
            *grid, lengthSquared, upperSpike, lowerSpike, workspace);
        double finalUpperIntegral = 0.0;
        double minimumValue = upperSpike[0U];
        double maximumValue = upperSpike[0U];
        double nonSourceEnergy = 0.0;
        std::size_t nonzeroCellCount = 0U;
        for (std::size_t cellIndex = 0U; cellIndex < grid->totalCellCount; ++cellIndex) {
            const double cellEnergy = upperSpike[cellIndex] * grid->cellAreasSquareMeters[cellIndex];
            finalUpperIntegral += cellEnergy;
            if (cellIndex > 0U) {
                nonSourceEnergy += cellEnergy;
            }
            if (upperSpike[cellIndex] > 1.0e-12) {
                ++nonzeroCellCount;
            }
            minimumValue = std::min(minimumValue, upperSpike[cellIndex]);
            maximumValue = std::max(maximumValue, upperSpike[cellIndex]);
        }
        bool spatialProfileAccurate = true;
        if (targetFourier == 8.0) {
            // Verify exact discrete backward-Euler PDE residual ||(A - L^2 * Laplacian) H_new - A H_old||_2 / ||A H_old||_2.
            std::vector<double> operatorResult(grid->totalCellCount, 0.0);
            for (std::size_t cellIndex = 0U; cellIndex < grid->totalCellCount; ++cellIndex) {
                operatorResult[cellIndex] = grid->cellAreasSquareMeters[cellIndex] * upperSpike[cellIndex];
            }
            for (const auto& edge : workspace.compactEdges) {
                const double flux = lengthSquared * edge.edgeGeometryRatio *
                    (upperSpike[edge.firstCellIndex] - upperSpike[edge.secondCellIndex]);
                operatorResult[edge.firstCellIndex] += flux;
                operatorResult[edge.secondCellIndex] -= flux;
            }
            double residualSquaredSum = 0.0;
            for (std::size_t cellIndex = 0U; cellIndex < grid->totalCellCount; ++cellIndex) {
                const double rightHandSideValue = cellIndex == 0U ? initialIntegral : 0.0;
                const double difference = operatorResult[cellIndex] - rightHandSideValue;
                residualSquaredSum += difference * difference;
            }
            const double relativePdeResidual = std::sqrt(residualSquaredSum) / initialIntegral;
            spatialProfileAccurate = relativePdeResidual < 1.0e-10 &&
                nonSourceEnergy > 0.80 * initialIntegral &&
                nonzeroCellCount > 100U;
        }
        if (!diffusionSucceeded || !spatialProfileAccurate || minimumValue < 0.0 || maximumValue > 1.0 ||
            std::abs(finalUpperIntegral - initialIntegral) > 1.0e-13 * initialIntegral) {
            diffusionMonotoneAndAccurate = false;
        }
    }
    requireCondition(failureCount, diffusionMonotoneAndAccurate,
        "Implicit lateral diffusion obeys strict maximum principle [0, 1], conservation, and exact backward-Euler profile at Fo=8 and Fo=1e12");

    // 2. Vertical mixing exact implicit backward Euler across solidus/liquidus (1800 K -> 2440 K) + g=0 molten ablation.
    const double mantleColumnMass = mantleTotalMassKilograms / grid->totalSurfaceAreaSquareMeters;
    const double upperMass = upperMantleMassFraction * mantleColumnMass;
    const double lowerMass = lowerMantleMassFraction * mantleColumnMass;
    constexpr double verticalStepSeconds = 1.0e11;
    std::array<double, 1> upperEnthalpy{computeMantleColumnEnthalpyJoulesPerSquareMeter(1800.0, upperMass)};
    std::array<double, 1> lowerEnthalpy{computeMantleColumnEnthalpyJoulesPerSquareMeter(2440.0, lowerMass)};
    std::array<double, 1> upperTemperature{1800.0};
    std::array<double, 1> lowerTemperature{2440.0};
    const std::array<double, 1> startViscosity{computeMantleDynamicViscosityPascalSeconds(1800.0)};
    const double initialTotalEnthalpy = upperEnthalpy[0U] + lowerEnthalpy[0U];

    SecularThermalConfiguration mushConfiguration{};
    const bool mushMixingSucceeded = applyConservativeMantleVerticalMixing(
        1U, mushConfiguration, verticalStepSeconds, upperMass, lowerMass, startViscosity,
        upperEnthalpy, lowerEnthalpy, upperTemperature, lowerTemperature);
    const double transferredEnthalpy =
        upperEnthalpy[0U] - computeMantleColumnEnthalpyJoulesPerSquareMeter(1800.0, upperMass);
    const double finalTotalEnthalpy = upperEnthalpy[0U] + lowerEnthalpy[0U];

    // Recompute exact initial conductance to verify exact backward-Euler equation residual q = K * dt * (T_l' - T_u').
    constexpr double conductiveConductance = mantleThermalConductivityWattsPerMeterKelvin / (0.5 * mantleTotalThicknessMeters);
    constexpr double upperInterfaceConductance = mantleThermalConductivityWattsPerMeterKelvin / upperMantleThicknessMeters;
    const double initialRayleigh =
        (upperMantleReferenceDensityKilogramsPerCubicMeter * mantleThermalExpansivityPerKelvin *
         upperMantleThicknessMeters * upperMantleThicknessMeters * upperMantleThicknessMeters /
         mantleMolecularThermalDiffusivitySquareMetersPerSecond) *
        (mushConfiguration.surfaceGravityMetersPerSecondSquared / startViscosity[0U]) * (2440.0 - 1800.0);
    const double supercriticalExcess = (initialRayleigh - criticalRayleighBenardNumber) / criticalRayleighBenardNumber;
    const double excessCubeRoot = std::cbrt(supercriticalExcess);
    const double initialMeanMelt = 0.5 * (computeMantleMeltFraction(1800.0) + computeMantleMeltFraction(2440.0));
    const double normalizedMelt = std::clamp(
        (initialMeanMelt - magmaOceanCouplingLowerMeltFraction) /
            (magmaOceanCouplingUpperMeltFraction - magmaOceanCouplingLowerMeltFraction),
        0.0,
        1.0
    );
    const double magmaSmoothstep = normalizedMelt * normalizedMelt * (3.0 - 2.0 * normalizedMelt);
    const double expectedConductance = conductiveConductance +
        upperInterfaceConductance * subgridVerticalNusseltPrefactor *
            (supercriticalExcess / (1.0 + excessCubeRoot * excessCubeRoot)) +
        magmaSmoothstep * magmaOceanVerticalMixingCoefficientWattsPerSquareMeterKelvin;
    const double backwardEulerResidual = std::abs(
        transferredEnthalpy - expectedConductance * verticalStepSeconds * (lowerTemperature[0U] - upperTemperature[0U])
    );
    const bool mushExactBackwardEuler = mushMixingSucceeded &&
        upperTemperature[0U] > 1800.0 && upperTemperature[0U] < lowerTemperature[0U] &&
        lowerTemperature[0U] < 2440.0 &&
        transferredEnthalpy > 0.0 &&
        backwardEulerResidual <= 1.0e-10 * transferredEnthalpy &&
        std::abs(finalTotalEnthalpy - initialTotalEnthalpy) <= 1.0e-13 * initialTotalEnthalpy;

    // Molten column with g = 0 must disable turbulent magma mixing and match pure Fourier conduction exactly.
    constexpr double conductionStepSeconds = 1.0e15;
    std::array<double, 1> zeroGravityUpperEnthalpy{computeMantleColumnEnthalpyJoulesPerSquareMeter(2600.0, upperMass)};
    std::array<double, 1> zeroGravityLowerEnthalpy{computeMantleColumnEnthalpyJoulesPerSquareMeter(3000.0, lowerMass)};
    std::array<double, 1> zeroGravityUpperTemperature{2600.0};
    std::array<double, 1> zeroGravityLowerTemperature{3000.0};
    SecularThermalConfiguration zeroGravityMoltenConfiguration{};
    zeroGravityMoltenConfiguration.surfaceGravityMetersPerSecondSquared = 0.0;
    const bool zeroGravityMoltenSucceeded = applyConservativeMantleVerticalMixing(
        1U, zeroGravityMoltenConfiguration, conductionStepSeconds, upperMass, lowerMass, startViscosity,
        zeroGravityUpperEnthalpy, zeroGravityLowerEnthalpy, zeroGravityUpperTemperature, zeroGravityLowerTemperature);
    const double expectedFourierTransfer = conductiveConductance * conductionStepSeconds *
        (zeroGravityLowerTemperature[0U] - zeroGravityUpperTemperature[0U]);
    const double actualZeroGravityTransfer = zeroGravityUpperEnthalpy[0U] -
        computeMantleColumnEnthalpyJoulesPerSquareMeter(2600.0, upperMass);
    const bool zeroGravityPureFourier = zeroGravityMoltenSucceeded &&
        std::abs(actualZeroGravityTransfer - expectedFourierTransfer) <= 1.0e-9 * std::max(expectedFourierTransfer, 1.0);

    // Equal-mass columns (50/50) must derive equilibrium from the passed masses and never reverse 2nd-law heat flow.
    const double equalLayerMass = 0.5 * mantleColumnMass;
    std::array<double, 1> equalUpperEnthalpy{computeMantleColumnEnthalpyJoulesPerSquareMeter(1700.0, equalLayerMass)};
    std::array<double, 1> equalLowerEnthalpy{computeMantleColumnEnthalpyJoulesPerSquareMeter(1800.0, equalLayerMass)};
    std::array<double, 1> equalUpperTemperature{1700.0};
    std::array<double, 1> equalLowerTemperature{1800.0};
    SecularThermalConfiguration pureConductionConfiguration{};
    pureConductionConfiguration.enableMantleConvection = false;
    const bool equalMassSucceeded = applyConservativeMantleVerticalMixing(
        1U, pureConductionConfiguration, conductionStepSeconds, equalLayerMass, equalLayerMass, startViscosity,
        equalUpperEnthalpy, equalLowerEnthalpy, equalUpperTemperature, equalLowerTemperature);
    const double equalMassTransfer = equalUpperEnthalpy[0U] -
        computeMantleColumnEnthalpyJoulesPerSquareMeter(1700.0, equalLayerMass);
    const double equalMassExpectedTransfer = conductiveConductance * conductionStepSeconds *
        (equalLowerTemperature[0U] - equalUpperTemperature[0U]);
    const bool equalMassSecondLawValid = equalMassSucceeded &&
        equalUpperTemperature[0U] > 1700.0 && equalUpperTemperature[0U] < equalLowerTemperature[0U] &&
        equalLowerTemperature[0U] < 1800.0 &&
        std::abs(equalMassTransfer - equalMassExpectedTransfer) <= 1.0e-9 * std::max(equalMassExpectedTransfer, 1.0);
    requireCondition(failureCount, mushExactBackwardEuler && zeroGravityPureFourier && equalMassSecondLawValid,
        "Vertical mixing solves exact backward Euler across solidus-liquidus, obeys 2nd law for arbitrary masses, and reduces molten g=0 to pure Fourier");

    // 3. Extreme gravity (1e308), NaN/negative steps, and unprepared workspace guards never produce NaN or UB.
    std::array<double, 1> extremeUpperEnthalpy{computeMantleColumnEnthalpyJoulesPerSquareMeter(1600.0, upperMass)};
    std::array<double, 1> extremeLowerEnthalpy{computeMantleColumnEnthalpyJoulesPerSquareMeter(1800.0, lowerMass)};
    std::array<double, 1> extremeUpperTemperature{1600.0};
    std::array<double, 1> extremeLowerTemperature{1800.0};
    SecularThermalConfiguration extremeGravityConfiguration{};
    extremeGravityConfiguration.surfaceGravityMetersPerSecondSquared = 1.0e308;
    const bool extremeGravityFinite = applyConservativeMantleVerticalMixing(
        1U, extremeGravityConfiguration, verticalStepSeconds, upperMass, lowerMass, startViscosity,
        extremeUpperEnthalpy, extremeLowerEnthalpy, extremeUpperTemperature, extremeLowerTemperature) &&
        std::isfinite(extremeUpperTemperature[0U]) && std::isfinite(extremeLowerTemperature[0U]);

    MantleConvectionWorkspace unpreparedWorkspace{};
    std::vector<double> dummyRightHandSide(grid->totalCellCount, 1.0);
    std::vector<double> dummySolution(grid->totalCellCount, 0.0);
    const bool unpreparedRejected = !solveScreenedSphericalHelmholtz(
        *grid, unpreparedWorkspace, 1.0, 1.0e-7, 16U, dummyRightHandSide, 1.0, dummySolution);
    const bool invalidDiffusionRejected = !applyConservativeMantleLateralDiffusion(
        *grid, std::numeric_limits<double>::quiet_NaN(), dummyRightHandSide, dummySolution, workspace);
    const bool invalidVerticalRejected = !applyConservativeMantleVerticalMixing(
        1U, mushConfiguration, std::numeric_limits<double>::quiet_NaN(), upperMass, lowerMass, startViscosity,
        extremeUpperEnthalpy, extremeLowerEnthalpy, extremeUpperTemperature, extremeLowerTemperature);
    requireCondition(failureCount,
        extremeGravityFinite && unpreparedRejected && invalidDiffusionRejected && invalidVerticalRejected,
        "Extreme gravity (1e308), NaN inputs, and unprepared workspaces are guarded without NaN or undefined behavior");
}

} // namespace

int runSecularThermalPlanetTests() {
    int failureCount = 0;
    verifyEnthalpyInversionsAndInsolation(failureCount);
    verifyImplicitSkinAndCoupledCoreEdgeCases(failureCount);
    verifyPathIndependenceStepBoundsAndRadiusScaling(failureCount);
    verifyConvectionDiffusionMonotonicityMushAndGuards(failureCount);
    verifyFullTimelineEvolutionAndConservation(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
