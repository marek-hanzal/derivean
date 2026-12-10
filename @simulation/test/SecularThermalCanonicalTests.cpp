#include "SimulationTestSupport.hpp"

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>
#include <limits>
#include <numbers>
#include <stop_token>

namespace derivean::simulation::test {
namespace {

void verifyInitializationPathIndependenceAndGuards(int& failureCount) {
    using namespace secularThermal;
    const double secondsPerYear = chronology::secondsPerJulianYear;

    // 1. Berger (1978) obliquity insolation & bidirectional Year-0 CMB conduction (hot magma ocean heats cooler core).
    const auto standardInitial =
        initializeSecularThermalPlanet({.subdivisionLevel = sphere::standardPlanetarySubdivisionLevel});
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
        if (sineLatitude > 0.0) {
            northernSum += weight;
            ++northernCount;
        } else if (sineLatitude < 0.0) {
            southernSum += weight;
            ++southernCount;
        }
        if (std::abs(sineLatitude) < 0.12) {
            equatorialSum += weight;
            ++equatorialCount;
        }
        if (std::abs(sineLatitude) > 0.96) {
            polarSum += weight;
            ++polarCount;
        }
    }
    const double meanWeight = weightedSum / standardInitial.grid->totalSurfaceAreaSquareMeters;
    const double equatorialMean = equatorialSum / static_cast<double>(equatorialCount);
    const double polarMean = polarSum / static_cast<double>(polarCount);
    const bool insolationAndYearZeroCoreValid =
        standardInitial.lastAdvanceSucceeded && std::abs(meanWeight - 0.25) < 1.0e-12 &&
        std::abs(northernSum / static_cast<double>(northernCount) - southernSum / static_cast<double>(southernCount)) <
            2.0e-3 &&
        equatorialMean > 0.29 && equatorialMean < 0.33 && std::abs(polarMean - exactPolarWeight) < 0.02 &&
        standardInitial.core.coreMantleBoundaryTotalPowerWatts < -1.0e12;
    requireSimulationCondition(failureCount, insolationAndYearZeroCoreValid,
                               "Year-0 initialization satisfies Berger (1978) insolation normalization and conducts "
                               "magma-ocean heat into cooler core");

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
        earlyBitIdentical = earlySample.cells[cellIndex].surfaceTemperatureKelvin ==
                                directEarly.cells[cellIndex].surfaceTemperatureKelvin &&
                            earlySample.cells[cellIndex].mantlePotentialTemperatureKelvin ==
                                directEarly.cells[cellIndex].mantlePotentialTemperatureKelvin &&
                            earlySample.cells[cellIndex].mantleConvectionPotentialPascals ==
                                directEarly.cells[cellIndex].mantleConvectionPotentialPascals &&
                            resumedSample.cells[cellIndex].surfaceTemperatureKelvin ==
                                directEarly.cells[cellIndex].surfaceTemperatureKelvin &&
                            resumedSample.cells[cellIndex].mantlePotentialTemperatureKelvin ==
                                directEarly.cells[cellIndex].mantlePotentialTemperatureKelvin;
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
        convectiveBitIdentical = convectiveSample.cells[cellIndex].mantlePotentialTemperatureKelvin ==
                                     directConvective.cells[cellIndex].mantlePotentialTemperatureKelvin &&
                                 convectiveSample.cells[cellIndex].lowerMantlePotentialTemperatureKelvin ==
                                     directConvective.cells[cellIndex].lowerMantlePotentialTemperatureKelvin &&
                                 convectiveSample.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond ==
                                     directConvective.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond;
    }
    requireSimulationCondition(failureCount, earlyBitIdentical && convectiveBitIdentical,
                               "Canonical stepping is bit-identical across direct jumps, intermediate stops, and "
                               "cancellations in early and convective eras");

    // 3. Invalid planet radii (< 6,371 km Earth PREM shell), grid-radius mismatch, invalid targets, and
    // radius-invariant core power.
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
                                   tinyStepState.elapsedSeconds == 5.0e-10 &&
                                   tinyStepState.ledger.energyBalanceWithinTolerance;
    const bool invalidTargetsRejected =
        !advanceSecularThermalPlanet(tinyStepState, 0.0) &&
        !advanceSecularThermalPlanet(tinyStepState, std::numeric_limits<double>::quiet_NaN());

    SecularThermalConfiguration doubleRadiusConfiguration = coarseConfiguration;
    doubleRadiusConfiguration.planetRadiusMeters = 2.0 * planetReferenceRadiusMeters;
    const auto singleRadiusPlanet = initializeSecularThermalPlanet(coarseConfiguration);
    const auto doubleRadiusPlanet = initializeSecularThermalPlanet(doubleRadiusConfiguration);
    const double corePowerRatio = doubleRadiusPlanet.core.coreMantleBoundaryTotalPowerWatts /
                                  singleRadiusPlanet.core.coreMantleBoundaryTotalPowerWatts;
    const bool guardsAndScalingValid = invalidGeometriesRejected && fineStepSucceeded &&
                                       fineStepState.completedSubstepCount >= 5U && tinyStepSucceeded &&
                                       invalidTargetsRejected && std::abs(corePowerRatio - 1.0) < 1.0e-9;
    requireSimulationCondition(failureCount, guardsAndScalingValid,
                               "Unsupported radii (<6371 km), grid mismatches, invalid targets, sub-nanosecond steps, "
                               "and radius-invariant core power hold");
}

} // namespace

int runSecularThermalCanonicalTests() {
    int failureCount = 0;
    verifyInitializationPathIndependenceAndGuards(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
