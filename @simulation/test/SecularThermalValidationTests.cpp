#include "PlanetConservationChecks.hpp"
#include "SimulationTestSupport.hpp"

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-chronology/fn/ClassifyGeologicalEon.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "time/schema/SimulationClock.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <utility>

namespace derivean::simulation::test {

void verifyThermalSelfRegulation(int& failureCount);

namespace {

using namespace secularThermal;

void verifyGeologicalEonWaypointsAndPerStepConservation(int& failureCount) {
    struct WaypointTarget {
        double ageYears = 0.0;
        chronology::GeologicalEon expectedEon = chronology::GeologicalEon::Hadean;
    };

    struct WaypointSnapshot {
        double mantleTemperatureKelvin = 0.0;
        double radiogenicPowerWatts = 0.0;
        double solarConstantWattsPerSquareMeter = 0.0;
    };

    constexpr std::array<WaypointTarget, 5U> waypoints{{
        {1.0e7, chronology::GeologicalEon::Hadean},
        {6.0e8, chronology::GeologicalEon::Archean},
        {2.5e9, chronology::GeologicalEon::Proterozoic},
        {4.1e9, chronology::GeologicalEon::Phanerozoic},
        {chronology::planetGenerationYears, chronology::GeologicalEon::Phanerozoic},
    }};

    auto state = initializeSecularThermalPlanet({.subdivisionLevel = sphere::standardPlanetarySubdivisionLevel});
    std::array<WaypointSnapshot, 5U> snapshots{};
    bool allWaypointsValid = state.lastAdvanceSucceeded && hasClosedLedgerAndIndependentEnergy(state);
    for (std::size_t index = 0U; index < waypoints.size(); ++index) {
        const double targetSeconds = waypoints[index].ageYears * chronology::secondsPerJulianYear;
        const bool reached = advanceSecularThermalPlanet(state, targetSeconds);
        const auto observedEon = chronology::classifyGeologicalEon(time::SimulationClock{targetSeconds, 0.0});
        allWaypointsValid = allWaypointsValid && reached && observedEon == waypoints[index].expectedEon &&
                            hasClosedLedgerAndIndependentEnergy(state) && hasZeroClampedMantleViscosity(state);
        snapshots[index] = {state.meanMantlePotentialTemperatureKelvin, state.radiogenicPowerWatts,
                            state.solarConstantWattsPerSquareMeter};
    }

    bool radiogenicDecays = true;
    bool solarBrightens = true;
    for (std::size_t index = 1U; index < snapshots.size(); ++index) {
        radiogenicDecays =
            radiogenicDecays && snapshots[index - 1U].radiogenicPowerWatts > snapshots[index].radiogenicPowerWatts;
        solarBrightens = solarBrightens && snapshots[index - 1U].solarConstantWattsPerSquareMeter <
                                               snapshots[index].solarConstantWattsPerSquareMeter;
    }
    if (currentTest.verbose) {
        std::printf("[secular-validation] L=4 eons: T_u(10Myr/0.6/2.5/4.1/4.568Gyr)=%.0f/%.0f/%.0f/%.0f/%.0f K, "
                    "L1=%.2e, maxStep=%.2e\n",
                    snapshots[0U].mantleTemperatureKelvin, snapshots[1U].mantleTemperatureKelvin,
                    snapshots[2U].mantleTemperatureKelvin, snapshots[3U].mantleTemperatureKelvin,
                    snapshots[4U].mantleTemperatureKelvin, state.ledger.accumulatedAbsoluteRelativeEnergyResidual,
                    state.ledger.maximumSubstepRelativeEnergyResidual);
    }
    requireSimulationCondition(
        failureCount, allWaypointsValid && radiogenicDecays && solarBrightens && hasConservativeMantleEvolution(state),
        "Five geological waypoints conserve energy and mass as radiogenic power decays and solar flux increases");
}

void verifyMultiSeedConservation(int& failureCount) {
    const double fullAgeSeconds = chronology::planetGenerationYears * chronology::secondsPerJulianYear;
    std::array<SecularThermalPlanetState, 3U> seedStates{};
    constexpr std::array<std::uint64_t, 3U> impactSeeds{42ULL, 43ULL, 44ULL};
    // Sample at least 90% of canonical increments. Split time-area weights at the 2 Myr audit boundary.
    const double lockupBoundarySeconds = 2.0e6 * chronology::secondsPerJulianYear;
    for (std::size_t index = 0U; index < impactSeeds.size(); ++index) {
        auto state = initializeSecularThermalPlanet(
            {.impactSeed = impactSeeds[index], .subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel});
        bool allProbesReached = state.lastAdvanceSucceeded;
        double preLockupTimeAreaTotal = 0.0;
        double preLockupFloorTimeArea = 0.0;
        double preLockupCeilingTimeArea = 0.0;
        double postLockupTimeAreaTotal = 0.0;
        double postLockupFloorTimeArea = 0.0;
        double postLockupCeilingTimeArea = 0.0;
        std::uint64_t previousSubstepCount = state.completedSubstepCount;
        std::uint64_t auditedStepCount = 0U;
        double previousElapsedSeconds = 0.0;

        const auto recordCompletedStep = [&]() {
            if (state.completedSubstepCount == previousSubstepCount || state.grid == nullptr) {
                return;
            }
            ++auditedStepCount;
            previousSubstepCount = state.completedSubstepCount;
            const double stepStartSeconds = previousElapsedSeconds;
            const double spanSeconds = std::max(0.0, state.elapsedSeconds - stepStartSeconds);
            previousElapsedSeconds = state.elapsedSeconds;
            if (spanSeconds <= 0.0) {
                return;
            }
            const double preSpanSeconds = std::clamp(lockupBoundarySeconds - stepStartSeconds, 0.0, spanSeconds);
            const double postSpanSeconds = spanSeconds - preSpanSeconds;
            for (std::size_t cellIndex = 0U; cellIndex < state.cells.size(); ++cellIndex) {
                const double area = state.grid->cellAreasSquareMeters[cellIndex];
                const double viscosity = state.cells[cellIndex].mantleDynamicViscosityPascalSeconds;
                const bool atFloor = viscosity <= mantleMinimumConvectiveViscosityPascalSeconds * (1.0 + 1.0e-12);
                const bool atCeiling = viscosity >= mantleMaximumConvectiveViscosityPascalSeconds * (1.0 - 1.0e-12);
                if (preSpanSeconds > 0.0) {
                    const double preWeight = preSpanSeconds * area;
                    preLockupTimeAreaTotal += preWeight;
                    if (atFloor) {
                        preLockupFloorTimeArea += preWeight;
                    }
                    if (atCeiling) {
                        preLockupCeilingTimeArea += preWeight;
                    }
                }
                if (postSpanSeconds > 0.0) {
                    const double postWeight = postSpanSeconds * area;
                    postLockupTimeAreaTotal += postWeight;
                    if (atFloor) {
                        postLockupFloorTimeArea += postWeight;
                    }
                    if (atCeiling) {
                        postLockupCeilingTimeArea += postWeight;
                    }
                }
            }
        };

        constexpr double lockupBoundaryYears = 2.0e6;
        double auditAgeYears = 0.0;
        double probeStrideYears = 1.0e3;
        while (auditAgeYears < chronology::planetGenerationYears) {
            const double nextBoundaryYears =
                auditAgeYears < lockupBoundaryYears ? lockupBoundaryYears : chronology::planetGenerationYears;
            auditAgeYears = std::min(auditAgeYears + probeStrideYears, nextBoundaryYears);
            const double targetSeconds = auditAgeYears * chronology::secondsPerJulianYear;
            const std::uint64_t stepsBefore = state.completedSubstepCount;
            const double elapsedBefore = state.elapsedSeconds;
            const bool reached = (auditAgeYears >= chronology::planetGenerationYears)
                                     ? advanceSecularThermalPlanet(state, targetSeconds)
                                     : advanceSecularThermalCanonicalSteps(state, targetSeconds);
            allProbesReached = allProbesReached && reached;
            if (state.completedSubstepCount > stepsBefore) {
                const double completedStepYears =
                    (state.elapsedSeconds - elapsedBefore) /
                    (chronology::secondsPerJulianYear * static_cast<double>(state.completedSubstepCount - stepsBefore));
                const double strideFraction = auditAgeYears < 3.0e6 ? 0.25 : 0.5;
                probeStrideYears = std::clamp(strideFraction * completedStepYears, 250.0, 2.0e6);
                recordCompletedStep();
            } else {
                probeStrideYears = std::min(probeStrideYears * 1.25, 2.0e6);
            }
        }
        const double expectedPreTimeArea = lockupBoundarySeconds * state.grid->totalSurfaceAreaSquareMeters;
        const double expectedPostTimeArea =
            (fullAgeSeconds - lockupBoundarySeconds) * state.grid->totalSurfaceAreaSquareMeters;
        const double preFloorPercent =
            preLockupTimeAreaTotal > 0.0 ? 100.0 * preLockupFloorTimeArea / preLockupTimeAreaTotal : 0.0;
        const double postFloorPercent =
            postLockupTimeAreaTotal > 0.0 ? 100.0 * postLockupFloorTimeArea / postLockupTimeAreaTotal : 0.0;
        const double postCeilingPercent =
            postLockupTimeAreaTotal > 0.0 ? 100.0 * postLockupCeilingTimeArea / postLockupTimeAreaTotal : 0.0;
        char details[384];
        std::snprintf(details, sizeof(details),
                      "L=%u seed=%llu, sampled %llu/%llu steps (expected >=90%%), area-time relative error %.6g/%.6g "
                      "(expected <=1e-9), "
                      "clamped floor/ceiling before 2 Myr %.6g%%/%.6g%% (expected positive/zero), after %.6g%%/%.6g%% "
                      "(expected zero)",
                      static_cast<unsigned>(state.configuration.subdivisionLevel),
                      static_cast<unsigned long long>(impactSeeds[index]),
                      static_cast<unsigned long long>(auditedStepCount),
                      static_cast<unsigned long long>(state.completedSubstepCount),
                      std::abs(preLockupTimeAreaTotal - expectedPreTimeArea) / expectedPreTimeArea,
                      std::abs(postLockupTimeAreaTotal - expectedPostTimeArea) / expectedPostTimeArea, preFloorPercent,
                      preLockupTimeAreaTotal > 0.0 ? 100.0 * preLockupCeilingTimeArea / preLockupTimeAreaTotal : 0.0,
                      postFloorPercent, postCeilingPercent);
        const bool saturationValid =
            static_cast<double>(auditedStepCount) >= 0.90 * static_cast<double>(state.completedSubstepCount) &&
            std::abs(preLockupTimeAreaTotal - expectedPreTimeArea) <= 1.0e-9 * expectedPreTimeArea &&
            std::abs(postLockupTimeAreaTotal - expectedPostTimeArea) <= 1.0e-9 * expectedPostTimeArea &&
            preLockupFloorTimeArea > 0.0 && preLockupCeilingTimeArea == 0.0 && postLockupFloorTimeArea == 0.0 &&
            postLockupCeilingTimeArea == 0.0;
        requireSimulationCondition(failureCount, saturationValid, details);
        std::snprintf(details, sizeof(details),
                      "Seed %llu, expected 4.568 Gyr and conservative mantle evolution, reached %.9g Gyr, relative "
                      "energy %.6g, L1 %.6g, peak %.6g (expected < 1e-11)",
                      static_cast<unsigned long long>(impactSeeds[index]),
                      state.elapsedSeconds / chronology::secondsPerJulianYear * 1.0e-9,
                      state.ledger.relativeEnergyBalanceResidual,
                      state.ledger.accumulatedAbsoluteRelativeEnergyResidual,
                      state.ledger.maximumSubstepRelativeEnergyResidual);
        requireSimulationCondition(failureCount,
                                   allProbesReached && state.elapsedSeconds == fullAgeSeconds &&
                                       hasConservativeMantleEvolution(state),
                                   details);
        seedStates[index] = std::move(state);
    }

    auto hasSpatialDifference = [](const SecularThermalPlanetState& first, const SecularThermalPlanetState& second) {
        if (first.cells.size() != second.cells.size()) {
            return false;
        }
        for (std::size_t cellIndex = 0U; cellIndex < first.cells.size(); ++cellIndex) {
            if (std::abs(first.cells[cellIndex].mantlePotentialTemperatureKelvin -
                         second.cells[cellIndex].mantlePotentialTemperatureKelvin) > 1.0) {
                return true;
            }
        }
        return false;
    };
    requireSimulationCondition(
        failureCount,
        hasSpatialDifference(seedStates[0U], seedStates[1U]) && hasSpatialDifference(seedStates[0U], seedStates[2U]),
        "Impact seeds 43 and 44 each differ from 42 in at least one mantle cell by more than 1 K");
}

} // namespace

int runSecularThermalValidationTests() {
    int failureCount = 0;
    verifyGeologicalEonWaypointsAndPerStepConservation(failureCount);
    verifyMultiSeedConservation(failureCount);
    verifyThermalSelfRegulation(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
