#include "PlanetConservationChecks.hpp"
#include "SimulationTestSupport.hpp"
#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "tectonic-plates/fn/EvaluateLithosphereStrength.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

namespace {
using namespace secularThermal;
constexpr double secondsPerYear = chronology::secondsPerJulianYear;

std::size_t countSupportingCells(const SecularThermalPlanetState& state) {
    return std::count_if(state.cells.begin(), state.cells.end(), tectonicPlates::isLocallySolidLithosphereCell);
}

bool measureFormation(SecularThermalPlanetState state, double maximumYears, double& growthMeters, double& onsetYears) {
    const double startingThicknessMeters = state.crust.meanCrustThicknessMeters;
    state.configuration.maximumSecularStepYears = maximumYears;
    const time::SimulationAdvance request{{6.0e6 * secondsPerYear}, 1};
    bool measuredGrowth = false;
    while (true) {
        const double startSeconds = state.elapsedSeconds;
        auto previous = state;
        const auto result = wakeSecularThermalPlanet(state, request);
        if (result == time::SimulationProgress::Rejected || state.elapsedSeconds <= startSeconds) {
            return false;
        }
        constexpr double probeSeconds = 3.0e6 * secondsPerYear;
        if (!measuredGrowth && state.elapsedSeconds >= probeSeconds) {
            SecularThermalPlanetState sample;
            if (!sampleSecularThermalPlanetAtTarget(previous, probeSeconds, sample) ||
                !hasClosedLedgerAndIndependentEnergy(sample) || !hasConservedInventories(sample)) {
                return false;
            }
            growthMeters = sample.crust.meanCrustThicknessMeters - startingThicknessMeters;
            measuredGrowth = true;
            if (currentTest.verbose) {
                std::printf("3 Myr, limit %.3f yr, mean %.6f m, growth %.6f m, supporting cells %zu\n", maximumYears,
                            sample.crust.meanCrustThicknessMeters, growthMeters, countSupportingCells(sample));
            }
        }
        if (onsetYears == 0.0 && countSupportingCells(state) > 0) {
            onsetYears = state.elapsedSeconds / secondsPerYear;
            if (currentTest.verbose) {
                std::printf("First load-bearing cell, limit %.3f yr, bracket (%.3f, %.3f] yr\n", maximumYears,
                            startSeconds / secondsPerYear, onsetYears);
            }
        }
        if (measuredGrowth && onsetYears > 0.0) {
            return hasClosedLedgerAndIndependentEnergy(state) && hasConservedInventories(state);
        }
    }
}
} // namespace

// Include the complete cooling trajectory. Starting from a shared crystal
// fraction just before 1 Myr would hide error inherited at first sealing.
int runEarlyCrustConvergenceTests() {
    int failureCount = 0;
    constexpr std::array probeYears{1'150'000.0, 1'250'000.0};
    constexpr double assimilationYears = crustEvolution::moltenCrustAssimilationTimescaleSeconds / secondsPerYear;
    constexpr std::array limitsYears{SecularThermalConfiguration{}.maximumSecularStepYears, assimilationYears / 256.0,
                                     assimilationYears / 512.0};
    constexpr double toleranceMeters = crustVolatileSealingThicknessMeters / 10.0;
    std::array<std::array<double, probeYears.size()>, limitsYears.size()> growthMeters{};
    for (std::size_t run = 0; run < limitsYears.size(); ++run) {
        auto state = initializeSecularThermalPlanet({.impactSeed = 42, .subdivisionLevel = 4});
        const auto initialMeters = state.crust.meanCrustThicknessMeters;
        state.configuration.maximumSecularStepYears = limitsYears[run];
        for (std::size_t probe = 0; probe < probeYears.size(); ++probe) {
            const double seconds = probeYears[probe] * secondsPerYear;
            SecularThermalPlanetState sample;
            const bool valid = advanceSecularThermalCanonicalSteps(state, seconds) &&
                               sampleSecularThermalPlanetAtTarget(state, seconds, sample) &&
                               hasClosedLedgerAndIndependentEnergy(sample) && hasConservedInventories(sample);
            char inputs[160];
            std::snprintf(inputs, sizeof(inputs), "Seed 42 L=4 from origin, %.0f yr, limit %.4f yr", probeYears[probe],
                          limitsYears[run]);
            requireSimulationCondition(failureCount, valid, inputs);
            if (!valid) {
                return failureCount;
            }
            growthMeters[run][probe] = sample.crust.meanCrustThicknessMeters - initialMeters;
        }
    }
    for (std::size_t probe = 0; probe < probeYears.size(); ++probe) {
        for (std::size_t run = 0; run + 1 < limitsYears.size(); ++run) {
            char inputs[160];
            std::snprintf(inputs, sizeof(inputs), "Seed 42 L=4 from origin, %.0f yr, %.4f vs %.4f yr",
                          probeYears[probe], limitsYears[run], limitsYears.back());
            requireSimulationNear(failureCount, inputs, growthMeters[run][probe], growthMeters.back()[probe],
                                  run == 0 ? toleranceMeters : toleranceMeters / 2.0, "m growth");
        }
    }
    return failureCount;
}

int runMechanicalOnsetConvergenceTests() {
    int failureCount = 0;
    auto initial = initializeSecularThermalPlanet({.impactSeed = 42, .subdivisionLevel = 4});
    if (!advanceSecularThermalCanonicalSteps(initial, 1.0e6 * secondsPerYear) || countSupportingCells(initial) != 0) {
        requireSimulationCondition(failureCount, false, "Seed 42 L=4, expected a common pre-onset state by 1 Myr");
        return failureCount;
    }
    const std::array limitsYears{initial.configuration.maximumSecularStepYears, 3125.0, 1562.5};
    std::array<double, limitsYears.size()> growthMeters{}, onsetYears{};
    for (std::size_t run = 0; run < limitsYears.size(); ++run) {
        const bool measured = measureFormation(initial, limitsYears[run], growthMeters[run], onsetYears[run]);
        requireSimulationCondition(failureCount, measured, "Seed 42 L=4, resolve onset and conserve all inventories");
        if (!measured) {
            return failureCount;
        }
    }
    // Reserve half the error budget for outstanding reference error.
    constexpr double onsetToleranceYears =
        0.5 * crustEvolution::moltenCrustAssimilationTimescaleSeconds / secondsPerYear;
    for (std::size_t run = 0; run + 1 < limitsYears.size(); ++run) {
        const double fraction = run == 0 ? 1.0 : 0.5;
        char inputs[160];
        std::snprintf(inputs, sizeof(inputs), "Seed 42 L=4, %.3f yr vs %.3f yr", limitsYears[run], limitsYears.back());
        requireSimulationNear(failureCount, inputs, growthMeters[run], growthMeters.back(),
                              fraction * crustVolatileSealingThicknessMeters / 10.0, "m growth at 3 Myr");
        requireSimulationNear(failureCount, inputs, onsetYears[run], onsetYears.back(), fraction * onsetToleranceYears,
                              "yr first mechanical support");
    }
    return failureCount;
}

} // namespace derivean::simulation::test
