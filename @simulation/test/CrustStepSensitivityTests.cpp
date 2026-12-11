#include "PlanetConservationChecks.hpp"
#include "SecularThermalTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::simulation::test {

int runCrustStepSensitivityTests() {
    using namespace secularThermal;
    constexpr double secondsPerYear = chronology::secondsPerJulianYear;
    int failureCount = 0;

    // Bracket the original quench transition by age. Step numbers shift as the solver evolves.
    auto initial = initializeSecularThermalPlanet({.impactSeed = 42, .subdivisionLevel = 4});
    const bool ready =
        initial.lastAdvanceSucceeded && advanceSecularThermalCanonicalSteps(initial, 1'410'000.0 * secondsPerYear);
    requireSimulationCondition(failureCount, ready, "Seed 42, L=4, canonical advance to the 1.41 Myr probe");
    if (!ready) {
        return failureCount;
    }
    auto control = initial;
    const bool advanced = advanceSecularThermalCanonicalSteps(control, 1'531'000.0 * secondsPerYear) &&
                          control.elapsedSeconds > initial.elapsedSeconds;
    requireSimulationCondition(failureCount, advanced,
                               "Seed 42, L=4, expected a nonempty canonical interval by 1.531 Myr");
    if (!advanced) {
        return failureCount;
    }

    // Only the internal limit varies. A fractional final step belongs to the disposable sample.
    // Report growth for convergence analysis without prescribing the planet's thickness.
    const double durationYears = (control.elapsedSeconds - initial.elapsedSeconds) / secondsPerYear;
    auto previousSteps = control.completedSubstepCount - initial.completedSubstepCount;
    for (const int divisions : {1, 8, 128}) {
        auto canonical = initial;
        if (divisions > 1) {
            canonical.configuration.maximumSecularStepYears = durationYears / divisions;
        }
        SecularThermalPlanetState sample{};
        const bool reached = advanceSecularThermalCanonicalSteps(canonical, control.elapsedSeconds) &&
                             sampleSecularThermalPlanetAtTarget(canonical, control.elapsedSeconds, sample) &&
                             sample.elapsedSeconds == control.elapsedSeconds;
        char inputs[256];
        std::snprintf(inputs, sizeof(inputs), "Seed 42 L=4 %.9f -> %.9f yr, maximum step %.9f yr",
                      initial.elapsedSeconds / secondsPerYear, control.elapsedSeconds / secondsPerYear,
                      canonical.configuration.maximumSecularStepYears);
        if (!reached) {
            char details[384];
            std::snprintf(details, sizeof(details), "%s | expected successful advance and sample, stopped at %.9f yr",
                          inputs, canonical.elapsedSeconds / secondsPerYear);
            requireSimulationCondition(failureCount, false, details);
            continue;
        }
        const auto steps = sample.completedSubstepCount - initial.completedSubstepCount;
        const double growthMeters = sample.crust.meanCrustThicknessMeters - initial.crust.meanCrustThicknessMeters;
        char details[512];
        std::snprintf(details, sizeof(details), "%s | %llu steps, crust growth %+.6f m, expected finite growth and %s",
                      inputs, static_cast<unsigned long long>(steps), growthMeters,
                      divisions == 1 ? "bit-identical replay" : "more steps than the previous run");
        requireSimulationCondition(
            failureCount,
            std::isfinite(growthMeters) &&
                (divisions == 1 ? areSecularStatesBitIdentical(sample, control) : steps > previousSteps),
            details);
        previousSteps = steps;
        const double tailSeconds = control.elapsedSeconds - canonical.elapsedSeconds;
        const double tailGrowthMeters =
            sample.crust.meanCrustThicknessMeters - canonical.crust.meanCrustThicknessMeters;
        if (currentTest.verbose) {
            std::printf("  Tail %.17g s, growth %+.9f m, peak relative step energy residual %.6g\n", tailSeconds,
                        tailGrowthMeters, sample.ledger.maximumSubstepRelativeEnergyResidual);
        }
        // A rounded final interval may carry less heat than one representable change in stored energy.
        // Keep the full-history bound on complete steps. Check that single tail against the documented
        // two-ULP stored-energy floor in UpdateSecularEnergyLedger separately.
        const double roundingFloorJoules =
            2.0 * std::numeric_limits<double>::epsilon() *
            std::max(sample.ledger.initialTotalEnergyJoules, sample.ledger.currentTotalEnergyJoules);
        const bool roundedTail = tailSeconds > 0.0 &&
                                 sample.completedSubstepCount == canonical.completedSubstepCount + 1U &&
                                 std::abs(sample.ledger.lastSubstepEnergyResidualJoules) <= roundingFloorJoules;
        std::snprintf(details, sizeof(details),
                      "%s | peak step energy residual %.6g (expected < 1e-11 or rounded final step), tail %.17g s, "
                      "residual %.6g J (rounding floor %.6g J)",
                      inputs, sample.ledger.maximumSubstepRelativeEnergyResidual, tailSeconds,
                      sample.ledger.lastSubstepEnergyResidualJoules, roundingFloorJoules);
        requireSimulationCondition(
            failureCount,
            canonical.ledger.maximumSubstepRelativeEnergyResidual < 1.0e-11 &&
                (sample.ledger.maximumSubstepRelativeEnergyResidual < 1.0e-11 ||
                 (roundedTail && std::isfinite(sample.ledger.maximumSubstepRelativeEnergyResidual) &&
                  sample.ledger.maximumSubstepRelativeEnergyResidual ==
                      std::abs(sample.ledger.lastSubstepRelativeEnergyResidual))),
            details);
        std::snprintf(details, sizeof(details), "%s | expected closed ledgers and independent inventories", inputs);
        requireSimulationCondition(
            failureCount,
            sample.ledger.allSubstepsWithinEnergyTolerance && sample.ledger.energyBalanceWithinTolerance &&
                sample.crust.massLedger.massBalanceWithinTolerance && hasConservedInventories(sample),
            details);
        requireSimulationNear(failureCount, inputs, sample.ledger.accumulatedAbsoluteRelativeEnergyResidual, 0.0,
                              1.0e-11, "relative L1 energy");
        // Same relative residual bounds as the full planetary histories.
        requireSimulationNear(failureCount, inputs, sample.ledger.relativeEnergyBalanceResidual, 0.0, 1.0e-11,
                              "relative energy");
        requireSimulationNear(failureCount, inputs, sample.crust.massLedger.relativeMassBalanceResidual, 0.0, 1.0e-12,
                              "relative mass");
        requireSimulationNear(failureCount, inputs, sample.radiogenicBalanceRelativeResidual, 0.0, 1.0e-12,
                              "relative radiogenic mass");
    }
    return failureCount;
}

} // namespace derivean::simulation::test
