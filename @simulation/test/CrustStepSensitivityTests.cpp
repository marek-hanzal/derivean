#include "PlanetConservationChecks.hpp"
#include "SecularThermalTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateHotspotDecompressionOnset.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"

#include "sphere/constant/PlanetaryGridResolution.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::simulation::test {

namespace {

// Measure actual matter before and after the disposable tail. A stale crust summary must
// not look like physical growth. Integrate each lithology independently over the sphere.
void verifyMeanThickness(int& failureCount, const secularThermal::SecularThermalPlanetState& state,
                         const char* inputs) {
    using namespace crustEvolution;
    if (!state.grid || state.crust.cells.size() != state.grid->cellAreasSquareMeters.size() ||
        state.crust.cells.empty()) {
        requireSimulationCondition(failureCount, false, "Expected one crust column per grid area");
        return;
    }
    double basaltKilograms = 0.0;
    double felsicKilograms = 0.0;
    double sedimentKilograms = 0.0;
    for (std::size_t index = 0; index < state.crust.cells.size(); ++index) {
        const auto& cell = state.crust.cells[index];
        const double area = state.grid->cellAreasSquareMeters[index];
        basaltKilograms += cell.oceanicBasaltMassPerSquareMeter * area;
        felsicKilograms += cell.continentalFelsicMassPerSquareMeter * area;
        sedimentKilograms += cell.sedimentMassPerSquareMeter * area;
    }
    const double volumeCubicMeters = basaltKilograms / oceanicBasaltDensityKilogramsPerCubicMeter +
                                     felsicKilograms / continentalFelsicDensityKilogramsPerCubicMeter +
                                     sedimentKilograms / sedimentDensityKilogramsPerCubicMeter;
    const double expectedMeters = volumeCubicMeters / state.grid->totalSurfaceAreaSquareMeters;
    // Both positive sums accumulate at most one rounding per column, plus density and area conversions.
    const double toleranceMeters = (2.0 * static_cast<double>(state.crust.cells.size()) + 8.0) *
                                   std::numeric_limits<double>::epsilon() * std::max(1.0, expectedMeters);
    requireSimulationNear(failureCount, inputs, state.crust.meanCrustThicknessMeters, expectedMeters, toleranceMeters,
                          "m");
}

} // namespace

int runHotspotPlumeRootTests() {
    int failureCount = 0;
    const auto constantFlux = [](double) {
        return 64.0;
    };
    for (double durationSeconds : {0.015625, 1.0, 2.0, 4.0}) {
        char inputs[128];
        std::snprintf(inputs, sizeof(inputs), "Plume 64 kg/s, donor 128 kg, exact root at %.6f s", durationSeconds);
        requireSimulationNear(
            failureCount, inputs,
            crustEvolution::integrateHotspotPlumeMassKilograms(128.0, durationSeconds, 0.0, constantFlux),
            std::min(128.0, 64.0 * durationSeconds), 1.0e-12, "kg");
    }
    return failureCount;
}

namespace {
int verifyCrustStepSensitivity(std::uint32_t subdivisionLevel) {
    using namespace secularThermal;
    constexpr double secondsPerYear = chronology::secondsPerJulianYear;
    int failureCount = 0;

    // Bracket the original quench transition by age. Step numbers shift as the solver evolves.
    auto initial = initializeSecularThermalPlanet({.impactSeed = 42, .subdivisionLevel = subdivisionLevel});
    const bool ready =
        initial.lastAdvanceSucceeded && advanceSecularThermalPlanet(initial, 1'406'769.07 * secondsPerYear);
    requireSimulationCondition(failureCount, ready, "Seed 42, canonical advance to the 1,406,769.07 yr probe");
    if (!ready) {
        return failureCount;
    }
    verifyMeanThickness(failureCount, initial, "Seed 42, mean crust thickness before refinement");
    auto control = initial;
    const bool advanced = advanceSecularThermalPlanet(control, 1'530'922.20 * secondsPerYear) &&
                          control.elapsedSeconds > initial.elapsedSeconds;
    requireSimulationCondition(failureCount, advanced, "Seed 42, expected a nonempty canonical interval by 1.531 Myr");
    if (!advanced) {
        return failureCount;
    }

    // Only the internal limit varies. A fractional final step belongs to the disposable sample.
    // Resolve the mean to one tenth of the volatile sealing depth, independent of calibration.
    constexpr double toleranceMeters = secularThermal::crustVolatileSealingThicknessMeters / 10.0;
    SecularThermalPlanetState tinySample{};
    const double tinyTarget = initial.elapsedSeconds + 0.015625;
    const bool tinySucceeded = sampleSecularThermalPlanetAtTarget(initial, tinyTarget, tinySample);
    requireSimulationCondition(failureCount, tinySucceeded, "Seed 42, 15.625 ms readout succeeds");
    if (tinySucceeded) {
        verifyMeanThickness(failureCount, tinySample, "Independent inventory after 15.625 ms");
        // Even a bare Stefan front with diffusivity 1e-6 m²/s travels less than 1 mm here.
        requireSimulationNear(failureCount, "15.625 ms readout, crust growth",
                              tinySample.crust.meanCrustThicknessMeters - initial.crust.meanCrustThicknessMeters, 0.0,
                              0.001, "m");
    }
    double previousGrowthMeters = 0.0;
    const double controlGrowthMeters = control.crust.meanCrustThicknessMeters - initial.crust.meanCrustThicknessMeters;
    const double durationYears = (control.elapsedSeconds - initial.elapsedSeconds) / secondsPerYear;
    auto previousSteps = control.completedSubstepCount - initial.completedSubstepCount;
    // Coarser limits now all give the same production partition. Exercise
    // two genuinely finer histories to keep the convergence check informative.
    for (const int divisions : {1, 1024, 2048}) {
        auto canonical = initial;
        if (divisions > 1) {
            canonical.configuration.maximumSecularStepYears = durationYears / divisions;
        }
        SecularThermalPlanetState sample{};
        const bool reached = advanceSecularThermalCanonicalSteps(canonical, control.elapsedSeconds) &&
                             sampleSecularThermalPlanetAtTarget(canonical, control.elapsedSeconds, sample) &&
                             sample.elapsedSeconds == control.elapsedSeconds;
        char inputs[256];
        std::snprintf(inputs, sizeof(inputs), "Seed 42 L=%u %.9f -> %.9f yr, maximum step %.9f yr", subdivisionLevel,
                      initial.elapsedSeconds / secondsPerYear, control.elapsedSeconds / secondsPerYear,
                      canonical.configuration.maximumSecularStepYears);
        if (!reached) {
            char details[384];
            std::snprintf(details, sizeof(details), "%s | expected successful advance and sample, stopped at %.9f yr",
                          inputs, canonical.elapsedSeconds / secondsPerYear);
            requireSimulationCondition(failureCount, false, details);
            continue;
        }
        verifyMeanThickness(failureCount, canonical, inputs);
        if (sample.elapsedSeconds > canonical.elapsedSeconds) {
            verifyMeanThickness(failureCount, sample, inputs);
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
        if (divisions > 1) {
            requireSimulationNear(failureCount, inputs, growthMeters, controlGrowthMeters, toleranceMeters, "m growth");
        }
        if (divisions == 2048) {
            requireSimulationNear(failureCount, inputs, growthMeters, previousGrowthMeters, toleranceMeters / 2.0,
                                  "m growth under refinement");
        }
        previousGrowthMeters = growthMeters;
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

} // namespace

int runCrustStepSensitivityTests() {
    // One fewer spatial subdivision keeps the same coupled interval in the rapid loop.
    return verifyCrustStepSensitivity(sphere::standardPlanetarySubdivisionLevel - 1);
}

int runProductionCrustStepSensitivityTests() {
    return verifyCrustStepSensitivity(sphere::standardPlanetarySubdivisionLevel);
}

} // namespace derivean::simulation::test
