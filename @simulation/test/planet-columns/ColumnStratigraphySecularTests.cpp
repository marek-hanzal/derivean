#include "planet-columns/ColumnStratigraphyTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

using namespace columnStratigraphySuite;

void checkSeedFortyTwoLevelFiveEarlyEvolutionEliminatesCarbonateNeedles(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 5U; // 10,242 columns
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(),
                               "Seed 42 L5 initializes for 0 -> 150 Myr Fix #3 carbonate/elevation regression");
    if (!initialized) {
        return;
    }

    auto state = std::move(*initialized);
    core::WorkQueue workQueue(4U);
    const planetEvolution::PlanetStepInputs inputs{.workQueue = &workQueue, .enableSurfaceErosion = true};
    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;
    const double checkpointsMillionYears[] = {5.0,  10.0, 20.0,  30.0,  40.0,  50.0,  60.0,  70.0,
                                              80.0, 90.0, 100.0, 110.0, 120.0, 130.0, 140.0, 150.0};

    double elapsedMillionYears = 0.0;
    double maximumMassDrift = 0.0;
    double maximumEnergyDrift = 0.0;
    StratigraphyBoundsSnapshot bounds{};

    for (const double targetMillionYears : checkpointsMillionYears) {
        while (elapsedMillionYears + 1.0e-6 < targetMillionYears) {
            const double maximumStep = elapsedMillionYears < 10.0 ? 5.0 : 10.0;
            const double stepMillionYears = std::min(targetMillionYears - elapsedMillionYears, maximumStep);
            const time::PhysicalInterval interval{
                .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(
                    std::llround(elapsedMillionYears * secondsPerMillionYears))},
                .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(
                    std::llround(stepMillionYears * secondsPerMillionYears))},
            };
            const auto beforeBalance = planetColumns::computePlanetColumnBalance(state, &workQueue);
            auto next = planetEvolution::advancePlanetColumns(state, interval, inputs);
            requireSimulationCondition(failures, next.has_value(),
                                       "Seed 42 L5 early 0 -> 150 Myr step succeeds without balance rejection");
            if (!next) {
                return;
            }
            const auto& afterBalance = next->balance;
            const double totalEscapedDelta =
                (afterBalance.cumulativeEscapedWaterMassKilograms - beforeBalance.cumulativeEscapedWaterMassKilograms) +
                (afterBalance.cumulativeEscapedCarbonDioxideMassKilograms -
                 beforeBalance.cumulativeEscapedCarbonDioxideMassKilograms) +
                (afterBalance.cumulativeEscapedNitrogenMassKilograms -
                 beforeBalance.cumulativeEscapedNitrogenMassKilograms) +
                (afterBalance.cumulativeEscapedOxygenMassKilograms -
                 beforeBalance.cumulativeEscapedOxygenMassKilograms) +
                (afterBalance.cumulativeEscapedSilicateVaporMassKilograms -
                 beforeBalance.cumulativeEscapedSilicateVaporMassKilograms);
            const double bolideAccretedDelta = (afterBalance.bolideLedger.totalIronAccretedMassKilograms() -
                                                beforeBalance.bolideLedger.totalIronAccretedMassKilograms()) +
                                               (afterBalance.bolideLedger.totalSilicateAccretedMassKilograms() -
                                                beforeBalance.bolideLedger.totalSilicateAccretedMassKilograms()) +
                                               (afterBalance.bolideLedger.totalVolatileAccretedMassKilograms() -
                                                beforeBalance.bolideLedger.totalVolatileAccretedMassKilograms());
            const double massDrift = std::abs((afterBalance.totalMassKilograms - beforeBalance.totalMassKilograms) +
                                              totalEscapedDelta - bolideAccretedDelta) /
                                     std::max(beforeBalance.totalMassKilograms, 1.0);
            const double energyExchange =
                planetColumns::computeCompensatedScalarDelta(beforeBalance.cumulativeRadiogenicHeatJoules,
                                                             beforeBalance.cumulativeRadiogenicHeatCompensationJoules,
                                                             afterBalance.cumulativeRadiogenicHeatJoules,
                                                             afterBalance.cumulativeRadiogenicHeatCompensationJoules) +
                planetColumns::computeCompensatedScalarDelta(
                    beforeBalance.cumulativeSolarInputEnergyJoules,
                    beforeBalance.cumulativeSolarInputEnergyCompensationJoules,
                    afterBalance.cumulativeSolarInputEnergyJoules,
                    afterBalance.cumulativeSolarInputEnergyCompensationJoules) +
                computeBolideLedgerEnergyInputDeltaJoules(beforeBalance, afterBalance) -
                planetColumns::computeCompensatedScalarDelta(beforeBalance.cumulativeRadiatedEnergyJoules,
                                                             beforeBalance.cumulativeRadiatedEnergyCompensationJoules,
                                                             afterBalance.cumulativeRadiatedEnergyJoules,
                                                             afterBalance.cumulativeRadiatedEnergyCompensationJoules) -
                (afterBalance.cumulativeEscapedAtmosphericEnergyJoules -
                 beforeBalance.cumulativeEscapedAtmosphericEnergyJoules);
            const double energyDrift =
                std::abs((afterBalance.totalInternalEnergyJoules - beforeBalance.totalInternalEnergyJoules) -
                         energyExchange) /
                std::max(beforeBalance.totalInternalEnergyJoules, 1.0);
            maximumMassDrift = std::max(maximumMassDrift, massDrift);
            maximumEnergyDrift = std::max(maximumEnergyDrift, energyDrift);

            state = std::move(next->columns);
            elapsedMillionYears += stepMillionYears;
            updateColumnStratigraphyPeakBounds(state, bounds);
        }
    }

    if (currentTest.verbose) {
        std::printf("  [Seed 42 L5 0->150 Myr] peakCarbonate=%.1f m finalPeakCarbonate=%.1f m peakElevation=%.1f m "
                    "peakUnits=%u effectiveKeelExcess=%.2e m rawKeelExcess=%.1f m massDrift=%.2e energyDrift=%.2e\n",
                    bounds.peakCarbonateThicknessMeters, bounds.stepPeakCarbonateThicknessMeters,
                    bounds.peakElevationMeters, bounds.peakActiveUnits, bounds.maximumEffectiveKeelExcessMeters,
                    bounds.maximumRawKeelExcessMeters, maximumMassDrift, maximumEnergyDrift);
    }
    requireSimulationCondition(
        failures,
        bounds.peakCarbonateThicknessMeters < 15'000.0 && bounds.stepPeakCarbonateThicknessMeters < 10'000.0 &&
            bounds.peakElevationMeters < 15'000.0 && bounds.maximumEffectiveKeelExcessMeters <= 1.0e-9 &&
            bounds.maximumRawKeelExcessMeters < 500.0 && maximumMassDrift < 1.0e-13 && maximumEnergyDrift < 1.0e-13,
        "Seed 42 L5 0->150 Myr eliminates > 10-15 km carbonate pileups and +38.7 km stagnation needles while "
        "preserving "
        "H_c + H_keel <= H_L and < 1e-13 mass/energy closure");
}

} // namespace

int runColumnStratigraphySecularTests() {
    int failures = 0;
    checkSeedFortyTwoLevelFiveEarlyEvolutionEliminatesCarbonateNeedles(failures);
    return failures;
}

} // namespace derivean::simulation::test
