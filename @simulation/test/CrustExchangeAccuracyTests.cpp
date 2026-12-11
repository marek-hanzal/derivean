#include "PlanetConservationChecks.hpp"
#include "SecularThermalTestSupport.hpp"
#include "SimulationTestSupport.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ExecuteSecularThermalSubstep.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "secular-thermal/schema/SecularThermalSubstepWorkspace.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

int runCrustExchangeAccuracyTests() {
    using namespace secularThermal;
    constexpr double yearSeconds = chronology::secondsPerJulianYear;
    constexpr double start = 1'406'769.07 * yearSeconds;
    constexpr double end = 1'530'922.20 * yearSeconds;
    int failureCount = 0;
    auto initial = initializeSecularThermalPlanet(
        {.impactSeed = 73, .subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel});
    if (!advanceSecularThermalPlanet(initial, start)) {
        requireSimulationCondition(failureCount, false, "Seed 73 L=1, expected a common state at 1,406,769.07 yr");
        return failureCount;
    }
    // A deliberately unresolved exchange must be disposable, including its
    // deferred mantle heat. Reuse its scratch space for a resolved interval.
    auto retry = initial;
    auto clean = initial;
    auto interior = initial.configuration.interiorConfiguration;
    interior.enableRadiogenicDecay = initial.configuration.enableRadiogenicHeating;
    const auto orbit = astronomy::makePostImpactOrbitConfiguration();
    SecularThermalSubstepWorkspace reused(initial.cells.size());
    SecularThermalSubstepWorkspace fresh(initial.cells.size());
    const auto advance = [&](auto& state, double years, auto& workspace) {
        return executeSecularThermalSubstep(state, years * yearSeconds, start + years * yearSeconds, orbit, interior,
                                            workspace);
    };
    requireSimulationCondition(failureCount,
                               !advance(retry, 10000.0, reused) && areSecularStatesBitIdentical(retry, initial),
                               "Seed 73 L=1, unresolved 10000 yr exchange must leave the entire input intact");
    requireSimulationCondition(failureCount,
                               advance(retry, 100.0, reused) && advance(clean, 100.0, fresh) &&
                                   areSecularStatesBitIdentical(retry, clean),
                               "Seed 73 L=1, 100 yr retry must reproduce a clean advance including inventories");

    auto control = initial;
    auto reference = initial;
    reference.configuration.maximumSecularStepYears = (end - start) / (2048.0 * yearSeconds);
    if (!advanceSecularThermalPlanet(control, end) || !advanceSecularThermalPlanet(reference, end)) {
        requireSimulationCondition(failureCount, false, "Seed 73 L=1, both paths must reach 1,530,922.20 yr");
        return failureCount;
    }
    double meanAbsoluteDifferenceMeters = 0.0;
    double maximumDifferenceMeters = 0.0;
    for (std::size_t index = 0; index < initial.cells.size(); ++index) {
        const double differenceMeters = std::abs(control.crust.cells[index].crustThicknessMeters -
                                                 reference.crust.cells[index].crustThicknessMeters);
        meanAbsoluteDifferenceMeters += differenceMeters * initial.grid->cellAreasSquareMeters[index];
        maximumDifferenceMeters = std::max(maximumDifferenceMeters, differenceMeters);
    }
    meanAbsoluteDifferenceMeters /= initial.grid->totalSurfaceAreaSquareMeters;
    constexpr double localToleranceMeters = crustVolatileSealingThicknessMeters / 100.0;
    constexpr auto inputs = "Seed 73 L=1, 1,406,769.07 to 1,530,922.20 yr, production vs 2048 divisions";
    requireSimulationNear(failureCount, inputs, meanAbsoluteDifferenceMeters, 0.0, localToleranceMeters / 2.0,
                          "m area-weighted absolute difference");
    requireSimulationNear(failureCount, inputs, maximumDifferenceMeters, 0.0, localToleranceMeters, "m worst cell");
    for (const auto* result : {&control, &reference}) {
        if (currentTest.verbose) {
            std::printf("Steps %llu, peak %.6g, last %.6g, cumulative %.6g, inventory %d\n",
                        static_cast<unsigned long long>(result->completedSubstepCount - initial.completedSubstepCount),
                        result->ledger.maximumSubstepRelativeEnergyResidual,
                        result->ledger.lastSubstepRelativeEnergyResidual,
                        result->ledger.accumulatedAbsoluteRelativeEnergyResidual, hasConservedInventories(*result));
        }
        requireSimulationCondition(
            failureCount,
            hasConservedInventories(*result) && result->crust.massLedger.massBalanceWithinTolerance &&
                result->ledger.allSubstepsWithinEnergyTolerance && result->ledger.energyBalanceWithinTolerance,
            "Seed 73 L=1, conserved mass, energy and radiogenic inventories");
        requireSimulationNear(failureCount, inputs, result->ledger.relativeEnergyBalanceResidual, 0.0, 1.0e-11,
                              "relative energy");
        requireSimulationNear(failureCount, inputs, result->ledger.accumulatedAbsoluteRelativeEnergyResidual, 0.0,
                              1.0e-11, "relative L1 energy");
        requireSimulationNear(failureCount, inputs, result->radiogenicBalanceRelativeResidual, 0.0, 1.0e-12,
                              "relative radiogenic mass");
    }
    return failureCount;
}

} // namespace derivean::simulation::test
