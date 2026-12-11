#include "SecularThermalTestSupport.hpp"
#include "SimulationTestSupport.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"

#include <algorithm>
#include <cstdio>

namespace derivean::simulation::test {

int runSimulationWakeReplayTests() {
    using namespace secularThermal;
    using namespace time;
    int failureCount = 0;
    constexpr double targetSeconds = 1'530'922.2 * chronology::secondsPerJulianYear;
    const auto initial = initializeSecularThermalPlanet(
        {.impactSeed = 42, .subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel});
    auto canonical = initial;
    const bool advanced = advanceSecularThermalCanonicalSteps(canonical, targetSeconds);
    requireSimulationCondition(failureCount, advanced && canonical.completedSubstepCount > 32,
                               "Seed 42, canonical baseline through coupled lid formation");
    for (const int frequency : {30, 60, 144}) {
        auto working = initial;
        SimulationProgress progress = SimulationProgress::Pending;
        bool valid = true;
        for (int frame = 1; frame <= frequency; ++frame) {
            if (frame > frequency / 4 && frame < frequency / 2) {
                continue;
            }
            const double horizon = targetSeconds * (static_cast<double>(frame) / frequency);
            progress = wakeSecularThermalPlanet(working, {{horizon}, static_cast<std::size_t>(frame % 9)});
            if (progress == SimulationProgress::Rejected) {
                valid = false;
                break;
            }
            const auto prior = working;
            std::stop_source stop;
            stop.request_stop();
            valid &=
                wakeSecularThermalPlanet(working, {{horizon}}, stop.get_token()) == SimulationProgress::Cancelled &&
                areSecularStatesBitIdentical(working, prior);
            if (frame == frequency / 2) {
                SecularThermalPlanetState sample;
                valid &= sampleSecularThermalPlanetAtTarget(working, horizon, sample) &&
                         areSecularStatesBitIdentical(working, prior);
            }
        }
        do {
            progress = wakeSecularThermalPlanet(working, {{targetSeconds}, 32});
        } while (progress == SimulationProgress::Pending);
        char inputs[160];
        std::snprintf(inputs, sizeof(inputs),
                      "Seed 42, 1,530,922.2 yr, %d FPS, stall, repeated wakes, cancellation and resume", frequency);
        requireSimulationCondition(
            failureCount,
            valid && progress == SimulationProgress::CaughtUp && areSecularStatesBitIdentical(working, canonical) &&
                wakeSecularThermalPlanet(working, {{targetSeconds}, 0}) == SimulationProgress::CaughtUp &&
                areSecularStatesBitIdentical(working, canonical),
            inputs);
    }
    return failureCount;
}

} // namespace derivean::simulation::test
