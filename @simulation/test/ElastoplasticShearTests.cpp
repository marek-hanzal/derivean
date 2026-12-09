#include "elastoplastic-shear/fn/AdvanceElastoplasticShear.hpp"
#include "elastoplastic-shear/fn/MeasureElastoplasticShear.hpp"

#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::simulation::test {

int runElastoplasticShearTests() {
    using namespace elastoplasticShear;
    int failures = 0;
    const auto check = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Elastoplastic shear: %s\n", message);
        }
    };
    const auto near = [](double actual, double expected) { return std::abs(actual - expected) < 1e-12; };
    // A 100 Pa yield stress across 3 m² and a 2 m specimen with G = 1000 Pa gives yield at 0.2 m and 300 N.
    constexpr ElastoplasticShearSample sample{2.0, 3.0, 1000.0, 100.0};
    const auto below = advanceElastoplasticShear(sample, {}, 0.1);
    const auto atYield = advanceElastoplasticShear(sample, {}, 0.2);
    const auto beyond = advanceElastoplasticShear(sample, {}, 0.4);
    if (!below || !atYield || !beyond) {
        check(false, "the reference sample accepts elastic and plastic loading");
        return failures;
    }
    const auto elasticReadings = measureElastoplasticShear(sample, *below);
    const auto elasticUnload = advanceElastoplasticShear(sample, *below, below->plasticDisplacementMeters);
    check(elasticReadings && near(elasticReadings->tangentialForceNewtons, 150.0) &&
        near(elasticReadings->elasticEnergyJoules, 7.5) && near(below->accumulatedBoundaryWorkJoules, 7.5) &&
        below->accumulatedPlasticWorkJoules == 0.0 && elasticUnload &&
        elasticUnload->elasticDisplacementMeters == 0.0 && elasticUnload->plasticDisplacementMeters == 0.0 &&
        near(elasticUnload->accumulatedBoundaryWorkJoules, 0.0),
        "below yield a prescribed load and unload recovers the shape and work");

    const auto yieldedReadings = measureElastoplasticShear(sample, *beyond);
    const auto splitLoading = advanceElastoplasticShear(sample, *atYield, 0.4);
    check(atYield->plasticDisplacementMeters == 0.0 && yieldedReadings &&
        near(yieldedReadings->yieldDisplacementMeters, 0.2) && near(yieldedReadings->tangentialForceNewtons, 300.0) &&
        near(yieldedReadings->shearStressPascals, 100.0) && near(yieldedReadings->totalDisplacementMeters, 0.4) &&
        near(beyond->elasticDisplacementMeters, 0.2) && near(beyond->plasticDisplacementMeters, 0.2) &&
        near(yieldedReadings->elasticEnergyJoules, 30.0) && near(beyond->accumulatedBoundaryWorkJoules, 90.0) &&
        near(beyond->accumulatedPlasticWorkJoules, 60.0) && splitLoading &&
        near(splitLoading->accumulatedBoundaryWorkJoules, beyond->accumulatedBoundaryWorkJoules) &&
        near(splitLoading->accumulatedPlasticWorkJoules, beyond->accumulatedPlasticWorkJoules),
        "the ramp and yield plateau integrate identically in one step and across the yield point");

    const auto unloaded = advanceElastoplasticShear(sample, *beyond, beyond->plasticDisplacementMeters);
    const auto reversed = advanceElastoplasticShear(sample, *beyond, -0.4);
    const auto unloadedReadings = unloaded ? measureElastoplasticShear(sample, *unloaded) : std::nullopt;
    check(unloaded && unloadedReadings && unloadedReadings->tangentialForceNewtons == 0.0 &&
        near(unloadedReadings->totalDisplacementMeters, 0.2) && unloadedReadings->elasticEnergyJoules == 0.0 &&
        near(unloaded->accumulatedBoundaryWorkJoules, 60.0) && near(unloaded->accumulatedPlasticWorkJoules, 60.0) &&
        reversed && near(reversed->elasticDisplacementMeters, -0.2) && near(reversed->plasticDisplacementMeters, -0.2) &&
        near(reversed->accumulatedBoundaryWorkJoules, 210.0) && near(reversed->accumulatedPlasticWorkJoules, 180.0),
        "zero force retains plastic displacement and reverse plastic motion still spends positive work");

    const double invalid = std::numeric_limits<double>::quiet_NaN();
    check(!advanceElastoplasticShear(sample, {}, invalid) && !advanceElastoplasticShear(sample, {0.3, 0.0, 0.0, 0.0}, 0.0) &&
        !measureElastoplasticShear({2.0, 3.0, 1000.0, 0.0}, {}) &&
        !measureElastoplasticShear(sample, {0.0, 0.0, 0.0, -1.0}),
        "invalid inputs and a state outside the admissible elastic strain are rejected");
    return failures;
}

} // namespace derivean::simulation::test
