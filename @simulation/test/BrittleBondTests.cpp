#include "brittle-bond/fn/EvaluateBrittleBond.hpp"

#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::simulation::test {

int runBrittleBondTests() {
    using namespace brittleBond;
    const auto evaluate = [](double stressPascals) {
        return evaluateBrittleBond(stressPascals, 100.0, 2.0, 0.25, 0.5);
    };
    const auto weak = evaluate(8.0);
    const auto threshold = evaluate(10.0);
    const auto strong = evaluate(20.0);
    const auto compression = evaluate(-20.0);
    const bool rejectsInvalid = !evaluate(std::numeric_limits<double>::quiet_NaN()) &&
        !evaluateBrittleBond(10.0, 100.0, 0.0, 0.25, 0.5);
    const bool below = weak && !weak->broken &&
        std::abs(weak->remainingElasticEnergyJoules - 0.16) < 1e-14 &&
        weak->newSurfaceEnergyJoules == 0.0 && weak->releasedMechanicalEnergyJoules == 0.0;
    const bool exactThreshold = threshold && threshold->broken && threshold->newSurfaceEnergyJoules == 0.25 &&
        threshold->releasedMechanicalEnergyJoules == 0.0 && threshold->remainingElasticEnergyJoules == 0.0;
    const bool breaksInTension = strong && strong->broken && strong->initialElasticEnergyJoules == 1.0 &&
        strong->newSurfaceEnergyJoules == 0.25 && strong->releasedMechanicalEnergyJoules == 0.75;
    const bool holdsInCompression = compression && !compression->broken &&
        compression->remainingElasticEnergyJoules == 1.0 && compression->newSurfaceEnergyJoules == 0.0;
    const bool passed = rejectsInvalid && below && exactThreshold && breaksInTension && holdsInCompression;
    std::printf("[brittle-bond] %s | invalid %d, intact %d, threshold %d, release %d, compression %d\n",
        passed ? "PASS" : "FAIL", rejectsInvalid, below, exactThreshold, breaksInTension, holdsInCompression);
    return passed ? 0 : 1;
}

} // namespace derivean::simulation::test
