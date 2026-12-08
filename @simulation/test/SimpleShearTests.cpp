#include "elastic-shear/fn/EvaluateSimpleShear.hpp"

#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::simulation::test {

int runSimpleShearTests() {
    using namespace elasticShear;
    int failures = 0;
    const auto check = [&](bool passed, const char* description) {
        std::printf("[%s] %s\n", passed ? "PASS" : "FAIL", description);
        failures += !passed;
    };

    // Independent slab: 200 N on 4 cm², 50 GPa, 3 cm between the parallel planes.
    SimpleShearInput input{0.03, 0.0004, 50e9, 200.0};
    const auto loaded = evaluateSimpleShear(input);
    check(loaded && loaded->shearStressPascals == 500'000.0 &&
        std::abs(loaded->shearStrain - 1e-5) < 1e-19 &&
        std::abs(loaded->lateralDisplacementMeters - 3e-7) < 1e-21 &&
        std::abs(loaded->elasticEnergyJoules - 3e-5) < 1e-19,
        "Simple shear agrees with the independent slab fixture and its loading work");

    input.tangentialForceNewtons *= 2.0;
    const auto doubled = evaluateSimpleShear(input);
    check(loaded && doubled && doubled->shearStressPascals == 2.0 * loaded->shearStressPascals &&
        doubled->shearStrain == 2.0 * loaded->shearStrain &&
        doubled->lateralDisplacementMeters == 2.0 * loaded->lateralDisplacementMeters &&
        doubled->elasticEnergyJoules == 4.0 * loaded->elasticEnergyJoules,
        "Doubling the tangential force doubles the lateral displacement and quadruples stored energy");

    input.tangentialForceNewtons = -200.0;
    const auto reversed = evaluateSimpleShear(input);
    check(loaded && reversed && reversed->shearStressPascals == -loaded->shearStressPascals &&
        reversed->shearStrain == -loaded->shearStrain && reversed->lateralDisplacementMeters == -loaded->lateralDisplacementMeters &&
        reversed->elasticEnergyJoules == loaded->elasticEnergyJoules,
        "Reversing the force reverses the displacement and preserves stored energy");

    input.tangentialForceNewtons = 0.0;
    const auto unloaded = evaluateSimpleShear(input);
    check(unloaded && unloaded->shearStressPascals == 0.0 && unloaded->shearStrain == 0.0 &&
        unloaded->lateralDisplacementMeters == 0.0 && unloaded->elasticEnergyJoules == 0.0,
        "Unloading returns the slab to its initial shape and returns the elastic work");

    check(!evaluateSimpleShear({0.0, 0.0004, 50e9, 200.0}) &&
        !evaluateSimpleShear({0.03, -0.0004, 50e9, 200.0}) &&
        !evaluateSimpleShear({0.03, 0.0004, 0.0, 200.0}) &&
        !evaluateSimpleShear({0.03, 0.0004, 50e9, std::numeric_limits<double>::infinity()}) &&
        !evaluateSimpleShear({0.03, 0.0004, 50e9, std::numeric_limits<double>::max()}),
        "The shear law rejects invalid inputs and non-finite responses");
    return failures;
}

} // namespace derivean::simulation::test
