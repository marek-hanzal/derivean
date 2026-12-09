#include "elastic-compression/fn/EvaluateAxialCompression.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"

#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::simulation::test {

int runAxialCompressionTests() {
    using namespace elasticCompression;
    int failures = 0;
    const auto check = [&](bool passed, const char* description) {
        std::printf("[%s] %s\n", passed ? "PASS" : "FAIL", description);
        failures += !passed;
    };

    // Independent bar fixture: 200 N on 2 cm², 200 GPa, 2 cm unloaded.
    AxialCompressionInput input{0.02, 0.0002, 200e9, 200.0};
    const auto loaded = evaluateAxialCompression(input);
    check(loaded && loaded->compressiveStressPascals == 1e6 &&
        std::abs(loaded->compressiveStrain - 5e-6) < 1e-19 &&
        std::abs(loaded->shorteningMeters - 1e-7) < 1e-21 &&
        std::abs(loaded->elasticEnergyJoules - 1e-5) < 1e-19,
        "Uniaxial compression agrees with the independent bar fixture and its loading work");

    input.compressiveForceNewtons *= 2.0;
    const auto doubled = evaluateAxialCompression(input);
    check(loaded && doubled && doubled->compressiveStressPascals == 2.0 * loaded->compressiveStressPascals &&
        doubled->compressiveStrain == 2.0 * loaded->compressiveStrain &&
        doubled->shorteningMeters == 2.0 * loaded->shorteningMeters &&
        doubled->elasticEnergyJoules == 4.0 * loaded->elasticEnergyJoules,
        "Doubling the load doubles stress and shortening and quadruples stored elastic energy");

    input.compressiveForceNewtons = 0.0;
    const auto unloaded = evaluateAxialCompression(input);
    check(unloaded && unloaded->compressiveStressPascals == 0.0 && unloaded->compressiveStrain == 0.0 &&
        unloaded->shorteningMeters == 0.0 && unloaded->elasticEnergyJoules == 0.0,
        "Removing the load restores the unloaded dimensions and returns all elastic work");

    check(!evaluateAxialCompression({0.0, 0.0002, 200e9, 200.0}) &&
        !evaluateAxialCompression({0.02, 0.0, 200e9, 200.0}) &&
        !evaluateAxialCompression({0.02, 0.0002, 0.0, 200.0}) &&
        !evaluateAxialCompression({0.02, 0.0002, 200e9, -200.0}) &&
        !evaluateAxialCompression({0.02, 0.0002, 200e9, std::numeric_limits<double>::infinity()}) &&
        !evaluateAxialCompression({0.02, 0.0002, 200e9, 40e6}),
        "The compression law rejects invalid inputs and a vanishing loaded length");

    check(std::abs(silicateElasticity::forsteriteYoungModulusPascalsAt1200Kelvin / 1e9 - 171.14) < 0.01,
        "The measured aggregate bulk and shear moduli give the reference Young modulus");
    return failures;
}

} // namespace derivean::simulation::test
