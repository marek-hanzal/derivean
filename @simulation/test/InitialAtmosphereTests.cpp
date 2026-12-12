#include "SimulationTestSupport.hpp"
#include "atmosphere/fn/PartitionAtmosphere.hpp"
#include "chemistry/fn/InitialComposition.hpp"

#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

namespace derivean::simulation::test {

namespace {

constexpr double mantleKilograms = 4.0301e24;
constexpr double planetKilograms = 5.9722e24;
constexpr double radiusMeters = 6371000.0;

chemistry::ElementMasses inventory(double hydrogen, double carbon, double nitrogen) {
    chemistry::ElementMasses elements{};
    elements[chemistry::hydrogen] = mantleKilograms * 1.0e-6 * hydrogen;
    elements[chemistry::carbon] = mantleKilograms * 1.0e-6 * carbon;
    elements[chemistry::nitrogen] = mantleKilograms * 1.0e-6 * nitrogen;
    elements[chemistry::oxygen] = mantleKilograms * 0.443;
    elements[chemistry::magnesium] = mantleKilograms - std::accumulate(elements.begin(), elements.end(), 0.0);
    return elements;
}

void checkTerrestrialPartition(int& failures) {
    const auto reference = inventory(109.0, 109.0, 2.01);
    const auto result = atmosphere::partitionAtmosphere(reference, planetKilograms, radiusMeters);
    requireSimulationCondition(failures, result.has_value(), "Central H, C and N inventory partitions");
    if (!result) {
        return;
    }
    // Independent six-variable solve in partial pressures at 55 decimal digits.
    // Relative tolerance covers rounded references and floating point iteration.
    constexpr std::array expectedBars{4.313676006183056, 3.413222407186218, 177.6328183675856,
                                      21.19569586069931, 1.535782593045676, 0.0001356475356766139};
    for (std::size_t index = 0; index < expectedBars.size(); ++index) {
        requireSimulationNear(failures, atmosphere::gasNames[index], result->partialPressuresPascals[index],
                              expectedBars[index] * 1.0e5, expectedBars[index] * 1.0e-6, "Pa");
    }
    const double mass = std::accumulate(result->elements.begin(), result->elements.end(), 0.0);
    const double weight = mass * 6.67430e-11 * planetKilograms / (radiusMeters * radiusMeters);
    requireSimulationNear(failures, "Column weight per unit area", result->surfacePressurePascals,
                          weight / (4.0 * std::numbers::pi * radiusMeters * radiusMeters), 1.0e-5, "Pa");
    const auto enriched = atmosphere::partitionAtmosphere(inventory(109.0, 186.0, 2.01), planetKilograms, radiusMeters);
    requireSimulationCondition(
        failures,
        enriched && enriched->surfacePressurePascals > result->surfacePressurePascals &&
            enriched->partialPressuresPascals[atmosphere::water] !=
                result->partialPressuresPascals[atmosphere::water] &&
            enriched->partialPressuresPascals[atmosphere::molecularOxygen] ==
                result->partialPressuresPascals[atmosphere::molecularOxygen],
        "More carbon changes even water partition through the common column, at fixed oxygen fugacity");
}

void checkInheritedComposition(int& failures) {
    // All eight endpoints of the scenario bounds must admit a joint solution.
    for (double hydrogen : {94.0, 124.0}) {
        for (double carbon : {70.0, 186.0}) {
            for (double nitrogen : {1.30, 3.43}) {
                const auto mantle = inventory(hydrogen, carbon, nitrogen);
                const auto solution = atmosphere::partitionAtmosphere(mantle, planetKilograms, radiusMeters);
                requireSimulationCondition(failures, solution.has_value(),
                                           "Seed abundance bounds admit a joint solution");
            }
        }
    }
    const auto core = chemistry::initialLiquidCore(planetKilograms - mantleKilograms);
    // Wang table 1, allow only the normalization of the reported subset.
    requireSimulationNear(failures, "Core iron", core[chemistry::iron] / (planetKilograms - mantleKilograms), 0.828,
                          0.0004, "mass fraction");
    requireSimulationNear(failures, "Core nickel", core[chemistry::nickel] / (planetKilograms - mantleKilograms),
                          0.0506, 0.00003, "mass fraction");
    const auto first = chemistry::initialPrimitiveMantle(mantleKilograms, 0.0, 0.0, 0.0);
    const auto second = chemistry::initialPrimitiveMantle(mantleKilograms, -1.0, 1.0, -1.0);
    requireSimulationNear(failures, "Low hydrogen inventory", second[chemistry::hydrogen] / mantleKilograms, 94.0e-6,
                          1e-16, "mass fraction");
    requireSimulationNear(failures, "High carbon inventory", second[chemistry::carbon] / mantleKilograms, 186.0e-6,
                          1e-16, "mass fraction");
    requireSimulationNear(failures, "Low nitrogen inventory", second[chemistry::nitrogen] / mantleKilograms, 1.30e-6,
                          1e-16, "mass fraction");
    requireSimulationNear(failures, "Pre-degassing mass",
                          std::accumulate(first.begin(), first.end(), 0.0) / mantleKilograms, 1.0, 1.0e-14, "relative");
}

void checkReservoirLimits(int& failures) {
    auto dry = inventory(0.0, 70.0, 0.0);
    const auto result = atmosphere::partitionAtmosphere(dry, planetKilograms, radiusMeters);
    requireSimulationCondition(failures,
                               result && result->partialPressuresPascals[atmosphere::water] == 0.0 &&
                                   result->partialPressuresPascals[atmosphere::molecularHydrogen] == 0.0 &&
                                   result->partialPressuresPascals[atmosphere::molecularNitrogen] == 0.0,
                               "No gas from missing H or N");
    dry[chemistry::hydrogen] = -1.0;
    requireSimulationCondition(failures, !atmosphere::partitionAtmosphere(dry, planetKilograms, radiusMeters),
                               "Negative reservoir rejected");
    dry[chemistry::hydrogen] = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures, !atmosphere::partitionAtmosphere(dry, planetKilograms, radiusMeters),
                               "Non-finite reservoir rejected");
    auto depleted = inventory(109.0, 109.0, 2.01);
    // Enough to supply the atmospheric molecules, too little for the water still dissolved.
    depleted[chemistry::oxygen] = 1.0e21;
    requireSimulationCondition(failures, !atmosphere::partitionAtmosphere(depleted, planetKilograms, radiusMeters),
                               "Dissolved water and carbonate must retain their oxygen");
    depleted[chemistry::oxygen] = 0.0;
    requireSimulationCondition(failures, !atmosphere::partitionAtmosphere(depleted, planetKilograms, radiusMeters),
                               "Buffered gas cannot borrow oxygen outside the reservoir");
    requireSimulationCondition(
        failures, !atmosphere::partitionAtmosphere(inventory(109.0, 20000.0, 2.01), planetKilograms, radiusMeters),
        "Refuse carbon outside the basalt pressure fit");
}

} // namespace

int runInitialAtmosphereTests() {
    int failures = 0;
    checkTerrestrialPartition(failures);
    checkInheritedComposition(failures);
    checkReservoirLimits(failures);
    return failures;
}

} // namespace derivean::simulation::test
