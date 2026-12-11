#include "SimulationTestSupport.hpp"
#include "radiogenic/fn/ComputeRadiogenicHeating.hpp"

#include <limits>
#include <numbers>

namespace derivean::simulation::test {

int runRadiogenicHeatingTests() {
    using radiogenic::computeRadiogenicHeating;
    int failures = 0;
    // Synthetic source with an eight-second half-life. The integrated energy after
    // two half-lives is exactly three quarters of its total 32 / ln(2) J/kg.
    const auto initial = computeRadiogenicHeating(4.0, 8.0, 0.0);
    const auto first = computeRadiogenicHeating(4.0, 8.0, 8.0);
    const auto both = computeRadiogenicHeating(4.0, 8.0, 16.0);
    const auto shortInterval = computeRadiogenicHeating(4.0, 8.0, 1.0e-16);
    requireSimulationCondition(failures,
                               initial && initial->finalPowerWattsPerKilogram == 4.0 &&
                                   initial->releasedEnergyJoulesPerKilogram == 0.0,
                               "Zero duration preserves the source and releases no heat");
    requireSimulationCondition(failures, first && both && shortInterval, "Finite decay intervals are accepted");
    if (first && both && shortInterval) {
        const auto second = computeRadiogenicHeating(first->finalPowerWattsPerKilogram, 8.0, 8.0);
        requireSimulationCondition(failures, second.has_value(), "Second decay interval is accepted");
        requireSimulationNear(failures, "4 W/kg after one half-life", first->finalPowerWattsPerKilogram, 2.0, 1.0e-15,
                              "W/kg");
        requireSimulationNear(failures, "4 W/kg after two half-lives", both->finalPowerWattsPerKilogram, 1.0, 1.0e-15,
                              "W/kg");
        requireSimulationNear(failures, "4 W/kg over two 8 s half-lives", both->releasedEnergyJoulesPerKilogram,
                              24.0 / std::numbers::ln2, 2.0e-14, "J/kg");
        if (second) {
            requireSimulationNear(failures, "Two successive half-lives vs one 16 s interval",
                                  first->releasedEnergyJoulesPerKilogram + second->releasedEnergyJoulesPerKilogram,
                                  both->releasedEnergyJoulesPerKilogram, 2.0e-14, "J/kg");
        }
        requireSimulationNear(failures, "4 W/kg over 1e-16 s, decay below one unit of roundoff",
                              shortInterval->releasedEnergyJoulesPerKilogram, 4.0e-16, 1.0e-31, "J/kg");
    }
    const double infinity = std::numeric_limits<double>::infinity();
    requireSimulationCondition(
        failures,
        !computeRadiogenicHeating(1.0, 0.0, 1.0) && !computeRadiogenicHeating(-1.0, 1.0, 1.0) &&
            !computeRadiogenicHeating(1.0, 1.0, -1.0) && !computeRadiogenicHeating(infinity, 1.0, 1.0) &&
            !computeRadiogenicHeating(1.0, infinity, 1.0) && !computeRadiogenicHeating(1.0, 1.0, infinity),
        "Reject invalid half-life, power, duration and non-finite inputs");
    return failures;
}

} // namespace derivean::simulation::test
