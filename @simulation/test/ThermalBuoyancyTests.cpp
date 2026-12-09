#include "submerged-buoyancy/fn/ComputeSubmergedBuoyancy.hpp"
#include "thermal-expansion/fn/ComputeThermalDensityChange.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::simulation::test {

int runThermalBuoyancyTests() {
    using submergedBuoyancy::computeSubmergedBuoyancy;
    using thermalExpansion::computeThermalDensityChangeKilogramsPerCubicMeter;
    constexpr double fluidDensity = 1000.0;
    constexpr double fluidTemperature = 300.0;
    constexpr double expansion = 0.001;
    int failures = 0;
    const auto check = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Thermal buoyancy: %s\n", message);
        }
    };

    constexpr std::array temperatures{300.0, 310.0, 290.0};
    constexpr std::array densityChanges{0.0, -10.0, 10.0};
    constexpr std::array expectedNetForces{0.0, 600.0, -600.0};
    for (std::size_t index = 0; index < temperatures.size(); ++index) {
        const auto densityChange = computeThermalDensityChangeKilogramsPerCubicMeter(
            fluidDensity, expansion, fluidTemperature, temperatures[index]);
        check(densityChange && std::abs(*densityChange - densityChanges[index]) < 1e-12,
            "linear expansion yields the expected density anomaly");
        const auto forces = densityChange ? computeSubmergedBuoyancy(fluidDensity, *densityChange, 2.0, 3.0, 10.0) : std::nullopt;
        check(forces && forces->pressureDifferencePascals == 30000.0 && forces->upwardPressureForceNewtons == 60000.0 &&
            forces->downwardWeightNewtons == 60000.0 - expectedNetForces[index] &&
            std::abs(forces->netUpwardForceNewtons - expectedNetForces[index]) < 1e-10,
            "hydrostatic pressure equals displaced weight and the analytic net force has the expected sign and magnitude");
    }

    const auto nearlyNeutral = computeSubmergedBuoyancy(fluidDensity, -1e-14, 2.0, 3.0, 10.0);
    check(nearlyNeutral && nearlyNeutral->upwardPressureForceNewtons == nearlyNeutral->downwardWeightNewtons &&
        nearlyNeutral->netUpwardForceNewtons > 0.0, "an anomaly smaller than a density ulp still produces a net force");
    const auto noGravity = computeSubmergedBuoyancy(fluidDensity, -10.0, 2.0, 3.0, 0.0);
    check(noGravity && noGravity->pressureDifferencePascals == 0.0 && noGravity->upwardPressureForceNewtons == 0.0 &&
        noGravity->downwardWeightNewtons == 0.0 && noGravity->netUpwardForceNewtons == 0.0,
        "zero gravity gives zero pressure difference and weight");
    check(!computeThermalDensityChangeKilogramsPerCubicMeter(fluidDensity, expansion, fluidTemperature, -1.0) &&
        !computeThermalDensityChangeKilogramsPerCubicMeter(fluidDensity, expansion, fluidTemperature, 1300.0) &&
        !computeThermalDensityChangeKilogramsPerCubicMeter(fluidDensity, std::numeric_limits<double>::infinity(), 300.0, 310.0) &&
        !computeSubmergedBuoyancy(fluidDensity, -fluidDensity, 2.0, 3.0, 10.0) &&
        !computeSubmergedBuoyancy(fluidDensity, 0.0, -2.0, -3.0, 10.0) &&
        !computeSubmergedBuoyancy(fluidDensity, 0.0, 2.0, 3.0, -10.0),
        "invalid thermal and hydrostatic states are rejected");
    return failures;
}

} // namespace derivean::simulation::test
