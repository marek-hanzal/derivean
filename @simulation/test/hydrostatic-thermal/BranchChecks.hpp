#pragma once
#include "SimulationTestSupport.hpp"
#include "hydrostatic-thermal/ThermalInput.hpp"
#include "hydrostatic/fn/Radial.hpp"
#include <numeric>
#include <optional>

namespace derivean::simulation::test::hydrostaticReference {
inline constexpr double coexistenceMassKilograms = 1.9161664110798751e23;
inline constexpr double coexistenceTemperatureKelvin = 2145.6491614626616;

// At half mass in one uniform sphere p/p_c = 1 - (1/2)^(2/3). Evaluate S04 on each pure phase separately.
inline double halfMassPressureRatio() {
    return 1 - std::cbrt(0.25);
}

inline std::optional<double> findBranchPressure(double mass, bool liquid) {
    const auto iron = thermodynamics::ironLaw();
    const auto residual = [&](double pressure) {
        const auto state =
            iron.evaluate(pressure, coexistenceTemperatureKelvin, thermodynamics::EvaluationPurpose::occupiedVolume);
        if (!state || state->upper || state->lower.liquidMassFraction != (liquid ? 1 : 0)) {
            throw std::runtime_error(std::format("Expected {} Fe branch at {} Pa, {} K", liquid ? "liquid" : "solid",
                                                 pressure, coexistenceTemperatureKelvin));
        }
        const double volume =
            state->lower.liquidVolumeCubicMetersPerKilogram + state->lower.solidVolumeCubicMetersPerKilogram;
        const double radius = std::cbrt(3 * mass * volume / areaFactor);
        const double central = areaFactor * gravityConstant * radius * radius / (6 * volume * volume);
        return pressure - central * halfMassPressureRatio();
    };
    double lower = liquid ? 9.e9 : 10.e9 + 1;
    double upper = liquid ? 10.e9 - 1 : 11.e9;
    if (residual(lower) >= 0 || residual(upper) <= 0) {
        return {};
    }
    while (upper - lower > 0.001) {
        const auto middle = std::midpoint(lower, upper);
        if (residual(middle) > 0) {
            upper = middle;
        } else {
            lower = middle;
        }
    }
    return std::midpoint(lower, upper);
}

inline void checkBranchSelection(int& failures) {
    const auto description = [](std::optional<double> pressure) {
        return pressure ? std::format("{} Pa", *pressure) : std::string("no bracket");
    };
    for (const double factor : {0.95, 1., 1.05}) {
        const double mass = coexistenceMassKilograms * factor;
        const auto liquid = findBranchPressure(mass, true);
        const auto solid = findBranchPressure(mass, false);
        requireSimulationCondition(failures, liquid.has_value() == (factor <= 1) && solid.has_value() == (factor >= 1),
                                   std::format("Fe {} kg, {} K | independent midpoint roots, liquid {}, solid {}", mass,
                                               coexistenceTemperatureKelvin, description(liquid), description(solid))
                                       .c_str());
        for (const double estimate : {9.9e9, 10.1e9}) {
            for (const double scale : {1., halfMassPressureRatio()}) {
                auto input = thermalInput(Profile::solidIron, 1);
                input.inventory.front().kilograms = mass;
                input.layers.front().temperatureKelvin = coexistenceTemperatureKelvin;
                input.initialCentralPressurePascals = estimate / scale;
                const auto result = hydrostatic::solveRadial(input);
                auto inputs = std::format("Fe {} kg, {} K, central estimate {} Pa", mass, coexistenceTemperatureKelvin,
                                          input.initialCentralPressurePascals);
                if (factor == 1) {
                    const bool ambiguous =
                        !result && result.error().failure == hydrostatic::RadialFailure::materialFailure &&
                        result.error().materialError &&
                        result.error().materialError->failure == thermodynamics::ThermodynamicFailure::ambiguousState &&
                        result.error().innerMassFraction == 0 && result.error().outerMassFraction == 1 &&
                        result.error().temperatureKelvin == coexistenceTemperatureKelvin &&
                        result.error().pressurePascals > 0 && !result.error().reason.empty();
                    inputs += " | ";
                    if (result) {
                        inputs +=
                            std::format("expected ambiguity, accepted {} Pa", result->shells.at(0).pressurePascals);
                    } else {
                        inputs += result.error().reason;
                    }
                    requireSimulationCondition(failures, ambiguous, inputs.c_str());
                } else if (result && (liquid || solid)) {
                    const double expected = liquid ? *liquid : *solid;
                    requireSimulationNear(failures, inputs.c_str(), result->shells.at(0).pressurePascals, expected,
                                          0.05, "Pa");
                } else {
                    inputs += " | ";
                    inputs += result ? "missing reference" : result.error().reason;
                    requireSimulationCondition(failures, false, inputs.c_str());
                }
            }
        }
    }
}
} // namespace derivean::simulation::test::hydrostaticReference
