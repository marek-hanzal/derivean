#include "SimulationTestSupport.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "hydrostatic/fn/Radial.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <cmath>
#include <format>
#include <numbers>
#include <stdexcept>

namespace derivean::simulation::test {
void checkHydrostaticCoexistence(int& failures, double pressurePascals, double temperatureKelvin) {
    using thermodynamics::ironComponent;
    const auto endpoints = thermodynamics::ironLaw().evaluate(pressurePascals, temperatureKelvin,
                                                              thermodynamics::EvaluationPurpose::occupiedVolume);
    if (!endpoints || !endpoints->upper) {
        throw std::runtime_error("Expected Fe melting endpoints for the single shell control");
    }
    const double density =
        2 / (endpoints->lower.solidVolumeCubicMetersPerKilogram + endpoints->upper->liquidVolumeCubicMetersPerKilogram);
    const double energy = (endpoints->lower.specificInternalEnergyJoulesPerKilogram +
                           endpoints->upper->specificInternalEnergyJoulesPerKilogram) /
                          2;

    // One uniform shell samples half its mass. Invert the uniform sphere solution for the inventory only.
    constexpr double gravityConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    constexpr double circle = std::numbers::pi;
    const double centralPressure = pressurePascals / (1 - std::pow(0.5, 2. / 3));
    const double radiusMeters = std::sqrt(3 * centralPressure / (2 * circle * gravityConstant * density * density));
    const double massKilograms = 4 * circle / 3 * density * radiusMeters * radiusMeters * radiusMeters;
    constexpr double tolerance = 1.e-12;
    for (double multiplier : {0.99, 1.01}) {
        for (bool prescribeEnergy : {false, true}) {
            hydrostatic::RadialInput input{{{ironComponent, massKilograms}},
                                           {{1, 1, {{ironComponent, 1}}, temperatureKelvin}},
                                           hydrostatic::evaluateMaterial,
                                           centralPressure * multiplier,
                                           4,
                                           tolerance};
            auto& layer = input.layers.front();
            if (prescribeEnergy) {
                layer.specificInternalEnergyJoulesPerKilogram = energy;
            } else {
                layer.liquidMassFractions = {{ironComponent, 0.5}};
            }
            const auto description = std::format("Fe {} kg at {} K, estimate {} Pa, {}", massKilograms,
                                                 temperatureKelvin, input.initialCentralPressurePascals,
                                                 prescribeEnergy ? std::format("{} J/kg", energy) : "50% liquid");
            const auto solved = hydrostatic::solveRadial(input);
            requireSimulationCondition(failures, solved.has_value(),
                                       solved ? description.c_str()
                                              : (description + " failed with " + solved.error().reason).c_str());
            if (solved) {
                requireSimulationNear(failures, description.c_str(), solved->shells.at(0).pressurePascals,
                                      pressurePascals, tolerance * pressurePascals, "Pa at half mass");
                requireSimulationNear(failures, description.c_str(), solved->centralPressurePascals, centralPressure,
                                      tolerance * centralPressure, "Pa at center");
                requireSimulationNear(failures, description.c_str(), solved->radiusMeters, radiusMeters,
                                      tolerance * radiusMeters, "m");
                requireSimulationNear(failures, description.c_str(), solved->internalEnergyJoules / massKilograms,
                                      energy, tolerance * energy, "J/kg");
            }
            input.inventory.front().kilograms *= 1.02;
            const auto incompatible = hydrostatic::solveRadial(input);
            requireSimulationCondition(
                failures, !incompatible && incompatible.error().diagnostics.maximumRelativePressureError > tolerance,
                (description + " plus 2% mass must fail the gravitational balance").c_str());
        }
    }
}
} // namespace derivean::simulation::test
