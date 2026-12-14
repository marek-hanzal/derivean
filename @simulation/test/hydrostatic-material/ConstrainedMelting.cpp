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
namespace {
void checkShell(int& failures, double pressurePascals, double temperatureKelvin, double ironFraction, double density,
                double energy) {
    using thermodynamics::ironComponent;
    // One uniform shell samples half its mass. Invert the uniform sphere solution for the inventory only.
    constexpr double gravityConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    constexpr double circle = std::numbers::pi;
    const double centralPressure = pressurePascals / (1 - std::pow(0.5, 2. / 3));
    const double radiusMeters = std::sqrt(3 * centralPressure / (2 * circle * gravityConstant * density * density));
    const double massKilograms = 4 * circle / 3 * density * radiusMeters * radiusMeters * radiusMeters;
    constexpr double tolerance = 1.e-12;
    for (double multiplier : {0.99, 1.01}) {
        for (bool prescribeEnergy : {false, true}) {
            hydrostatic::RadialInput input{{{ironComponent, ironFraction * massKilograms}},
                                           {{1, 1, {{ironComponent, ironFraction}}, temperatureKelvin}},
                                           hydrostatic::evaluateMaterial,
                                           centralPressure * multiplier,
                                           4,
                                           tolerance};
            auto& layer = input.layers.front();
            if (ironFraction < 1) {
                using thermodynamics::forsteriteComponent;
                input.inventory.push_back({forsteriteComponent, (1 - ironFraction) * massKilograms});
                layer.components.push_back({forsteriteComponent, 1 - ironFraction});
            }
            if (prescribeEnergy) {
                layer.specificInternalEnergyJoulesPerKilogram = energy;
            } else {
                layer.liquidMassFractions = {{ironComponent, 0.5}};
            }
            const auto description = std::format("{} kg with Fe fraction {} at {} K, estimate {} Pa, {}", massKilograms,
                                                 ironFraction, temperatureKelvin, input.initialCentralPressurePascals,
                                                 prescribeEnergy ? std::format("{} J/kg", energy) : "50% liquid");
            const auto solved = hydrostatic::solveRadial(input);
            requireSimulationCondition(failures, solved.has_value(),
                                       solved ? description.c_str()
                                              : (description + " failed with " + solved.error().reason).c_str());
            if (solved) {
                const auto& shell = solved->shells.at(0);
                const auto state = hydrostatic::evaluateMaterialState({shell.components,
                                                                       0.5,
                                                                       shell.pressurePascals,
                                                                       temperatureKelvin,
                                                                       {{}, shell.internalEnergyJoules}});
                if (!state) {
                    throw std::runtime_error(description + " failed with " + state.error().reason);
                }
                requireSimulationNear(failures, description.c_str(),
                                      state->components.at(0).liquidMassKilograms / (ironFraction * massKilograms), 0.5,
                                      tolerance, "Fe liquid mass fraction");
                requireSimulationNear(failures, description.c_str(), shell.pressurePascals, pressurePascals,
                                      tolerance * pressurePascals, "Pa at half mass");
                requireSimulationNear(failures, description.c_str(), solved->centralPressurePascals, centralPressure,
                                      tolerance * centralPressure, "Pa at center");
                requireSimulationNear(failures, description.c_str(), solved->radiusMeters, radiusMeters,
                                      tolerance * radiusMeters, "m");
                requireSimulationNear(failures, description.c_str(), solved->internalEnergyJoules / massKilograms,
                                      energy, tolerance * energy, "J/kg");
            }
            for (auto& component : input.inventory) {
                component.kilograms *= 1.02;
            }
            const auto incompatible = hydrostatic::solveRadial(input);
            requireSimulationCondition(
                failures, !incompatible && incompatible.error().diagnostics.maximumRelativePressureError > tolerance,
                (description + " plus 2% mass must fail the gravitational balance").c_str());
        }
    }
}
} // namespace

void checkHydrostaticCoexistence(int& failures, double pressurePascals, double temperatureKelvin) {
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

    checkShell(failures, pressurePascals, temperatureKelvin, 1., density, energy);

    const auto mineral = thermodynamics::forsteriteLaw().evaluate(pressurePascals, temperatureKelvin,
                                                                  thermodynamics::EvaluationPurpose::occupiedVolume);
    if (!mineral || mineral->upper || mineral->lower.liquidMassFraction != 0) {
        throw std::runtime_error("Expected solid Mg2SiO4 at the Fe melting point");
    }
    const double mixtureVolume = 0.3 / density + 0.7 * mineral->lower.solidVolumeCubicMetersPerKilogram;
    const double mixtureEnergy = 0.3 * energy + 0.7 * mineral->lower.specificInternalEnergyJoulesPerKilogram;
    checkShell(failures, pressurePascals, temperatureKelvin, 0.3, 1 / mixtureVolume, mixtureEnergy);
}
} // namespace derivean::simulation::test
