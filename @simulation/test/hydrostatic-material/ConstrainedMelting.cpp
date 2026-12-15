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
    constexpr double gravityConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    constexpr double circle = std::numbers::pi;
    const double centralPressure = pressurePascals / (1.0 - std::pow(0.5, 2.0 / 3.0));
    const double radiusMeters = std::sqrt(3.0 * centralPressure / (2.0 * circle * gravityConstant * density * density));
    const double massKilograms = 4.0 * circle / 3.0 * density * radiusMeters * radiusMeters * radiusMeters;
    constexpr double tolerance = 1.e-12;
    for (double multiplier : {0.99, 1.01}) {
        hydrostatic::RadialInput input{{{ironComponent, ironFraction * massKilograms}},
                                       {{1, 1, {{ironComponent, ironFraction}}, temperatureKelvin}},
                                       hydrostatic::evaluateMaterial,
                                       centralPressure * multiplier,
                                       128,
                                       tolerance};
        auto& layer = input.layers.front();
        if (ironFraction < 1.0) {
            using thermodynamics::forsteriteComponent;
            input.inventory.push_back({forsteriteComponent, (1.0 - ironFraction) * massKilograms});
            layer.components.push_back({forsteriteComponent, 1.0 - ironFraction});
        }
        const auto description = std::format("{} kg with Fe fraction {} at {} K, estimate {} Pa", massKilograms,
                                             ironFraction, temperatureKelvin, input.initialCentralPressurePascals);
        const auto solved = hydrostatic::solveRadial(input);
        requireSimulationCondition(failures, solved.has_value(),
                                   solved ? description.c_str()
                                          : (description + " failed with " + solved.error().reason).c_str());
        if (solved) {
            const auto& shell = solved->shells.at(0);
            const auto state = hydrostatic::evaluateMaterialState(
                {shell.components, 0.5, shell.pressurePascals, temperatureKelvin, {}});
            if (!state) {
                throw std::runtime_error(description + " failed with " + state.error().reason);
            }
            requireSimulationNear(failures, description.c_str(),
                                  state->components.at(0).liquidMassKilograms / (ironFraction * massKilograms), 0.5,
                                  16.0 * tolerance, "Fe liquid mass fraction");
            requireSimulationNear(failures, description.c_str(), shell.pressurePascals, pressurePascals,
                                  16.0 * tolerance * pressurePascals, "Pa at half mass");
            requireSimulationNear(failures, description.c_str(), solved->centralPressurePascals, centralPressure,
                                  16.0 * tolerance * centralPressure, "Pa at center");
            requireSimulationNear(failures, description.c_str(), solved->radiusMeters, radiusMeters,
                                  16.0 * tolerance * radiusMeters, "m");
            requireSimulationNear(failures, description.c_str(), solved->internalEnergyJoules / massKilograms, energy,
                                  16.0 * tolerance * energy, "J/kg");
        }
    }
}
} // namespace

void checkHydrostaticCoexistence(int& failures, double pressurePascals, double temperatureKelvin) {
    const auto ironState = thermodynamics::ironLaw().evaluate(pressurePascals, temperatureKelvin,
                                                              thermodynamics::EvaluationPurpose::occupiedVolume);
    if (!ironState) {
        throw std::runtime_error("Expected Fe partial-melt state for the single shell control");
    }
    const double ironVolume =
        ironState->lower.solidVolumeCubicMetersPerKilogram + ironState->lower.liquidVolumeCubicMetersPerKilogram;
    const double ironEnergy = ironState->lower.specificInternalEnergyJoulesPerKilogram;
    checkShell(failures, pressurePascals, temperatureKelvin, 1.0, 1.0 / ironVolume, ironEnergy);

    const auto mineral = thermodynamics::forsteriteLaw().evaluate(pressurePascals, temperatureKelvin,
                                                                  thermodynamics::EvaluationPurpose::occupiedVolume);
    if (!mineral) {
        throw std::runtime_error("Expected Mg2SiO4 state at the Fe melting midpoint");
    }
    const double mineralVolume =
        mineral->lower.solidVolumeCubicMetersPerKilogram + mineral->lower.liquidVolumeCubicMetersPerKilogram;
    const double mixtureVolume = 0.3 * ironVolume + 0.7 * mineralVolume;
    const double mixtureEnergy = 0.3 * ironEnergy + 0.7 * mineral->lower.specificInternalEnergyJoulesPerKilogram;
    checkShell(failures, pressurePascals, temperatureKelvin, 0.3, 1.0 / mixtureVolume, mixtureEnergy);
}
} // namespace derivean::simulation::test
