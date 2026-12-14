#include "SimulationTestSupport.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "hydrostatic/fn/Radial.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <array>
#include <cmath>
#include <format>
#include <numbers>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {
constexpr auto occupied = thermodynamics::EvaluationPurpose::occupiedVolume;

void checkTransition(int& failures, const thermodynamics::ComponentLaw& law, double pressure, std::size_t boundary) {
    const auto range = law.temperatureRange(pressure, occupied).value();
    const double temperature = range.transitionTemperaturesKelvin.at(boundary);
    const auto phases = law.evaluate(pressure, temperature, occupied).value();
    const auto& lower = phases.lower;
    const auto& upper = phases.upper.value();
    const double fraction = (lower.liquidMassFraction + upper.liquidMassFraction) / 2;
    const double energy =
        (lower.specificInternalEnergyJoulesPerKilogram + upper.specificInternalEnergyJoulesPerKilogram) / 2;
    const double density = 2 / (lower.solidVolumeCubicMetersPerKilogram + lower.liquidVolumeCubicMetersPerKilogram +
                                upper.solidVolumeCubicMetersPerKilogram + upper.liquidVolumeCubicMetersPerKilogram);
    constexpr double gravityConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    constexpr double circle = std::numbers::pi;
    const double central = pressure / (1 - std::pow(0.5, 2. / 3));
    const double radius = std::sqrt(3 * central / (2 * circle * gravityConstant * density * density));
    const double mass = 4 * circle / 3 * density * radius * radius * radius;
    constexpr double tolerance = 1.e-12;
    for (double estimate : {1., 0.1 * central, 0.99 * central, central, 1.01 * central, 10 * central}) {
        for (bool prescribeEnergy : {true, false}) {
            if (!prescribeEnergy && fraction == 0) {
                continue;
            }
            hydrostatic::RadialInput input{{{law.component, mass}},
                                           {{1, 1, {{law.component, 1}}, temperature}},
                                           hydrostatic::evaluateMaterial,
                                           estimate,
                                           128,
                                           tolerance};
            auto& layer = input.layers.front();
            if (prescribeEnergy) {
                layer.specificInternalEnergyJoulesPerKilogram = energy;
            } else {
                layer.liquidMassFractions = {{law.component, fraction}};
            }
            auto solution = hydrostatic::solveRadial(input);
            const auto description = std::format(
                "Component {} at {} Pa, {} K, estimate {} Pa, {}", law.component, pressure, temperature, estimate,
                prescribeEnergy ? std::format("{} J/kg", energy) : std::format("liquid fraction {}", fraction));
            requireSimulationCondition(failures, solution.has_value(),
                                       solution ? description.c_str()
                                                : (description + " failed with " + solution.error().reason).c_str());
            if (solution) {
                requireSimulationNear(failures, description.c_str(), solution->shells.front().pressurePascals, pressure,
                                      pressure * tolerance, "Pa");
                requireSimulationNear(failures, description.c_str(), solution->radiusMeters, radius, radius * tolerance,
                                      "m");
                requireSimulationNear(failures, description.c_str(), solution->internalEnergyJoules / mass, energy,
                                      std::abs(energy) * tolerance, "J/kg");
            }
        }
    }
}

void checkMultiplePressures(int& failures) {
    constexpr std::array components{world::ComponentMass{thermodynamics::ironComponent, 1}};
    const auto law = thermodynamics::ironLaw();
    constexpr double pressure = 2.e9;
    const double temperature = law.temperatureRange(pressure, occupied).value().transitionTemperaturesKelvin.front();
    const auto phases = law.evaluate(pressure, temperature, occupied).value();
    const double energy = (phases.lower.specificInternalEnergyJoulesPerKilogram +
                           phases.upper.value().specificInternalEnergyJoulesPerKilogram) /
                          2;
    for (double multiplier : {0.99, 1., 1.01}) {
        const hydrostatic::MaterialRequest request{components, 0.5, pressure * multiplier, temperature, {{}, energy}};
        const auto result = hydrostatic::evaluateMaterial(request);
        requireSimulationCondition(
            failures, !result && result.error().failure == thermodynamics::ThermodynamicFailure::ambiguousState,
            std::format("Fe at {} K, {} J/kg and trial {} Pa fits both 2 and 10.55 GPa", temperature, energy,
                        request.pressurePascals)
                .c_str());
    }
}

void checkTurningPoint(int& failures) {
    constexpr std::array components{world::ComponentMass{thermodynamics::forsteriteComponent, 1.8304312490246627e24}};
    const auto law = thermodynamics::forsteriteLaw();
    constexpr double pressure = 15.e9;
    const double temperature = law.temperatureRange(pressure, occupied).value().transitionTemperaturesKelvin.at(1);
    const auto phases = law.evaluate(pressure, temperature, occupied).value();
    const double fraction = phases.upper.value().liquidMassFraction / 2;
    const std::array fractions{thermodynamics::LiquidMassFraction{law.component, fraction}};
    hydrostatic::MaterialRequest request{components, 0.5, pressure, temperature, {fractions}};
    const auto reference = hydrostatic::evaluateMaterialState(request).value();
    for (double multiplier : {0.99, 1., 1.01}) {
        request.pressurePascals = pressure * multiplier;
        request.constraints.internalEnergyJoules.reset();
        const auto unresolved = hydrostatic::evaluateMaterial(request);
        requireSimulationCondition(
            failures, !unresolved && unresolved.error().failure == thermodynamics::ThermodynamicFailure::ambiguousState,
            "Mg2SiO4 partial melt at 15 GPa admits more than one pressure with a fixed liquid fraction alone");
        request.constraints.internalEnergyJoules = reference.internalEnergyJoules;
        const auto result = hydrostatic::evaluateMaterial(request);
        const auto description = std::format("Mg2SiO4 under {} Pa trial with liquid fraction {} and {} J",
                                             request.pressurePascals, fraction, reference.internalEnergyJoules);
        requireSimulationCondition(failures, result.has_value(), description.c_str());
        if (result) {
            requireSimulationNear(failures, description.c_str(),
                                  result->pressurePascals.value_or(request.pressurePascals), pressure,
                                  1.e-12 * pressure, "Pa");
        }
    }
}

void checkRoundedCrossing(int& failures) {
    constexpr std::array components{world::ComponentMass{thermodynamics::ironComponent, 1.e23}};
    constexpr std::array fractions{thermodynamics::LiquidMassFraction{thermodynamics::ironComponent, 0.5}};
    constexpr double pressure = 1.e6;
    const auto law = thermodynamics::ironLaw();
    const double temperature = law.temperatureRange(pressure, occupied).value().transitionTemperaturesKelvin.back();
    hydrostatic::MaterialRequest request{components, 0.5, pressure, temperature, {fractions}};
    request.constraints.internalEnergyJoules = hydrostatic::evaluateMaterialState(request).value().internalEnergyJoules;
    request.pressurePascals = 999999.9997459999;
    const auto response = hydrostatic::evaluateMaterial(request);
    requireSimulationCondition(failures, response.has_value(),
                               "Redundant energy and 50% liquid Fe at 1 MPa survive rounding on the melting curve");
    if (response) {
        request.pressurePascals = response->pressurePascals.value_or(request.pressurePascals);
        requireSimulationCondition(failures, hydrostatic::evaluateMaterialState(request).has_value(),
                                   "The returned pressure must satisfy both original Fe constraints in S04");
    }
}
} // namespace

void checkHydrostaticTransitions(int& failures) {
    checkTransition(failures, thermodynamics::ironLaw(), 1.e9, 0);
    checkTransition(failures, thermodynamics::ironLaw(), 1.e9, 1);
    checkTransition(failures, thermodynamics::ironLaw(), 1.e10, 2);
    checkTransition(failures, thermodynamics::forsteriteLaw(), 10.e9, 0);
    checkTransition(failures, thermodynamics::forsteriteLaw(), 24.e9, 0);
    checkRoundedCrossing(failures);
    checkMultiplePressures(failures);
    checkTurningPoint(failures);
}
} // namespace derivean::simulation::test
