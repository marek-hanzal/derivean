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
#include <numeric>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {
constexpr auto occupied = thermodynamics::EvaluationPurpose::occupiedVolume;

void checkMeltingBandShell(int& failures, const thermodynamics::ComponentLaw& law, double pressure) {
    const auto range = law.temperatureRange(pressure, occupied).value();
    requireSimulationCondition(failures, range.transitionTemperaturesKelvin.size() == 2,
                               "Smooth melting band exposes solidus and liquidus");
    const double temperature =
        std::midpoint(range.transitionTemperaturesKelvin.front(), range.transitionTemperaturesKelvin.back());
    const auto phases = law.evaluate(pressure, temperature, occupied).value();
    const auto& equilibrium = phases.lower;
    const double specificVolume =
        equilibrium.solidVolumeCubicMetersPerKilogram + equilibrium.liquidVolumeCubicMetersPerKilogram;
    const double density = 1.0 / specificVolume;
    const double energy = equilibrium.specificInternalEnergyJoulesPerKilogram;
    constexpr double gravityConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    constexpr double circle = std::numbers::pi;
    const double central = pressure / (1.0 - std::pow(0.5, 2.0 / 3.0));
    const double radius = std::sqrt(3.0 * central / (2.0 * circle * gravityConstant * density * density));
    const double mass = 4.0 * circle / 3.0 * density * radius * radius * radius;
    constexpr double tolerance = 1.e-12;
    for (double estimate : {1.0, 0.1 * central, 0.99 * central, central, 1.01 * central, 10.0 * central}) {
        hydrostatic::RadialInput input{{{law.component, mass}},
                                       {{1, 1, {{law.component, 1.0}}, temperature}},
                                       hydrostatic::evaluateMaterial,
                                       estimate,
                                       128,
                                       tolerance};
        auto solution = hydrostatic::solveRadial(input);
        const auto description = std::format("Component {} melting band at {} Pa, {} K, estimate {} Pa", law.component,
                                             pressure, temperature, estimate);
        requireSimulationCondition(failures, solution.has_value(),
                                   solution ? description.c_str()
                                            : (description + " failed with " + solution.error().reason).c_str());
        if (solution) {
            requireSimulationNear(failures, description.c_str(), solution->shells.front().pressurePascals, pressure,
                                  16.0 * pressure * tolerance, "Pa");
            requireSimulationNear(failures, description.c_str(), solution->radiusMeters, radius,
                                  16.0 * radius * tolerance, "m");
            requireSimulationNear(failures, description.c_str(), solution->internalEnergyJoules / mass, energy,
                                  16.0 * std::abs(energy) * tolerance, "J/kg");
        }
    }
}
} // namespace

void checkHydrostaticTransitions(int& failures) {
    checkMeltingBandShell(failures, thermodynamics::ironLaw(), 1.e9);
    checkMeltingBandShell(failures, thermodynamics::ironLaw(), 10.e9);
    checkMeltingBandShell(failures, thermodynamics::forsteriteLaw(), 10.e9);
    checkMeltingBandShell(failures, thermodynamics::forsteriteLaw(), 50.e9);
}
} // namespace derivean::simulation::test
