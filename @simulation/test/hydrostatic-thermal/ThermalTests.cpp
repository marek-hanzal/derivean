#include "hydrostatic-thermal/ThermalComparison.hpp"

namespace derivean::simulation::test {
namespace hydrostaticReference {
namespace {
void checkInventories(int& failures, Profile profile, const hydrostatic::RadialSolution& solution) {
    const auto iron = thermodynamics::ironLaw();
    const auto mineral = thermodynamics::forsteriteLaw();
    const auto temperature = temperatureKelvin(profile);
    const bool layered = profile == Profile::layered;
    const auto inputs =
        std::format("1e22 kg, {} K, {} shells, layered={}", temperature, solution.shells.size(), layered);
    double metalMass = 0;
    double mineralMass = 0;
    double totalVolume = 0;
    double totalEnergy = 0;
    double enclosed = 0;
    for (const auto& shell : solution.shells) {
        const auto location = std::format("{} at q=[{},{}], {} Pa", inputs, shell.innerMassFraction,
                                          shell.outerMassFraction, shell.pressurePascals);
        requireSimulationCondition(failures,
                                   shell.innerMassFraction == enclosed && shell.outerMassFraction > enclosed &&
                                       shell.innerPressurePascals > shell.pressurePascals &&
                                       shell.pressurePascals > shell.outerPressurePascals &&
                                       shell.temperatureKelvin == temperature,
                                   location.c_str());
        const bool mixture = layered && enclosed >= 0.5;
        const double mass = massKilograms * (shell.outerMassFraction - enclosed);
        const double expectedMetal = mixture ? 0.3 * mass : mass;
        const double expectedMineral = mixture ? 0.7 * mass : 0;
        requireSimulationCondition(failures,
                                   shell.components.size() == (mixture ? 2 : 1) &&
                                       shell.components.front().component == iron.component &&
                                       (!mixture || shell.components.back().component == mineral.component),
                                   (location + " component keys").c_str());
        const double metal = shell.components.at(0).kilograms;
        const double silicate = mixture ? shell.components.at(1).kilograms : 0;
        requireSimulationNear(failures, location.c_str(), metal, expectedMetal, 1.e-14 * expectedMetal, "kg Fe");
        if (mixture) {
            requireSimulationNear(failures, location.c_str(), silicate, expectedMineral, 1.e-14 * expectedMineral,
                                  "kg Mg2SiO4");
        }
        const auto [metalVolume, metalEnergy] = specificProperties(iron, shell.pressurePascals, temperature);
        double volume = expectedMetal * metalVolume;
        double energy = expectedMetal * metalEnergy;
        if (mixture) {
            const auto [mineralVolume, mineralEnergy] = specificProperties(mineral, shell.pressurePascals, temperature);
            volume += expectedMineral * mineralVolume;
            energy += expectedMineral * mineralEnergy;
        }
        requireSimulationNear(failures, location.c_str(), shell.volumeCubicMeters, volume, 1.e-14 * volume, "m^3");
        requireSimulationNear(failures, location.c_str(), shell.internalEnergyJoules, energy, 1.e-14 * std::abs(energy),
                              "J");
        enclosed = shell.outerMassFraction;
        metalMass += metal;
        mineralMass += silicate;
        totalVolume += volume;
        totalEnergy += energy;
    }
    requireSimulationNear(failures, inputs.c_str(), metalMass, layered ? 6.5e21 : massKilograms, 1.e8, "kg Fe");
    if (layered) {
        requireSimulationNear(failures, inputs.c_str(), mineralMass, 3.5e21, 3.5e7, "kg Mg2SiO4");
    }
    requireSimulationNear(failures, inputs.c_str(), solution.volumeCubicMeters, totalVolume, 1.e-14 * totalVolume,
                          "m^3");
    requireSimulationNear(failures, inputs.c_str(), solution.internalEnergyJoules, totalEnergy,
                          1.e-14 * std::abs(totalEnergy), "J");
    requireSimulationCondition(failures,
                               enclosed == 1 && solution.shells.back().outerPressurePascals == 0 &&
                                   solution.diagnostics.maximumRelativeBalanceError <= 1.e-12 &&
                                   solution.diagnostics.maximumRelativePressureError <= 1.e-12,
                               (inputs + " all mass, unloaded surface and both residuals within 1e-12").c_str());
}
} // namespace
} // namespace hydrostaticReference

int runHydrostaticThermalTests() {
    using namespace hydrostaticReference;
    int failures = 0;
    const auto cold = integrateProfile(Profile::solidIron, 128);
    const auto hot = integrateProfile(Profile::liquidIron, 128);
    const auto composite = integrateProfile(Profile::layered, 128);
    for (std::size_t count : {4U, 16U}) {
        const auto exercise = [&](Profile profile, const ShootingResult& reference) {
            auto result = controlSolution(thermalInput(profile, count));
            requireSimulationCondition(failures, result.shells.size() == count, "Requested shell count");
            checkInventories(failures, profile, result);
            compareProfile(failures, profile, result, reference);
            return result;
        };
        const auto solid = exercise(Profile::solidIron, cold);
        const auto liquid = exercise(Profile::liquidIron, hot);
        checkHeating(failures, solid, liquid, cold, hot);
        exercise(Profile::layered, composite);
    }
    return failures;
}
} // namespace derivean::simulation::test
