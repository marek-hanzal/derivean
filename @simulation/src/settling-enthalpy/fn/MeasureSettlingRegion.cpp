#include "settling-enthalpy/fn/MeasureSettlingRegion.hpp"

#include "gravity/fn/ComputeShellGravitationalEnergy.hpp"
#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"
#include "settling-enthalpy/fn/EquilibrateSettlingShell.hpp"

#include <numbers>

namespace derivean::simulation::settlingEnthalpy {

CoupledShellReading readSettlingShell(
    const CoupledSettlingConfiguration& configuration, const SettlingThermalShell& shell,
    double volumeCubicMeters, double innerRadiusMeters, double outerRadiusMeters
) noexcept {
    const auto constituents = shellConstituents(configuration, shell.dispersedVolumeFraction, volumeCubicMeters);
    const double temperature = shell.equilibrium.temperatureKelvin;
    const double meltFraction = shell.equilibrium.isothermalMeltFraction;
    return {innerRadiusMeters, outerRadiusMeters, constituents[0].massKilograms, constituents[1].massKilograms,
        temperature,
        materialEnthalpy::equilibriumMeltFraction(constituents[0].enthalpy, temperature, meltFraction),
        materialEnthalpy::equilibriumMeltFraction(constituents[1].enthalpy, temperature, meltFraction),
        shell.thermalEnthalpyJoules, shell.depositedHeatJoules};
}

SettlingInventory measureSettlingRegion(
    const CoupledSettlingConfiguration& configuration, std::span<const SettlingThermalShell> shells,
    std::span<const double> radiiMeters, double volumeCubicMeters, double fixedInteriorMassKilograms
) noexcept {
    SettlingInventory inventory;
    double radiusMoment = 0.0;
    double enclosedMass = fixedInteriorMassKilograms;
    for (std::size_t shellIndex = 0; shellIndex < shells.size(); ++shellIndex) {
        const auto& shell = shells[shellIndex];
        const auto constituents = shellConstituents(configuration, shell.dispersedVolumeFraction, volumeCubicMeters);
        const double inner = radiiMeters[shellIndex];
        const double outer = radiiMeters[shellIndex + 1U];
        const double shellMass = constituents[0].massKilograms + constituents[1].massKilograms;
        const double meanRadius = std::numbers::pi / volumeCubicMeters * (outer - inner) * (outer + inner) *
            (outer * outer + inner * inner);
        radiusMoment += constituents[0].massKilograms * meanRadius;
        inventory.dispersedMassKilograms += constituents[0].massKilograms;
        inventory.carrierMassKilograms += constituents[1].massKilograms;
        inventory.gravitationalEnergyJoules += gravity::computeShellGravitationalEnergyJoules(
            inner, outer, shellMass / volumeCubicMeters, enclosedMass);
        inventory.thermalEnthalpyJoules += shell.thermalEnthalpyJoules;
        inventory.depositedHeatJoules += shell.depositedHeatJoules;
        enclosedMass += shellMass;
    }
    if (inventory.dispersedMassKilograms > 0.0) {
        inventory.meanDispersedRadiusMeters = radiusMoment / inventory.dispersedMassKilograms;
    }
    return inventory;
}

} // namespace derivean::simulation::settlingEnthalpy
