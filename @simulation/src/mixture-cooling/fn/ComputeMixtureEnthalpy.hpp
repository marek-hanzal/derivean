#pragma once

#include "material-enthalpy/fn/ComputeMaterialEnthalpy.hpp"
#include "mixture-cooling/schema/MixtureConstituent.hpp"
#include "mixture-cooling/schema/MixtureEquilibrium.hpp"

#include <span>

namespace derivean::simulation::mixtureCooling {

[[nodiscard]] inline double computeConstituentSpecificEnthalpyJoulesPerKilogram(
    const materialEnthalpy::MaterialEnthalpyProperties& material, MixtureEquilibrium equilibrium,
    double referenceTemperatureKelvin) noexcept {
    const double meltFraction = materialEnthalpy::equilibriumMeltFraction(material, equilibrium.temperatureKelvin,
                                                                          equilibrium.isothermalMeltFraction);
    return materialEnthalpy::computeMaterialSensibleEnthalpyJoulesPerKilogram(material, equilibrium.temperatureKelvin,
                                                                              referenceTemperatureKelvin) +
           materialEnthalpy::computeMaterialLatentEnthalpyJoulesPerKilogram(material, meltFraction);
}

[[nodiscard]] inline double computeMixtureEnthalpyJoules(std::span<const MixtureConstituent> constituents,
                                                         MixtureEquilibrium equilibrium,
                                                         double referenceTemperatureKelvin) noexcept {
    double enthalpy = 0.0;
    for (const auto& constituent : constituents) {
        enthalpy += constituent.massKilograms * computeConstituentSpecificEnthalpyJoulesPerKilogram(
                                                    constituent.enthalpy, equilibrium, referenceTemperatureKelvin);
    }
    return enthalpy;
}

} // namespace derivean::simulation::mixtureCooling
