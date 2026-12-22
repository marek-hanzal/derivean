#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::columnAtmosphere {

ColumnCrustThermalCapacity computeColumnCrustThermalCapacity(const planetColumns::PlanetColumns& columns,
                                                             std::size_t columnIndex) noexcept {
    const double basaltMass = columns.basaltMassKilograms[columnIndex];
    const double felsicMass = columns.felsicMassKilograms[columnIndex];
    const double surfaceIronMass = columns.surfaceIronMassKilograms[columnIndex];
    const double crustMass = basaltMass + felsicMass + surfaceIronMass;
    if (!(crustMass > 0.0)) {
        return {};
    }
    const double felsicFraction = std::clamp(felsicMass / crustMass, 0.0, 1.0);
    const double ironFraction = std::clamp(surfaceIronMass / crustMass, 0.0, 1.0);
    const auto phase = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
    const double crustTemperature = columns.crustTemperatureKelvin[columnIndex];
    const double meltingSpan = std::max(phase.liquidusTemperatureKelvin - phase.solidusTemperatureKelvin, 1.0);
    const double effectiveSpecificHeat =
        (crustTemperature > phase.solidusTemperatureKelvin && crustTemperature < phase.liquidusTemperatureKelvin)
            ? (phase.specificHeatJoulesPerKilogramKelvin + phase.latentHeatJoulesPerKilogram / meltingSpan)
            : phase.specificHeatJoulesPerKilogramKelvin;
    return ColumnCrustThermalCapacity{
        .heatCapacityJoulesPerKelvin = crustMass * effectiveSpecificHeat,
        .minimumRetainedEnergyJoules = crustMass * phase.specificHeatJoulesPerKilogramKelvin *
                                       material::cosmicMicrowaveBackgroundTemperatureKelvin,
    };
}

void refreshColumnCrustTemperatureAfterEnergyTransfer(planetColumns::PlanetColumns& columns, std::size_t columnIndex,
                                                      double previousCrustTemperatureKelvin) noexcept {
    const double crustMass = columns.basaltMassKilograms[columnIndex] + columns.felsicMassKilograms[columnIndex] +
                             columns.surfaceIronMassKilograms[columnIndex];
    if (!(crustMass > 0.0)) {
        return;
    }
    const double felsicFraction = std::clamp(columns.felsicMassKilograms[columnIndex] / crustMass, 0.0, 1.0);
    const double ironFraction = std::clamp(columns.surfaceIronMassKilograms[columnIndex] / crustMass, 0.0, 1.0);
    const auto phase = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
    const auto inverted = planetColumns::invertCrustSpecificEnthalpyWithProperties(
        columns.crustInternalEnergyJoules[columnIndex] / crustMass, phase);
    columns.crustTemperatureKelvin[columnIndex] = inverted.temperatureKelvin;
    columns.surfaceLiquidFraction[columnIndex] = inverted.liquidFraction;
    // Couple surface skin temperature directly to surface atmospheric phase/sensible enthalpy exchange even on solid
    // crust (phi == 0) so condensing steam and silicate rain genuinely buffer surfaceTemperatureKelvin along their
    // Clausius-Clapeyron saturation curves instead of dumping latent heat silently into deep solid crust.
    const double deltaTemperature = inverted.temperatureKelvin - previousCrustTemperatureKelvin;
    columns.surfaceTemperatureKelvin[columnIndex] =
        std::max(material::cosmicMicrowaveBackgroundTemperatureKelvin,
                 columns.surfaceTemperatureKelvin[columnIndex] + deltaTemperature);
}

double computeAvailableColumnCrustWithdrawalJoules(const planetColumns::PlanetColumns& columns, std::size_t columnIndex,
                                                   const ColumnCrustThermalCapacity& columnCapacity) noexcept {
    if (!(columnCapacity.heatCapacityJoulesPerKelvin > 0.0)) {
        return 0.0;
    }
    return std::max(0.0, columns.crustInternalEnergyJoules[columnIndex] - columnCapacity.minimumRetainedEnergyJoules);
}

void refreshColumnMantleTemperatureAfterEnergyTransfer(planetColumns::PlanetColumns& columns,
                                                       std::size_t columnIndex) noexcept {
    const double mantleMass = columns.mantleMassKilograms[columnIndex];
    if (mantleMass > 0.0) {
        columns.mantleTemperatureKelvin[columnIndex] =
            std::max(1.0, planetColumns::invertMantleSpecificEnthalpy(columns.mantleInternalEnergyJoules[columnIndex] /
                                                                      mantleMass)
                              .temperatureKelvin);
    }
}

} // namespace derivean::simulation::columnAtmosphere
