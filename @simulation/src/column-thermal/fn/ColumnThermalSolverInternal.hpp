#pragma once

#include "column-thermal/schema/CoupledColumnConductances.hpp"
#include "column-thermal/schema/ImplicitTwoNodeParameters.hpp"
#include "column-thermal/schema/ImplicitTwoNodeResult.hpp"

namespace derivean::simulation::columnThermal::detail {

[[nodiscard]] CoupledColumnConductances evaluateCoupledColumnThermalConductances(
    const ImplicitTwoNodeParameters& parameters, double crustMeltMobility, double mantleMeltMobility,
    double referenceCrustTemperatureKelvin, double referenceMantleTemperatureKelvin,
    double crustSpecificHeatCapacityJoulesPerKilogramKelvin, double mantleSpecificHeatCapacityJoulesPerKilogramKelvin,
    double effectiveEmissivity, double totalDownwellingFluxWattsPerSquareMeter) noexcept;

[[nodiscard]] ImplicitTwoNodeResult solveImplicitTwoNodeFixedMobility(
    double initialMantleEnergyJoules, double initialCrustEnergyJoules, double crustMeltMobility,
    double mantleMeltMobility, double referenceCrustTemperatureKelvin, double referenceMantleTemperatureKelvin,
    const ImplicitTwoNodeParameters& parameters) noexcept;

} // namespace derivean::simulation::columnThermal::detail
