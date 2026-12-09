#pragma once

#include "mixture-radial-cooling/constant/ReferenceSettledCooling.hpp"
#include "settling-enthalpy/constant/ReferenceCoupledSettling.hpp"

namespace derivean::simulation::settlingInterface {

inline constexpr auto referenceInterfaceMixture = [] {
    auto configuration = settlingEnthalpy::referenceCoupledSettling;
    // Both layers start on the liquid side of the dispersed component's fusion threshold.
    configuration.initialInnerTemperatureKelvin = configuration.dispersedEnthalpy.fusion.liquidusKelvin;
    configuration.initialOuterTemperatureKelvin = configuration.initialInnerTemperatureKelvin;
    // Monteux, Qaddah & Andrault (2023), Table 1, upper tested liquid viscosity.
    // The slower reference leaves both cooling and settling observable at the interface.
    configuration.sphere.material.carrierDynamicViscosityPascalSeconds = 10.0;
    return configuration;
}();
inline constexpr double referenceInterfaceConductivityWattsPerMeterKelvin =
    mixtureRadialCooling::referenceMixtureConductivityWattsPerMeterKelvin;
inline constexpr double referenceInterfaceEmissivity = mixtureRadialCooling::referenceMixtureEmissivity;

} // namespace derivean::simulation::settlingInterface
