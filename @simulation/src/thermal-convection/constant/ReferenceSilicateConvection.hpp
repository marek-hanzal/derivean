#pragma once

#include "thermal-convection/schema/ThermalConvectionProperties.hpp"

namespace derivean::simulation::thermalConvection {

// Monteux, Qaddah & Andrault (2023), Table 1, §§2.1 and 3.3. The reference viscosity is
// the logarithmic midpoint of their 0.1–10 Pa s range and a value they also simulated.
inline constexpr ThermalConvectionProperties referenceSilicateConvection{
    .volumetricThermalExpansionPerKelvin = 1.0e-5,
    .meltDynamicViscosityPascalSeconds = 1.0,
    .maximumMobileSolidFraction = 0.60,
};

} // namespace derivean::simulation::thermalConvection
