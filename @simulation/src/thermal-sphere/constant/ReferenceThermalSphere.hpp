#pragma once

#include "phase-change/constant/DryPeridotitePhaseChange.hpp"
#include "thermal-convection/constant/ReferenceSilicateConvection.hpp"
#include "thermal-sphere/schema/ThermalSphereProperties.hpp"

namespace derivean::simulation::thermalSphere {

// Controlled hot silicate sphere with a uniform temperature. See the uniform thermal
// reservoir in docs/architecture.md for the model assumptions and docs/credits.md for sources.
inline constexpr ThermalSphereProperties referenceThermalSphere{
    .radiusMeters = 6'371'000.0,                         // GRS 80 volume-equivalent radius, rounded to the nearest kilometre.
    .densityKilogramsPerCubicMeter = 3'000.0,             // Monteux, Qaddah & Andrault (2023), Table 1, melt density.
    .specificHeatCapacityJoulesPerKilogramKelvin = 1'000.0, // Same table, specific heat capacity.
    .initialTemperatureKelvin = 4'000.0,                  // Their hot reference temperature at the reservoir's top boundary.
    .emissivity = 1.0,                                  // Ideal blackbody limit of the Stefan–Boltzmann law.
    .thermalConductivityWattsPerMeterKelvin = 5.0,       // Monteux, Qaddah & Andrault (2023), Table 1.
    .phaseChange = phaseChange::dryPeridotitePhaseChange,
    .convection = thermalConvection::referenceSilicateConvection,
};

} // namespace derivean::simulation::thermalSphere
