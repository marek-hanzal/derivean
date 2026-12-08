#pragma once

#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"

namespace derivean::simulation::mixtureRadialCooling {

// A reproducible handoff from the existing +100 d settling control.
inline constexpr double referenceSettlingSnapshotAgeSeconds = 100.0 * 24.0 * 60.0 * 60.0;
// The silicate carrier sets the effective conductance in this comparison.
inline constexpr double referenceMixtureConductivityWattsPerMeterKelvin =
    thermalSphere::referenceThermalSphere.thermalConductivityWattsPerMeterKelvin;
inline constexpr double referenceMixtureEmissivity = thermalSphere::referenceThermalSphere.emissivity;

} // namespace derivean::simulation::mixtureRadialCooling
