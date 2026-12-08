#pragma once

#include "thermal-sphere/schema/SphericalThermalReservoir.hpp"
#include "thermal-sphere/schema/ThermalSphereProperties.hpp"

namespace derivean::simulation::thermalSphere {

// A sphere with positive radius, density and specific heat has one well-mixed thermal state.
[[nodiscard]] SphericalThermalReservoir buildSphericalThermalReservoir(
    const ThermalSphereProperties& properties
) noexcept;

} // namespace derivean::simulation::thermalSphere
