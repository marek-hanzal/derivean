#pragma once

#include "radial-cooling/schema/RadialThermalShell.hpp"
#include "thermal-sphere/schema/ThermalSphereProperties.hpp"

#include <span>

namespace derivean::simulation::radialCooling {

// Derives one transport coefficient per interface from the last confirmed thermal profile.
void prepareRadialConvection(
    std::span<RadialThermalShell> shells,
    const thermalSphere::ThermalSphereProperties& sphere,
    double surfaceTemperatureKelvin
) noexcept;

} // namespace derivean::simulation::radialCooling
