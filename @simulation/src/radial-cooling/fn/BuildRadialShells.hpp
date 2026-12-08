#pragma once

#include "radial-cooling/schema/RadialThermalShell.hpp"
#include "thermal-sphere/schema/ThermalSphereProperties.hpp"

#include <vector>

namespace derivean::simulation::radialCooling {

[[nodiscard]] std::vector<RadialThermalShell> buildRadialShells(
    const thermalSphere::ThermalSphereProperties& sphere,
    double firstShellThicknessMeters,
    double shellGrowth
);

} // namespace derivean::simulation::radialCooling
