#pragma once

#include "radial-cooling/schema/RadialThermalShell.hpp"
#include "thermal-sphere/schema/ThermalSphereProperties.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::radialCooling {

// Updates the shell temperatures and returns the temperature of the radiating surface.
[[nodiscard]] std::optional<double> advanceRadialCooling(
    std::span<RadialThermalShell> shells,
    const thermalSphere::ThermalSphereProperties& sphere,
    double stepSeconds
) noexcept;

} // namespace derivean::simulation::radialCooling
