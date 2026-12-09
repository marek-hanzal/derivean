#pragma once

#include "radial-cooling/schema/RadialThermalShell.hpp"
#include "thermal-sphere/schema/ThermalSphereProperties.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::thermalColumn {

// Updates a vertical stack with prepared face conductances and returns its radiating boundary temperature.
[[nodiscard]] std::optional<double> advanceThermalColumn(
    std::span<radialCooling::RadialThermalShell> shells,
    const thermalSphere::ThermalSphereProperties& sphere,
    double surfaceResistanceSquareMeterKelvinsPerWatt,
    double stepSeconds
) noexcept;

} // namespace derivean::simulation::thermalColumn
