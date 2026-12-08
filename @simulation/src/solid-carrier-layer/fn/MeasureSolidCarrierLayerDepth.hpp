#pragma once

#include "material-enthalpy/schema/MaterialEnthalpyProperties.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"

#include <span>

namespace derivean::simulation::solidCarrierLayer {

// Shells run from the surface to the center.
[[nodiscard]] double measureSolidCarrierLayerDepthMeters(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells,
    const materialEnthalpy::MaterialEnthalpyProperties& carrier, double surfaceTemperatureKelvin, double radiusMeters
) noexcept;

} // namespace derivean::simulation::solidCarrierLayer
