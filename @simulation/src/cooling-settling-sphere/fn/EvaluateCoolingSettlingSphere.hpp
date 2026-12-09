#pragma once

#include "cooling-settling-sphere/schema/CoupledSphereState.hpp"
#include "settling-enthalpy/schema/CoupledSettlingConfiguration.hpp"
#include "thermal-convection/schema/ThermalConvectionProperties.hpp"

#include <cstdint>
#include <optional>
#include <stop_token>

namespace derivean::simulation::coolingSettlingSphere {

// A uniform composition and temperature initialize a sphere with fixed constituent inventories.
[[nodiscard]] std::optional<CoupledSphereState> evaluateCoolingSettlingSphere(
    settlingEnthalpy::CoupledSettlingConfiguration configuration, double elapsedSeconds,
    double conductivityWattsPerMeterKelvin, double emissivity, std::uint32_t samplesPerDoubling = 16U, std::stop_token stop = {},
    std::optional<thermalConvection::ThermalConvectionProperties> convection = {}
);

} // namespace derivean::simulation::coolingSettlingSphere
