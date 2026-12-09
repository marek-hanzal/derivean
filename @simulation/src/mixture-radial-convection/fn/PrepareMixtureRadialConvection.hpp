#pragma once

#include "cooling-settling-sphere/schema/CoupledSphereFace.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "settling-enthalpy/schema/CoupledSettlingConfiguration.hpp"
#include "thermal-convection/schema/ThermalConvectionProperties.hpp"

#include <span>

namespace derivean::simulation::mixtureRadialConvection {

// Faces contain the enclosed masses of the confirmed mixture. Shell zero is at the surface.
[[nodiscard]] bool prepareMixtureRadialConvection(
    std::span<mixtureRadialCooling::MixtureCoolingShell> shells,
    std::span<const coolingSettlingSphere::CoupledSphereFace> faces,
    const settlingEnthalpy::CoupledSettlingConfiguration& configuration,
    const thermalConvection::ThermalConvectionProperties& convection, double surfaceTemperatureKelvin
) noexcept;

} // namespace derivean::simulation::mixtureRadialConvection
