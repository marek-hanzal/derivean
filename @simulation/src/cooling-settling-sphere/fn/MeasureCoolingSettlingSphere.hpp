#pragma once

#include "cooling-settling-sphere/schema/CoupledSphereFace.hpp"
#include "cooling-settling-sphere/schema/CoupledSphereState.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "settling-enthalpy/schema/CoupledSettlingConfiguration.hpp"

#include <span>

namespace derivean::simulation::coolingSettlingSphere {

[[nodiscard]] double sphereBindingEnergyJoules(double surfaceArea,
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, std::span<const CoupledSphereFace> faces) noexcept;

[[nodiscard]] CoupledSphereState readCoolingSettlingSphere(const settlingEnthalpy::CoupledSettlingConfiguration& configuration,
    double surfaceArea, double surfaceTemperature, double heatPerArea, double emittedPerArea, double initialBindingEnergy,
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, std::span<const CoupledSphereFace> faces);

} // namespace derivean::simulation::coolingSettlingSphere
