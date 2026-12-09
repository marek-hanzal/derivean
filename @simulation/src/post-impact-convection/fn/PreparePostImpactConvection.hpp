#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"

#include <span>

namespace derivean::simulation::postImpact {

void initializeMantleAdiabat(std::span<mixtureRadialCooling::MixtureCoolingShell> shells) noexcept;

void preparePostImpactConvection(
    std::span<mixtureRadialCooling::MixtureCoolingShell> shells, double surfaceTemperatureKelvin
) noexcept;

[[nodiscard]] double measurePeakMantleConvectivePowerWatts(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells
) noexcept;

} // namespace derivean::simulation::postImpact
