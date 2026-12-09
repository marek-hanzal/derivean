#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "post-impact-relief/schema/PostImpactLidVolumeChange.hpp"

#include <span>

namespace derivean::simulation::postImpact {

[[nodiscard]] PostImpactLidVolumeChange measurePostImpactLidVolumeChange(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, double surfaceTemperatureKelvin,
    double solidDepthMeters) noexcept;

} // namespace derivean::simulation::postImpact
