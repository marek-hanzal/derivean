#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "post-impact-lid-bond/schema/LidBondGeometry.hpp"
#include "post-impact-lid-fracture/schema/PostImpactLidFractureLoading.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactLidFractureLoading> measurePostImpactLidFractureLoading(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, double surfaceTemperatureKelvin,
    double solidDepthMeters, LidBondGeometry geometry);

} // namespace derivean::simulation::postImpact
