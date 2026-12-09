#pragma once

#include "mixture-radial-cooling/schema/CompactMixtureCoolingShell.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "post-impact-melt-connection/schema/PostImpactMeltConnection.hpp"
#include "sphere/type/VoronoiSphereEdge.hpp"

#include <span>

namespace derivean::simulation::postImpact {

[[nodiscard]] PostImpactMeltConnection measurePostImpactMeltConnection(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> geometry,
    std::array<std::span<const mixtureRadialCooling::CompactMixtureCoolingShell>, 2> columns,
    std::array<std::span<const double>, 2> initialEnthalpy,
    std::array<double, 2> solidSurfaceDepthsMeters,
    std::size_t edgeIndex, const sphere::VoronoiSphereEdge& edge, double radiusMeters,
    std::array<std::span<const mixtureRadialCooling::MixtureCoolingShell>, 2> regionalGeometry = {}) noexcept;

} // namespace derivean::simulation::postImpact
