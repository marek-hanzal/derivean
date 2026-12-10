#pragma once

#include "post-impact-cooling/schema/PostImpactCoolingSetup.hpp"
#include "post-impact-planet-heat/schema/PlanetHeatAdjacency.hpp"
#include "post-impact-planet/schema/RegionalCoolingFrame.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::postImpact {

[[nodiscard]] PlanetHeatAdjacency buildPlanetHeatAdjacency(const sphere::VoronoiSphereGrid& grid,
                                                           const PostImpactCoolingSetup& setup);

// Populate the pre-sized trial column from the previous frame and its lateral heat transfers.
[[nodiscard]] std::optional<double> gatherPostImpactPlanetHeat(
    const sphere::VoronoiSphereGrid& grid, const PlanetHeatAdjacency& adjacency,
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
    std::span<const mixtureRadialCooling::MixtureCoolingShell> geometry, const RegionalCoolingFrame& previous,
    RegionalCoolingColumn& trial, std::span<const double> regionalEnthalpy, std::size_t region,
    double stepSeconds) noexcept;

} // namespace derivean::simulation::postImpact
