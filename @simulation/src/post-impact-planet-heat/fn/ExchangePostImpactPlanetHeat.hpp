#pragma once

#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"
#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"
#include "post-impact-planet/schema/PostImpactPlanetColumn.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <array>
#include <optional>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<double> exchangePostImpactPlanetHeat(const sphere::VoronoiSphereGrid& grid,
    const mixtureCooling::MixtureEnthalpyTable& table, std::array<PostImpactPlanetColumn, postImpactPlanetRegionCount>& trial,
    double stepSeconds) noexcept;

} // namespace derivean::simulation::postImpact
