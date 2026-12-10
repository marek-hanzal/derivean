#pragma once

#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"
#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"
#include "post-impact-planet/schema/PostImpactPlanetColumn.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <array>
#include <cstdint>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::array<double, postImpactPlanetRegionCount> seedPostImpactPlanetTemperature(
    const sphere::VoronoiSphereGrid& grid, std::uint64_t seed) noexcept;

[[nodiscard]] bool applyPostImpactColumnTemperatureOffset(PostImpactPlanetColumn& column,
                                                          const mixtureCooling::MixtureEnthalpyTable& table,
                                                          double surfaceOffsetKelvin) noexcept;

} // namespace derivean::simulation::postImpact
