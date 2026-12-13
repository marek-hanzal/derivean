#pragma once

#include "hydrostatic-section/schema/HydrostaticSection.hpp"
#include "hydrostatics/schema/HydrostaticProfile.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <optional>

namespace derivean::engine {

[[nodiscard]] std::optional<HydrostaticSection> readHydrostaticSection(
    const world::WorldGrid& grid, const simulation::planet::HydrostaticProfile& profile, double depthMeters);

} // namespace derivean::engine
