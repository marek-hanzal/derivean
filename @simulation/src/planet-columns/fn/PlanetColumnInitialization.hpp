#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-columns/schema/PlanetParameters.hpp"

#include <expected>
#include <stop_token>
#include <string>

namespace derivean::simulation::planetColumns {

[[nodiscard]] std::expected<void, std::string> validatePlanetParameters(const PlanetParameters& parameters);

// Initializes a clean 2D specialized column planet on a cached neutral VoronoiSphereGrid.
// Seed 0 produces an exact spherically symmetric analytical control state.
[[nodiscard]] std::expected<PlanetColumns, std::string> initializePlanetColumns(const PlanetParameters& parameters,
                                                                                std::stop_token cancellation = {});

} // namespace derivean::simulation::planetColumns
