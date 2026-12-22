#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-columns/schema/PlanetParameters.hpp"

#include <expected>
#include <stop_token>
#include <string>

namespace derivean::simulation::planetEvolution {

// Initializes a clean 2D specialized column planet on a cached neutral VoronoiSphereGrid, equilibrating initial
// magma-ocean atmosphere/silicate-vapor reservoirs, initializing the impact crater catalog, computing Airy+Pratt
// isostasy, and validating full state invariants. Seed 0 produces an exact spherically symmetric analytical control.
[[nodiscard]] std::expected<planetColumns::PlanetColumns, std::string> initializePlanetColumns(
    const planetColumns::PlanetParameters& parameters, std::stop_token cancellation = {});

} // namespace derivean::simulation::planetEvolution
