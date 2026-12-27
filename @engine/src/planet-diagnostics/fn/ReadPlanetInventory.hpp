#pragma once

#include "planet-diagnostics/schema/PlanetInventory.hpp"

namespace derivean::simulation::planetColumns {
struct PlanetColumns;
} // namespace derivean::simulation::planetColumns

namespace derivean::engine::planetDiagnostics {

[[nodiscard]] PlanetInventory readPlanetInventory(const simulation::planetColumns::PlanetColumns* columns);

} // namespace derivean::engine::planetDiagnostics
