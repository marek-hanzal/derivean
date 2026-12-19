#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-diagnostics/schema/PlanetMaterialTotals.hpp"

#include <expected>
#include <string_view>

namespace derivean::engine::planetDiagnostics {

[[nodiscard]] std::expected<PlanetMaterialTotals, std::string_view> readPlanetMaterialTotals(
    const simulation::planetColumns::PlanetColumns& columns);

} // namespace derivean::engine::planetDiagnostics
