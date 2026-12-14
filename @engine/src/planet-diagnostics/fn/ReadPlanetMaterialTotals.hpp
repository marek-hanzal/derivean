#pragma once
#include "planet-diagnostics/schema/PlanetMaterialTotals.hpp"
#include <expected>
#include <string_view>

namespace derivean::world {
struct MaterialFields;
}

namespace derivean::engine::planetDiagnostics {
[[nodiscard]] std::expected<PlanetMaterialTotals, std::string_view> readPlanetMaterialTotals(
    const world::MaterialFields& fields);
} // namespace derivean::engine::planetDiagnostics
