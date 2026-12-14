#pragma once
#include "planet-diagnostics/schema/PlanetMaterialChange.hpp"
#include <expected>
#include <string_view>

namespace derivean::world {
struct MaterialFields;
}

namespace derivean::engine::planetDiagnostics {
// Accumulate end minus start directly from both full S01 inventories.
[[nodiscard]] std::expected<PlanetMaterialChange, std::string_view> readPlanetMaterialChange(
    const world::MaterialFields& before, const world::MaterialFields& after) noexcept;
} // namespace derivean::engine::planetDiagnostics
