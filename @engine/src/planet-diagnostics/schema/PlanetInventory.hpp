#pragma once

#include "planet-diagnostics/schema/PlanetMaterialTotals.hpp"
#include "planet-diagnostics/schema/PlanetThermodynamics.hpp"

#include <expected>
#include <string_view>

namespace derivean::engine::planetDiagnostics {

struct PlanetInventory {
    std::expected<PlanetMaterialTotals, std::string_view> material;
    std::expected<PlanetThermodynamics, std::string_view> thermodynamics;
};

} // namespace derivean::engine::planetDiagnostics
