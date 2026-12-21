#pragma once

#include "planet-columns/schema/PlanetColumnBalance.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-diagnostics/schema/PlanetMaterialChange.hpp"

#include <expected>
#include <string_view>

namespace derivean::engine::planetDiagnostics {

[[nodiscard]] PlanetMaterialChange readPlanetMaterialChangeFromBalances(
    const simulation::planetColumns::PlanetColumnBalance& beforeBalance,
    const simulation::planetColumns::PlanetColumnBalance& afterBalance);

[[nodiscard]] std::expected<PlanetMaterialChange, std::string_view> readPlanetMaterialChange(
    const simulation::planetColumns::PlanetColumns& before, const simulation::planetColumns::PlanetColumns& after);

} // namespace derivean::engine::planetDiagnostics
