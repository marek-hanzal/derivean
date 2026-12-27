#pragma once

#include "planet-diagnostics/schema/PlanetThermodynamics.hpp"

#include <expected>
#include <string_view>

namespace derivean::simulation::planetColumns {
struct PlanetColumns;
} // namespace derivean::simulation::planetColumns

namespace derivean::engine::planetDiagnostics::detail {

[[nodiscard]] std::expected<PlanetThermodynamics, std::string_view> readPlanetThermodynamics(
    const simulation::planetColumns::PlanetColumns& columns, double coveredMassKilograms);

} // namespace derivean::engine::planetDiagnostics::detail
