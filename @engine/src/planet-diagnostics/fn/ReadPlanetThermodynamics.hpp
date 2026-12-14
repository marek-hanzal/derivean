#pragma once
#include "planet-diagnostics/schema/PlanetThermodynamics.hpp"
#include <expected>
#include <string_view>

namespace derivean::engine::planetRun {
struct Snapshot;
}

namespace derivean::engine::planetDiagnostics::detail {
[[nodiscard]] std::expected<PlanetThermodynamics, std::string_view> readPlanetThermodynamics(
    const planetRun::Snapshot& snapshot, double coveredMassKilograms);
} // namespace derivean::engine::planetDiagnostics::detail
