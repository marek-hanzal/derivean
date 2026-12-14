#pragma once
#include "planet-diagnostics/schema/PlanetMotion.hpp"
#include "planet-diagnostics/schema/PlanetWork.hpp"
#include <expected>
#include <string_view>

namespace derivean::engine::planetRun {
struct Snapshot;
}

namespace derivean::engine::planetDiagnostics {
[[nodiscard]] std::expected<PlanetMotion, std::string_view> readPlanetMotion(const planetRun::Snapshot& snapshot);
[[nodiscard]] std::expected<PlanetWork, std::string_view> readPlanetWork(const planetRun::Snapshot& snapshot);
} // namespace derivean::engine::planetDiagnostics
