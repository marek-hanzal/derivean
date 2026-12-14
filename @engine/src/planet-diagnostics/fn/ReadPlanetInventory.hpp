#pragma once
#include "planet-diagnostics/schema/PlanetInventory.hpp"

namespace derivean::engine::planetRun {
struct Snapshot;
}

namespace derivean::engine::planetDiagnostics {
[[nodiscard]] PlanetInventory readPlanetInventory(const planetRun::Snapshot& snapshot);
} // namespace derivean::engine::planetDiagnostics
