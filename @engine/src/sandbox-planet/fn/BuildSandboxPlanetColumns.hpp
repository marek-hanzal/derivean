#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-columns/schema/PlanetParameters.hpp"

#include <expected>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::sandboxPlanet {

// Builds a deterministic, 100% physically valid PlanetColumns state featuring separated archetype showcase islands
// and a multi-zone transition island over a calm Earth-like deep liquid water ocean.
[[nodiscard]] std::expected<simulation::planetColumns::PlanetColumns, std::string> buildSandboxPlanetColumns(
    const simulation::planetColumns::PlanetParameters& parameters, core::WorkQueue* workQueue = nullptr,
    std::stop_token cancellation = {});

} // namespace derivean::engine::sandboxPlanet
