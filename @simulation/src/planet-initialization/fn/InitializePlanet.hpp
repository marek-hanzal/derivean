#pragma once

#include "planet-initialization/schema/InitializedPlanet.hpp"
#include "planet-initialization/schema/PlanetInitializationConfiguration.hpp"

#include <expected>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::planetInitialization {

[[nodiscard]] std::expected<void, std::string> validateInitializationConfiguration(
    const PlanetInitializationConfiguration& configuration);

// Builds a self-gravitating Voronoi-column planet via 1D radial hydrostatic equilibrium with the
// Universal EOS, conservative seeded composition/temperature fields, and Barnes-Hut gravity.
[[nodiscard]] std::expected<InitializedPlanet, std::string> initializePlanet(
    const PlanetInitializationConfiguration& configuration, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::planetInitialization
