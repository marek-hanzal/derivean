#pragma once

#include "secular-thermal/schema/SecularThermalConfiguration.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <memory>

namespace derivean::simulation::secularThermal {

// Initializes the coupled core-mantle-surface thermal planet at Year 0 (post-Theia magma ocean)
// on an arbitrary SCVT VoronoiSphereGrid with deterministic seed-driven thermal structure.
[[nodiscard]] SecularThermalPlanetState initializeSecularThermalPlanet(
    const SecularThermalConfiguration& configuration,
    std::shared_ptr<const sphere::VoronoiSphereGrid> grid = nullptr
);

} // namespace derivean::simulation::secularThermal
