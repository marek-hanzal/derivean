#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <memory>

namespace derivean::render::world {

// Build a complete single-authority PlanetSurfaceMap from SecularThermalPlanetState on targetGrid
// (exact native values when targetGrid matches secularState.grid, or barycentrically resampled otherwise).
[[nodiscard]] PlanetSurfaceMap buildPlanetSurfaceMap(
    std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> targetGrid,
    const simulation::secularThermal::SecularThermalPlanetState& secularState,
    engine::camera::OrbitalDiagnosticOverlayMode activeOverlayMode =
        engine::camera::OrbitalDiagnosticOverlayMode::ThermalState,
    std::uint64_t visualRevision = 0U, std::uint64_t worldRunIdentifier = 0U, std::uint64_t snapshotRevision = 0U);

} // namespace derivean::render::world
