#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"

#include <utility>

namespace derivean::render::world {

PlanetSurfaceMap buildPlanetSurfaceMap(std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> targetGrid,
                                       const simulation::secularThermal::SecularThermalPlanetState& secularState,
                                       engine::camera::OrbitalDiagnosticOverlayMode activeOverlayMode,
                                       std::uint64_t visualRevision, std::uint64_t worldRunIdentifier,
                                       std::uint64_t snapshotRevision) {
    PlanetSurfaceMap surfaceMap{};
    if (targetGrid != nullptr) {
        surfaceMap.grid = std::move(targetGrid);
    } else {
        surfaceMap.grid = secularState.grid;
    }
    surfaceMap.worldRunIdentifier = worldRunIdentifier;
    surfaceMap.snapshotRevision = snapshotRevision;
    surfaceMap.visualRevision = visualRevision;
    attachSecularThermalLayers(secularState, activeOverlayMode, surfaceMap);
    return surfaceMap;
}

} // namespace derivean::render::world
