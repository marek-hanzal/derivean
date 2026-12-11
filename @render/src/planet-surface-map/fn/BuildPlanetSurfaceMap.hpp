#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

namespace derivean::render::world {

[[nodiscard]] PlanetSurfaceMap buildPlanetSurfaceMap(std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> grid,
                                                     std::uint64_t visualRevision, std::uint64_t worldRunIdentifier,
                                                     std::uint64_t snapshotRevision);

} // namespace derivean::render::world
