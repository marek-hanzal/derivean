#pragma once

#include "magma/schema/MagmaOcean.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

#include <span>

namespace derivean::render::world {

[[nodiscard]] PlanetSurfaceMapLayer buildSolarIrradianceLayer(std::span<const double> wattsPerSquareMeter);

[[nodiscard]] PlanetSurfaceMapLayer buildSolarEnergyLayer(std::span<const double> joulesPerSquareMeter,
                                                          double durationSeconds);

[[nodiscard]] PlanetSurfaceMap buildPlanetSurfaceMap(std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> grid,
                                                     std::uint64_t visualRevision, std::uint64_t worldRunIdentifier,
                                                     std::uint64_t snapshotRevision,
                                                     std::span<const double> wattsPerSquareMeter = {},
                                                     const simulation::magma::MagmaOcean* magmaOcean = nullptr);

} // namespace derivean::render::world
