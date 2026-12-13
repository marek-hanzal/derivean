#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

#include <span>

namespace derivean::render::world {

[[nodiscard]] PlanetSurfaceMapLayer buildSolarIrradianceLayer(std::span<const double> wattsPerSquareMeter);

[[nodiscard]] PlanetSurfaceMapLayer buildSolarEnergyLayer(std::span<const double> joulesPerSquareMeter,
                                                          double durationSeconds);

// Invalid depths leave the displayed slice and its revision unchanged.
[[nodiscard]] bool setVolumeDepth(PlanetSurfaceMap& map, double depthMeters);

[[nodiscard]] PlanetSurfaceMap buildPlanetSurfaceMap(
    std::shared_ptr<const ::derivean::world::WorldGrid> grid, std::uint64_t visualRevision,
    std::uint64_t worldRunIdentifier, std::uint64_t snapshotRevision, std::span<const double> wattsPerSquareMeter = {},
    std::shared_ptr<const ::derivean::world::MaterialInventory> inventory = {},
    std::shared_ptr<const simulation::planet::HydrostaticProfile> hydrostaticProfile = {}, double depthMeters = 0.,
    std::shared_ptr<const simulation::planet::MantleFlow> mantleFlow = {});

} // namespace derivean::render::world
