#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"
#include "world-material/schema/MaterialInventory.hpp"

#include <cstdint>
#include <memory>

namespace derivean::render::world {

struct PlanetSurfaceMap {
    std::shared_ptr<const ::derivean::world::WorldGrid> grid;
    std::uint64_t worldRunIdentifier = 0U;
    std::uint64_t snapshotRevision = 0U;
    std::uint64_t visualRevision = 0U;
    PlanetSurfaceMapLayer cellArea;   // Square kilometers, indexed by surface cell.
    PlanetSurfaceMapLayer cellVolume; // Cubic meters sampled once per surface direction.
    std::shared_ptr<const ::derivean::world::MaterialInventory> inventory;
    double volumeDepthMeters = 0.0;        // Depth below the reference sphere, negative above it.
    PlanetSurfaceMapLayer solarIrradiance; // Incident watts per square meter at the same snapshot.
    PlanetSurfaceMapLayer solarEnergy;     // Incident joules per square meter over the last step, empty if unavailable.
};

} // namespace derivean::render::world
