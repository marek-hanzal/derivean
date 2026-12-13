#pragma once

#include "planet-surface-map/schema/MaterialSlice.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"
#include "planet/schema/PlanetMaterials.hpp"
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
    std::shared_ptr<const simulation::planet::PlanetMaterials> materials{};
    MaterialSlice materialSlice{};
    double volumeDepthMeters = 0.0;        // Depth below the reference sphere, negative above it.
    PlanetSurfaceMapLayer solarIrradiance; // Incident watts per square meter at the same snapshot.
    PlanetSurfaceMapLayer solarEnergy;     // Incident joules per square meter over the last step, empty if unavailable.
    PlanetSurfaceMapLayer surfaceContactTemperature; // Initial local gas and surface equilibrium in kelvin.
    PlanetSurfaceMapLayer silicateVapor;             // Column vapor mass per square meter of footprint.
    PlanetSurfaceMapLayer magmaTemperature;          // Column potential temperature in kelvin.
    PlanetSurfaceMapLayer freeSurface;               // Signed height in meters above the reference sphere.
    PlanetSurfaceMapLayer magmaBuoyancy; // Radial buoyancy in the top mantle layer in m/s², positive outward.
    double upperLayerDepthMeters = 0.0;
    PlanetSurfaceMapLayer meltFraction; // Column molten mass fraction, stored in [0, 1].
};

} // namespace derivean::render::world
