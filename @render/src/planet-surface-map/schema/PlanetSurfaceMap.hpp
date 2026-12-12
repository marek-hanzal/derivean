#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <memory>

namespace derivean::render::world {

struct PlanetSurfaceMap {
    std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> grid;
    std::uint64_t worldRunIdentifier = 0U;
    std::uint64_t snapshotRevision = 0U;
    std::uint64_t visualRevision = 0U;
    PlanetSurfaceMapLayer cellArea;        // Square kilometers, indexed by native Voronoi cell.
    PlanetSurfaceMapLayer solarIrradiance; // Incident watts per square meter at the same snapshot.
    PlanetSurfaceMapLayer solarEnergy;     // Incident joules per square meter over the last step, empty if unavailable.
    PlanetSurfaceMapLayer magmaTemperature; // Column potential temperature in kelvin.
    PlanetSurfaceMapLayer magmaBuoyancy;    // Radial buoyancy in the top mantle layer in m/s², positive outward.
    double upperLayerDepthMeters = 0.0;
    PlanetSurfaceMapLayer convectiveFlux; // Maximum outward internal flux per column in W/m².
    PlanetSurfaceMapLayer mantleSpeed;    // Maximum three-dimensional speed over depth in m/s.
    PlanetSurfaceMapLayer meltFraction;   // Column molten mass fraction, stored in [0, 1].
};

} // namespace derivean::render::world
