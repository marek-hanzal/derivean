#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::terrainArchetypes {

// Tangent-chart tile footprint defining a half-open [westMeters, westMeters + edgeMeters) x
// [northMeters, northMeters + edgeMeters) domain for deterministic planet-fixed micro-clutter scattering.
struct MicroClutterTileBounds {
    core::Vector3Double chartOriginUnitDirection{0.0, 1.0, 0.0};
    core::Vector3Double chartEastUnit{1.0, 0.0, 0.0};
    core::Vector3Double chartSouthUnit{0.0, 0.0, 1.0};
    double westMeters = 0.0;
    double northMeters = 0.0;
    double edgeMeters = 16.0;
    double planetRadiusMeters = defaultPlanetRadiusMeters;

    bool operator==(const MicroClutterTileBounds&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
