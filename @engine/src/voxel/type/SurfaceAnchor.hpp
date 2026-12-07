#pragma once

#include "math/type/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::voxel {

struct SurfaceAnchor {
    simulation::math::Vector3Double anchorDirection;
    simulation::math::Vector3Double eastAxis;
    simulation::math::Vector3Double northAxis;
    simulation::math::Vector3Double upAxis;

    double planetRadiusMeters = 6371000.0;
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    std::uint32_t hostingPlanetCellIndex = 0;
    double grainOriginEastMeters = 0.0;
    double grainOriginNorthMeters = 0.0;
};

} // namespace derivean::engine::voxel
