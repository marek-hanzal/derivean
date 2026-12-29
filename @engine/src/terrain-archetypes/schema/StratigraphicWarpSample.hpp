#pragma once

#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::terrainArchetypes {

// Output of Pass 1 (WarpStratigraphicSpace3D): warped 3D stratigraphic coordinates, fault jump diagnostics, and
// analytical world-space gradient of stratigraphicHeightMeters.
struct StratigraphicWarpSample {
    double strikeCoordinateMeters = 0.0;
    double stratigraphicHeightMeters = 0.0;
    double dipCoordinateMeters = 0.0;
    double faultDisplacementMeters = 0.0;
    double faultPlaneProximity = 0.0;
    core::Vector3Double stratigraphicGradientWorld{0.0, 1.0, 0.0};
    core::Vector3Double domainWarpWorldOffsetMeters{0.0, 0.0, 0.0};

    bool operator==(const StratigraphicWarpSample&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
