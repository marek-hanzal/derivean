#pragma once

namespace derivean::simulation::granularSlope {

struct GranularSlopeGeometry {
    double cellAreaSquareMeters;
    double centerSpacingMeters;
    double gravityMetersPerSecondSquared;
};

} // namespace derivean::simulation::granularSlope
