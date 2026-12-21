#pragma once

namespace derivean::simulation::crustalImpacts {

// Compact 32-byte world-space bounding sphere stored in a contiguous SoA array (4 craters per 128-byte cache line)
// so out-of-range hoisted craters reject before touching the full PreparedRegionalCrater record.
struct RegionalCraterBoundingSphere {
    double centerDirectionX = 0.0;
    double centerDirectionY = 0.0;
    double centerDirectionZ = 0.0;
    double maximumChordSquared = 0.0;
};

} // namespace derivean::simulation::crustalImpacts
