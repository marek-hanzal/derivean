#pragma once

#include <limits>

namespace derivean::engine::player {

struct CapsuleHeightSample {
    bool hasSample = false;
    bool isFullyCovered = false;
    float maxHeightMeters = -1.0e9f;
    float maxCliffPenetrationMeters = 0.0f;
    float liquidSurfaceHeightMeters = -1.0e9f;
    float liquidDepthMeters = 0.0f;
    float contactedLiquidSurfaceHeightMeters = -std::numeric_limits<float>::infinity();
};

} // namespace derivean::engine::player
