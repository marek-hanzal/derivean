#pragma once

#include "player/contact/constant/LiquidContactThresholds.hpp"
#include "player/contact/type/CapsuleHeightSample.hpp"

#include <algorithm>

namespace derivean::engine::player {

inline void includeLiquidColumn(
    CapsuleHeightSample& sample, float surfaceHeightMeters, float depthMeters,
    float feetElevationMeters = kNoLiquidContactQuery
) noexcept {
    if (!(depthMeters > kLiquidSurfaceSeparationThresholdMeters)) {
        return;
    }
    if (surfaceHeightMeters > sample.liquidSurfaceHeightMeters ||
        (surfaceHeightMeters == sample.liquidSurfaceHeightMeters && depthMeters > sample.liquidDepthMeters)) {
        sample.liquidSurfaceHeightMeters = surfaceHeightMeters;
        sample.liquidDepthMeters = depthMeters;
    }
    // Test the vertical span before taking a maximum so an elevated pool cannot hide lower water.
    if (feetElevationMeters <= surfaceHeightMeters &&
        feetElevationMeters + kAvatarCollisionHeightMeters >= surfaceHeightMeters - depthMeters) {
        sample.contactedLiquidSurfaceHeightMeters =
            std::max(sample.contactedLiquidSurfaceHeightMeters, surfaceHeightMeters);
    }
}

inline void mergeLiquidSamples(CapsuleHeightSample& destination, const CapsuleHeightSample& source) noexcept {
    includeLiquidColumn(destination, source.liquidSurfaceHeightMeters, source.liquidDepthMeters);
    destination.contactedLiquidSurfaceHeightMeters =
        std::max(destination.contactedLiquidSurfaceHeightMeters, source.contactedLiquidSurfaceHeightMeters);
}

} // namespace derivean::engine::player
