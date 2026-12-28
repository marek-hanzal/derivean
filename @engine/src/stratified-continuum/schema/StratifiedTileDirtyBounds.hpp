#pragma once

namespace derivean::engine::stratifiedContinuum {

// Local tile-tangent 3D bounding box enclosing spans modified during one live mutation of a
// StratifiedMatterVolumeTile, used for localized volumetric brick and Jolt collision invalidation.
struct StratifiedTileDirtyBounds {
    bool hasVisualOrCollisionChange = true;
    bool fullTileDirty = false;
    double minimumEastMeters = 0.0;
    double maximumEastMeters = 0.0;
    double minimumNorthMeters = 0.0;
    double maximumNorthMeters = 0.0;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
};

} // namespace derivean::engine::stratifiedContinuum
