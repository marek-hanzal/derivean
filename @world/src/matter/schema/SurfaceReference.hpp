#pragma once

namespace derivean::world {

struct SurfaceReference {
    double minimumSurfaceRadiusMeters = 0.0;
    double meanSurfaceRadiusMeters = 0.0;
    double maximumSurfaceRadiusMeters = 0.0;
    double equalVolumeRadiusMeters = 0.0;
    double totalVolumeCubicMeters = 0.0;
};

} // namespace derivean::world
