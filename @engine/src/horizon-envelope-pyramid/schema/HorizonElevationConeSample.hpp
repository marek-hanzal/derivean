#pragma once

namespace derivean::engine::horizonEnvelopePyramid {

// Directional horizon elevation-angle cone entry recording the highest curved apparent skyline obstacle along one
// compass azimuth for distant ridge cast shadows and atmospheric aerial perspective out to 220+ km.
struct HorizonElevationConeSample {
    float maximumElevationAngleRadians = -1.5707963f;
    float blockingRidgeDistanceMeters = 0.0f;
    float blockingRidgeElevationMeters = 0.0f;
    float curvedBlockingElevationMeters = 0.0f;
};

} // namespace derivean::engine::horizonEnvelopePyramid
