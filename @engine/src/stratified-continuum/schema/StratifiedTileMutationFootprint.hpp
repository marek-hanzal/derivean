#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::stratifiedContinuum {

// Recorded localized 3D tile-tangent footprint for one mutation revision of StratifiedMatterVolumeTileCache,
// enabling SparseSignedDistanceRenderer brick pools and Jolt collision to evict strictly overlapping bricks.
struct StratifiedTileMutationFootprint {
    std::uint64_t mutationRevision = 0U;
    glm::dvec3 centerDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 eastAxisUnit{1.0, 0.0, 0.0};
    glm::dvec3 northAxisUnit{0.0, 0.0, 1.0};
    double planetRadiusMeters = 0.0;
    double tileOriginEastMeters = 0.0;
    double tileOriginNorthMeters = 0.0;
    double tileHalfExtentEastMeters = 0.0;
    double tileHalfExtentNorthMeters = 0.0;
    double minimumEastMeters = 0.0;
    double maximumEastMeters = 0.0;
    double minimumNorthMeters = 0.0;
    double maximumNorthMeters = 0.0;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
    double paddingMeters = 2.0;
};

} // namespace derivean::engine::stratifiedContinuum
