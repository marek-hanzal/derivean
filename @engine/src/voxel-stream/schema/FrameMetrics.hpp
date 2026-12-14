#pragma once
#include <cstddef>
#include <optional>

namespace derivean::engine::voxelStream {
struct FrameMetrics {
    std::size_t readyRegionCount = 0;
    std::size_t reusedRegionCount = 0;
    std::size_t surfaceFaceCount = 0;
    std::size_t geometryBytes = 0;
    double geometryMilliseconds = 0.0;
    double collisionMilliseconds = 0.0;
    std::optional<double> firstReadyMilliseconds;
    std::optional<double> completeMilliseconds;
};
} // namespace derivean::engine::voxelStream
