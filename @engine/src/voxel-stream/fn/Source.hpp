#pragma once
#include "voxel-stream/schema/Source.hpp"
#include <optional>

namespace derivean::engine::voxelStream {
// The alias of the material column keeps the entire committed snapshot alive.
[[nodiscard]] std::optional<Source> sourceFrom(std::shared_ptr<const planetRun::Snapshot> snapshot);
} // namespace derivean::engine::voxelStream
