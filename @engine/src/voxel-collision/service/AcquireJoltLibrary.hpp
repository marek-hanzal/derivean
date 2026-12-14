#pragma once
#include <memory>

namespace derivean::engine::jolt {
class JoltLibrary;
}

namespace derivean::engine::voxelCollision {

// All simultaneous collision clients acquire the same process registration.
[[nodiscard]] std::shared_ptr<const jolt::JoltLibrary> acquireJoltLibrary();

} // namespace derivean::engine::voxelCollision
