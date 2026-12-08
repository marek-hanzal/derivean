#pragma once

#include <limits>

namespace derivean::engine::player {

// Effective avatar height for buoyancy and capsule overlap with liquid.
inline constexpr float kAvatarCollisionHeightMeters = 1.78f;
inline constexpr float kLiquidSurfaceSeparationThresholdMeters = 0.05f;
inline constexpr float kNoLiquidContactQuery = std::numeric_limits<float>::infinity();

} // namespace derivean::engine::player
