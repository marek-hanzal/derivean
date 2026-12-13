#pragma once

#include <cstddef>

namespace derivean::application {

// One wake can visit at most this many historical boundaries, even when
// consecutive manual jumps change the terrain without paying for movement.
inline constexpr std::size_t playerMotionStepsPerWake = 64;

} // namespace derivean::application
