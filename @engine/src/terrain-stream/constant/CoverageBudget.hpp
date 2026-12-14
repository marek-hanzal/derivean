#pragma once
#include <cstddef>

namespace derivean::engine::terrainStream {
// Bound a completed exterior including its unselected regions. The previous one remains drawable during preparation.
inline constexpr std::size_t maximumCoverageBytes = 128 * 1024 * 1024;
} // namespace derivean::engine::terrainStream
