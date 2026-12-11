#pragma once

#include "surface-motion/schema/SurfaceMotionTimeline.hpp"
#include <cstddef>

namespace derivean::engine::surfaceExplorer {

// Only the owner appends timed inputs during a tick. The prefix visible at
// admission is immutable until commit, including transitions at the deadline.
struct SurfaceMotionDraft {
    SurfaceMotionTimeline timeline;
    std::size_t admittedInputCount;
    std::size_t completedIntervals = 0;
};

} // namespace derivean::engine::surfaceExplorer
